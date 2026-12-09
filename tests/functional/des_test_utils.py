"""Shared configuration and solver invocation for functional checks."""
import configparser
import os
from pathlib import Path
import subprocess


def checkpoint_file(path):
    """The .vtkhdf file of a save or checkpoint path; None if it does not exist."""
    hdf = Path(str(path) + '.vtkhdf')
    return hdf if hdf.is_file() else None


def read_config(source=None, **kwargs):
    cfg = configparser.ConfigParser(**kwargs)
    cfg.optionxform = str
    if source is not None:
        with Path(source).open() as stream:
            cfg.read_file(stream)
    return cfg


def write_config(path, cfg):
    with Path(path).open('w') as stream:
        if isinstance(cfg, str):
            stream.write(cfg)
        else:
            cfg.write(stream)


def run_des(exe, folder, name, cfg, timeout=120, *, threads=1, check=True):
    folder = Path(folder).resolve()
    folder.mkdir(parents=True, exist_ok=True)
    write_config(folder/f'{name}.cfg', cfg)
    env = dict(os.environ, OMP_NUM_THREADS=str(threads),
               OPENBLAS_NUM_THREADS='1', MKL_NUM_THREADS='1')
    log = folder/f'{name}.log'
    with log.open('w') as stream:
        result = subprocess.run([str(Path(exe).resolve()), f'{name}.cfg'], cwd=folder,
                                env=env, stdout=stream, stderr=subprocess.STDOUT,
                                text=True, timeout=timeout)
    result.stdout = log.read_text()
    if check:
        result.check_returncode()
    return result


def field_names(path):
    """The names of every dataset of an HDF5 file, second names of one object (hard links)
    included, which h5py's visititems() visits once."""
    import h5py
    names = set()
    with h5py.File(path, 'r') as stream:
        def walk(group, prefix):
            for key in group:
                item = group[key]
                if isinstance(item, h5py.Group):
                    walk(item, prefix + key + '/')
                else:
                    names.add(prefix + key)
        walk(stream, '')
    return names


def check_same_fields(folder, name):
    """Every frame of the run name in folder holds the same dataset names: the first frame,
    the regular frames, the frames of a remesh and the last frame of a run, and the first
    frame of a restart."""
    paths = sorted(Path(folder).glob(name + '.save.*.vtkhdf'))
    assert paths, f'{name}: no frame in {folder}'
    names = {path.name: field_names(path) for path in paths}
    every = set().union(*names.values())
    missing = {frame: sorted(every - held)[:6] for frame, held in names.items() if held != every}
    assert not missing, f'{name}: frames lack names that other frames of the run hold: {missing}'
