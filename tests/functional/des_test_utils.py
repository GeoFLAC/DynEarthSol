"""Shared configuration and solver invocation for functional checks."""
import configparser
import os
from pathlib import Path
import re
import subprocess


def checkpoint_file(path):
    """The .vtkhdf file of a save or checkpoint path; None if it does not exist."""
    hdf = Path(str(path) + '.vtkhdf')
    return hdf if hdf.is_file() else None


def build_ndims(exe):
    """The dimension the DES executable exe was built for, from the build.snapshot.options line
    it embeds (runtime_info.cxx)."""
    m = re.search(rb'build\.snapshot\.options *: *ndims=([23]) ', Path(exe).read_bytes())
    if not m:
        raise ValueError('%s embeds no build.snapshot.options line with ndims: not a DES '
                         'executable' % exe)
    return int(m.group(1))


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
