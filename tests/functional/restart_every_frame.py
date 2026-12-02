#!/usr/bin/env python3
"""Check that a run restarts from each of its frames and continues bit-exactly.

Usage: restart_every_frame.py EXECUTABLE CONFIG OUTPUT_DIRECTORY [--set SECTION.KEY=VALUE ...]

1. Every frame holds a checkpoint. A restart from each frame of a run before its
   last step must reproduce every later frame of the fresh run, byte for byte. With
   sim.has_output_during_remeshing, this includes the frames before and after a remesh.
   With monitor.enabled, each restart continues a copy of the fresh run's monitor CSV
   files, which must end equal to the fresh run's.
2. The markers in their own files (sim.has_separate_marker_file) must continue
   bit-exactly across a restart from frame 1: from such a run with the switch off, from
   a run with the markers in the frames with the switch on, and from such a run's frame
   as utils/convert_checkpoint.py copies it with its marker file.
3. A run with sim.has_marker_output = no must refuse a restart: no frame holds the markers.
4. A restart from a frame without checkpoint data, as the frame written at a fatal error,
   must stop with exit 22.

The output directory keeps the configs, logs and comparison.json.
"""
import argparse
import configparser
import json
from pathlib import Path
import shutil
import subprocess
import sys

CONVERTER = Path(__file__).resolve().parents[2] / 'utils' / 'convert_checkpoint.py'


# These differ between two processes; every other dataset must be equal.
PER_PROCESS = ('walltime_sec',)


def run(executable, cfg, output, name, timeout, **sim):
    cfg['sim'].update(modelname=name, **sim)
    if cfg.has_section('monitor'):
        cfg['monitor']['output_prefix'] = name + '_monitor'
    with (output / (name + '.cfg')).open('w') as stream:
        cfg.write(stream)
    with (output / (name + '.log')).open('w') as stream:
        return subprocess.run([str(executable), name + '.cfg'], cwd=output, stdout=stream,
                              stderr=subprocess.STDOUT, timeout=timeout).returncode


def fields(output, name, frame, root_only):
    """Every dataset of a frame as bytes, with its shape and type: of the frame file and of
    its marker file, if there is one. root_only: the datasets at the root, which have the
    same names whichever file holds the markers."""
    import h5py
    result = {}
    for kind in ('save', 'marker'):
        path = output / f'{name}.{kind}.{frame:06d}.vtkhdf'
        if kind == 'marker' and not path.exists():
            continue
        with h5py.File(path, 'r') as stream:
            def read_dataset(name, obj):
                if isinstance(obj, h5py.Dataset) and not (root_only and '/' in name):
                    value = obj[...]
                    result[name] = (value.shape, value.dtype.str, value.tobytes())
            stream.visititems(read_dataset)
    return result


def monitor_files(output, name):
    return sorted(output.glob(name + '_monitor_*.csv'))


def step_of(output, name, frame):
    import h5py
    with h5py.File(output / f'{name}.save.{frame:06d}.vtkhdf', 'r') as stream:
        return int(stream['steps'][0])


def frames_of(output, name):
    return sorted(int(p.name.split('.')[2]) for p in output.glob(name + '.save.*.vtkhdf'))


def differences(output, a, b, frames, root_only=False):
    result = {}
    for frame in frames:
        x = fields(output, a, frame, root_only)
        y = fields(output, b, frame, root_only)
        diff = sorted(key for key in x.keys() | y.keys()
                      if key.split('/')[-1] not in PER_PROCESS and x.get(key) != y.get(key))
        if diff:
            result[f'{b}.{frame}'] = diff
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('executable', type=Path)
    parser.add_argument('source', type=Path)
    parser.add_argument('output', type=Path)
    parser.add_argument('--set', action='append', default=[], metavar='SECTION.KEY=VALUE',
                        help='Override a config value (repeatable)')
    parser.add_argument('--timeout', type=float, default=240,
                        help='Maximum seconds for each process (default: 240)')
    args = parser.parse_args()
    executable, output = args.executable.resolve(), args.output.resolve()
    if not executable.is_file() or not args.source.is_file():
        raise FileNotFoundError('Executable and source config must exist')
    output.mkdir(parents=True, exist_ok=False)

    cfg = configparser.ConfigParser(strict=False)
    cfg.optionxform = str
    cfg.read(args.source)
    for item in args.set:
        key, value = item.split('=', 1)
        section, option = key.split('.', 1)
        cfg.setdefault(section, {})
        cfg[section][option] = value
    if cfg.getint('mesh', 'meshing_option', fallback=1) in (90, 91):
        poly = Path(cfg['mesh']['poly_filename'])
        if not poly.is_absolute():
            cfg['mesh']['poly_filename'] = str((args.source.resolve().parent / poly).resolve())

    result = {}

    # 1. Restart from each frame.
    assert run(executable, cfg, output, 'fresh', args.timeout, is_restarting='no') == 0
    frames = frames_of(output, 'fresh')
    assert len(frames) > 2, 'The config must write more than two frames'
    monitored = cfg.getboolean('monitor', 'enabled', fallback=False)
    if monitored:
        assert monitor_files(output, 'fresh'), 'The fresh run wrote no monitor CSV file'
    # A run restarted at its last step runs one more step, so no frame of that step.
    last_step = step_of(output, 'fresh', frames[-1])
    starts = [f for f in frames if step_of(output, 'fresh', f) < last_step]
    for frame in starts:
        name = f'from{frame}'
        if monitored:
            for path in monitor_files(output, 'fresh'):
                shutil.copyfile(path, output / path.name.replace('fresh_', name + '_', 1))
        code = run(executable, cfg, output, name, args.timeout, is_restarting='yes',
                   restarting_from_modelname=str(output / 'fresh'),
                   restarting_from_frame=str(frame))
        assert code == 0, f'Restart from frame {frame} exited with {code}'
        assert frames_of(output, name) == [f for f in frames if f >= frame], name
        result.update(differences(output, 'fresh', name, [f for f in frames if f > frame]))
        if monitored:
            for path in monitor_files(output, 'fresh'):
                if path.read_bytes() != (output / path.name.replace('fresh_', name + '_', 1)).read_bytes():
                    result[f'{name}.{path.name}'] = ['monitor CSV']

    # 2. The markers in their own files.
    assert run(executable, cfg, output, 'split', args.timeout, is_restarting='no',
               has_separate_marker_file='yes') == 0
    assert all((output / f'split.marker.{f:06d}.vtkhdf').exists() for f in frames)
    assert run(executable, cfg, output, 'joined', args.timeout, is_restarting='yes',
               restarting_from_modelname=str(output / 'split'), restarting_from_frame='1',
               has_separate_marker_file='no') == 0
    assert frames_of(output, 'joined') == [f for f in frames if f >= 1]
    assert not list(output.glob('joined.marker.*'))
    result.update(differences(output, 'split', 'joined', [f for f in frames if f > 1], root_only=True))
    assert run(executable, cfg, output, 'tosplit', args.timeout, is_restarting='yes',
               restarting_from_modelname=str(output / 'fresh'), restarting_from_frame='1',
               has_separate_marker_file='yes') == 0
    later = [f for f in frames if f > 1]
    assert all((output / f'tosplit.marker.{f:06d}.vtkhdf').exists() for f in later)
    import h5py
    for f in later:
        with h5py.File(output / f'tosplit.save.{f:06d}.vtkhdf', 'r') as stream:
            assert 'markerset.nmarkers' not in stream, f'tosplit.save.{f:06d} holds the markers'
    result.update(differences(output, 'fresh', 'tosplit', later, root_only=True))
    subprocess.run([sys.executable, str(CONVERTER), str(output / 'split'), '1',
                    '-o', str(output / 'converted')], check=True, stdout=subprocess.DEVNULL)
    assert (output / 'converted' / 'split.marker.000001.vtkhdf').exists()
    assert run(executable, cfg, output, 'fromconverted', args.timeout, is_restarting='yes',
               restarting_from_modelname=str(output / 'converted' / 'split'),
               restarting_from_frame='1', has_separate_marker_file='yes') == 0
    result.update(differences(output, 'split', 'fromconverted', later))

    # 3. No marker output: no frame holds the markers.
    assert run(executable, cfg, output, 'nomarkers', args.timeout, is_restarting='no',
               has_marker_output='no') == 0
    code = run(executable, cfg, output, 'nomarkers1', args.timeout, is_restarting='yes',
               restarting_from_modelname=str(output / 'nomarkers'), restarting_from_frame='1')
    assert code != 0, 'A restart from a frame without markers must fail'
    assert 'holds no markers' in (output / 'nomarkers1.log').read_text()

    # 4. A frame without checkpoint data: a copy of frame 1 without the segments.
    shutil.copyfile(output / 'fresh.save.000001.vtkhdf', output / 'nockpt.save.000001.vtkhdf')
    with h5py.File(output / 'nockpt.save.000001.vtkhdf', 'r+') as stream:
        for name in ('segment', 'VTKHDF/grid/segment'):
            if name in stream:
                del stream[name]
    code = run(executable, cfg, output, 'nockpt1', args.timeout, is_restarting='yes',
               restarting_from_modelname=str(output / 'nockpt'), restarting_from_frame='1')
    assert code == 22, f'A restart from a frame without checkpoint data exited with {code}'
    assert 'holds no checkpoint data' in (output / 'nockpt1.log').read_text()

    (output / 'comparison.json').write_text(json.dumps(result, indent=2) + '\n')
    assert not result, result
    print(f'PASS: restart from each of frames {starts[0]}-{starts[-1]} reproduces the run; '
          'frames without markers or checkpoint data are refused')


if __name__ == '__main__':
    main()
