#!/usr/bin/env python3
"""Check that a run restarts from each of its frames and continues bit-exactly.

Usage: restart_every_frame.py EXECUTABLE CONFIG OUTPUT_DIRECTORY [--set SECTION.KEY=VALUE ...]

1. Every frame holds a checkpoint. A restart from each frame of a run before its
   last step must reproduce every later frame of the fresh run, byte for byte. With
   sim.has_output_during_remeshing, this includes the frames before and after a remesh.
   With monitor.enabled, each restart continues a copy of the fresh run's monitor CSV
   files, which must end equal to the fresh run's.
2. A run with sim.has_marker_output = no must refuse a restart: no frame holds the markers.
3. A restart from a frame without checkpoint data, as the frame written at a fatal error,
   must stop with exit 22.

The output directory keeps the configs, logs and comparison.json.
"""
import argparse
import configparser
import json
from pathlib import Path
import shutil
import subprocess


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


def fields(path):
    """Every dataset of a frame as bytes, with its shape and type."""
    import h5py
    result = {}
    with h5py.File(path, 'r') as stream:
        def read_dataset(name, obj):
            if isinstance(obj, h5py.Dataset):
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


def differences(output, a, b, frames):
    result = {}
    for frame in frames:
        x = fields(output / f'{a}.save.{frame:06d}.vtkhdf')
        y = fields(output / f'{b}.save.{frame:06d}.vtkhdf')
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

    # 2. No marker output: no frame holds the markers.
    assert run(executable, cfg, output, 'nomarkers', args.timeout, is_restarting='no',
               has_marker_output='no') == 0
    code = run(executable, cfg, output, 'nomarkers1', args.timeout, is_restarting='yes',
               restarting_from_modelname=str(output / 'nomarkers'), restarting_from_frame='1')
    assert code != 0, 'A restart from a frame without markers must fail'
    assert 'holds no markers' in (output / 'nomarkers1.log').read_text()

    # 3. A frame without checkpoint data: a copy of frame 1 without the segments.
    import h5py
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
