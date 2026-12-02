#!/usr/bin/env python3
"""Check that a run restarts from each of its frames and continues bit-exactly.

Usage: restart_every_frame.py EXECUTABLE CONFIG OUTPUT_DIRECTORY [--set SECTION.KEY=VALUE ...]

1. A fresh run writes a checkpoint in every frame. A restart from each frame but the
   last must reproduce every later frame of the fresh run, byte for byte.
2. A run with sim.checkpoint_frame_interval = 2 must refuse a restart from frame 1,
   which has no checkpoint, and continue bit-exactly from frame 2.
3. A run with sim.has_marker_output = no must refuse a restart: no frame holds the markers.

The output directory keeps the configs, logs and comparison.json.
"""
import argparse
import configparser
import json
from pathlib import Path
import subprocess


# These differ between two processes; every other dataset must be equal.
PER_PROCESS = ('walltime_sec',)


def run(executable, cfg, output, name, timeout, **sim):
    cfg['sim'].update(modelname=name, **sim)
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


def frames_of(output, name):
    return sorted(int(p.name.split('.')[2]) for p in output.glob(name + '.save.*.vtkhdf'))


def differences(output, a, b, frames):
    result = {}
    for frame in frames:
        for kind in ('save', 'chkpt'):
            path = output / f'{a}.{kind}.{frame:06d}.vtkhdf'
            if kind == 'chkpt' and not path.exists():
                continue
            x = fields(path)
            y = fields(output / f'{b}.{kind}.{frame:06d}.vtkhdf')
            diff = sorted(key for key in x.keys() | y.keys()
                          if key.split('/')[-1] not in PER_PROCESS and x.get(key) != y.get(key))
            if diff:
                result[f'{b}.{kind}.{frame}'] = diff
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
        cfg[section][option] = value
    if cfg.getint('mesh', 'meshing_option', fallback=1) in (90, 91):
        poly = Path(cfg['mesh']['poly_filename'])
        if not poly.is_absolute():
            cfg['mesh']['poly_filename'] = str((args.source.resolve().parent / poly).resolve())

    result = {}

    # 1. A checkpoint in every frame; restart from each.
    assert run(executable, cfg, output, 'fresh', args.timeout, is_restarting='no',
               checkpoint_frame_interval='1', has_initial_checkpoint='yes') == 0
    frames = frames_of(output, 'fresh')
    assert len(frames) > 2, 'The config must write more than two frames'
    for frame in frames[:-1]:
        name = f'from{frame}'
        code = run(executable, cfg, output, name, args.timeout, is_restarting='yes',
                   restarting_from_modelname=str(output / 'fresh'),
                   restarting_from_frame=str(frame))
        assert code == 0, f'Restart from frame {frame} exited with {code}'
        assert frames_of(output, name) == [f for f in frames if f >= frame], name
        result.update(differences(output, 'fresh', name, [f for f in frames if f > frame]))

    # 2. Checkpoints in every second frame.
    assert run(executable, cfg, output, 'sparse', args.timeout, is_restarting='no',
               checkpoint_frame_interval='2') == 0
    code = run(executable, cfg, output, 'refused', args.timeout, is_restarting='yes',
               restarting_from_modelname=str(output / 'sparse'), restarting_from_frame='1')
    assert code != 0, 'A restart from a frame without a checkpoint must fail'
    assert run(executable, cfg, output, 'sparse2', args.timeout, is_restarting='yes',
               restarting_from_modelname=str(output / 'sparse'), restarting_from_frame='2') == 0
    assert frames_of(output, 'sparse2') == [f for f in frames if f >= 2]
    result.update(differences(output, 'sparse', 'sparse2', [f for f in frames if f > 2]))

    # 3. No marker output: not even a checkpoint frame holds the markers.
    assert run(executable, cfg, output, 'nomarkers', args.timeout, is_restarting='no',
               checkpoint_frame_interval='1', has_marker_output='no') == 0
    code = run(executable, cfg, output, 'nomarkers1', args.timeout, is_restarting='yes',
               restarting_from_modelname=str(output / 'nomarkers'), restarting_from_frame='1')
    assert code != 0, 'A restart from a frame without markers must fail'
    assert 'holds no markers' in (output / 'nomarkers1.log').read_text()

    (output / 'comparison.json').write_text(json.dumps(result, indent=2) + '\n')
    assert not result, result
    print(f'PASS: restart from each of frames {frames[0]}-{frames[-2]} reproduces the run; '
          'frames without a checkpoint or without markers are refused')


if __name__ == '__main__':
    main()
