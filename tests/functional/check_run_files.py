#!/usr/bin/env python3
"""Check the files of runs that fail, are killed or end normally.

Usage: check_run_files.py EXECUTABLE OUTPUT_DIRECTORY

A frame or marker file has its name only when it is complete. A file-size limit stops the write
of a frame over that of an earlier run, once as a write error and once as a kill: the earlier
file stays byte for byte, and only <file>.part is incomplete. The Python readers skip it.
"""
import argparse
import os
from pathlib import Path
import resource
import signal
import subprocess
import sys

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1])]
from des_test_utils import digest, read_config, write_config

BASE = HERE / 'plane_strain_elastic' / 'plane_strain_elastic.cfg'
EXIT_IO_RW = 21


def run(exe, folder, expect, *, size_limit=None, kill=False, **settings):
    """One run of the base case in folder, with settings such as sim__max_steps=1; its output.
    size_limit: no file can grow past it; the write then fails, or kills the run (kill)."""
    folder.mkdir(parents=True, exist_ok=True)
    cfg = read_config(BASE)
    cfg['sim'].update(modelname='run', has_marker_output='yes')
    for key, value in settings.items():
        section, name = key.split('__')
        if section not in cfg:
            cfg.add_section(section)
        cfg[section][name] = str(value)
    write_config(folder / 'run.cfg', cfg)

    def limit():
        signal.signal(signal.SIGXFSZ, signal.SIG_DFL if kill else signal.SIG_IGN)
        resource.setrlimit(resource.RLIMIT_CORE, (0, 0))
        resource.setrlimit(resource.RLIMIT_FSIZE, (size_limit, size_limit))
    done = subprocess.run([str(exe), 'run.cfg'], cwd=folder, text=True, timeout=120,
                          env=dict(os.environ, OMP_NUM_THREADS='1'),
                          stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                          preexec_fn=limit if size_limit else None)
    assert done.returncode == expect, (folder.name, expect, done.returncode, done.stdout[-2000:])
    return done.stdout


def hashes(folder, pattern='*'):
    return {p.name: digest(p) for p in sorted(folder.glob(pattern)) if p.is_file()}


def check_frame_write(exe, out):
    from Dynearthsol import frames_on_disk
    for separate in ('no', 'yes'):
        for kill in (False, True):
            folder = out / f'frame-{separate}-{kill}'
            options = dict(sim__has_separate_marker_file=separate)
            run(exe, folder, 0, **options)
            old = hashes(folder, '*.vtkhdf')
            assert len(old) == (4 if separate == 'yes' else 2), old
            # One limit stops each file early, but lets the text files pass. The other stops the
            # frame at its end, when the marker file is complete.
            for limit in (min(p.stat().st_size for p in folder.glob('*.vtkhdf')) // 2,
                          (folder / 'run.save.000000.vtkhdf').stat().st_size - 500):
                run(exe, folder, -signal.SIGXFSZ if kill else EXIT_IO_RW,
                    size_limit=limit, kill=kill, **options)
                assert hashes(folder, '*.vtkhdf') == old, (folder, limit)
            assert list(folder.glob('run.*.000000.vtkhdf.part')), folder
            assert [f for f, _ in frames_on_disk(str(folder / 'run'))] == [0, 1], folder
            # The next run completes what the failed one left.
            run(exe, folder, 0, **options)
            assert not list(folder.glob('*.part')) and len(hashes(folder, '*.vtkhdf')) == len(old)


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument('executable', type=Path)
    parser.add_argument('output', type=Path)
    args = parser.parse_args()
    exe, out = args.executable.resolve(), args.output.resolve()
    check_frame_write(exe, out)
    print('The files of failed, killed and finished runs passed.')


if __name__ == '__main__':
    main()
