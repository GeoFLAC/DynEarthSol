#!/usr/bin/env python3
"""Check the files of runs that fail, are killed or end normally.

Usage: check_run_files.py EXECUTABLE OUTPUT_DIRECTORY

A frame or marker file has its name only when it is complete. A file-size limit stops the write
of a frame over that of an earlier run, once as a write error and once as a kill: the earlier
file stays byte for byte, and only <file>.part is incomplete. The Python readers skip it.

A run whose input or setup fails writes no file. The run creates the directory of sim.modelname, or
stops before the adjustment.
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
EXIT_CONFIG_VALUE, EXIT_IO_OPEN, EXIT_IO_RW = 11, 20, 21
EXIT_RUNTIME_NAN = 50


def write_case(folder, settings):
    """run.cfg in folder: the base case with settings such as sim__max_steps=1."""
    folder.mkdir(parents=True, exist_ok=True)
    cfg = read_config(BASE)
    cfg['sim'].update(modelname='run', has_marker_output='yes')
    for key, value in settings.items():
        section, name = key.split('__')
        if section not in cfg:
            cfg.add_section(section)
        cfg[section][name] = str(value)
    write_config(folder / 'run.cfg', cfg)


def run(exe, folder, expect, *, size_limit=None, kill=False, **settings):
    """One run of write_case() that ends with exit code expect, None for any error; its output.
    size_limit: no file can grow past it; the write then fails, or kills the run (kill)."""
    write_case(folder, settings)

    def limit():
        signal.signal(signal.SIGXFSZ, signal.SIG_DFL if kill else signal.SIG_IGN)
        resource.setrlimit(resource.RLIMIT_CORE, (0, 0))
        resource.setrlimit(resource.RLIMIT_FSIZE, (size_limit, size_limit))
    done = subprocess.run([str(exe), 'run.cfg'], cwd=folder, text=True, timeout=120,
                          env=dict(os.environ, OMP_NUM_THREADS='1'),
                          stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                          preexec_fn=limit if size_limit else None)
    ok = done.returncode == expect if expect is not None else done.returncode > 0
    assert ok, (folder.name, expect, done.returncode, done.stdout[-2000:])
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


RESTART = dict(sim__is_restarting='yes', sim__restarting_from_modelname='run', sim__restarting_from_frame=1)
# Isostasy of an elastic box under gravity, in steps of 1 s: far longer than this test.
ISOSTASY = dict(control__gravity=10, control__has_moving_mesh='yes', ic__isostasy_adjustment_time_in_yr=1)


def check_failed_start(exe, out):
    """A failed input check or setup leaves every file of a finished run as it is."""
    folder = out / 'start'
    run(exe, folder, 0)
    old = hashes(folder)
    for name, code, settings in (
            ('unknown key', EXIT_CONFIG_VALUE, dict(mesh__bogus=1)),
            ('missing mesh file', None, dict(mesh__meshing_option=90, mesh__poly_filename='none.poly')),
            ('dt = 0 in the setup', EXIT_RUNTIME_NAN, dict(control__fixed_dt=0, bc__vbc_val_z1=-1e308)),
            ('missing restart frame', None, {**RESTART, 'sim__restarting_from_frame': 7})):
        run(exe, folder, code, **settings)
        new = hashes(folder)
        assert {k: v for k, v in new.items() if k != 'run.cfg'} == \
            {k: v for k, v in old.items() if k != 'run.cfg'}, name


def check_directory(exe, out):
    folder = out / 'directory'
    run(exe, folder, 0, sim__modelname='new/deeper/run')
    assert (folder / 'new/deeper/run.save.000001.vtkhdf').is_file()
    (folder / 'file').write_text('')
    log = run(exe, folder, EXIT_IO_OPEN, sim__modelname='file/run', **ISOSTASY)
    assert "'file/' of sim.modelname" in log and 'Adjusting isostasy' not in log, log[-2000:]
    # Also without a directory in the name. Root can write anywhere.
    folder = out / 'read-only'
    write_case(folder, ISOSTASY)
    folder.chmod(0o555)
    try:
        if not os.access(folder, os.W_OK):
            done = subprocess.run([str(exe), 'run.cfg'], cwd=folder, text=True, capture_output=True, timeout=120)
            assert done.returncode == EXIT_IO_OPEN and 'Adjusting isostasy' not in done.stdout, done
    finally:
        folder.chmod(0o755)


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument('executable', type=Path)
    parser.add_argument('output', type=Path)
    args = parser.parse_args()
    exe, out = args.executable.resolve(), args.output.resolve()
    for check in (check_frame_write, check_failed_start, check_directory):
        check(exe, out)
    print('The files of failed, killed and finished runs passed.')


if __name__ == '__main__':
    main()
