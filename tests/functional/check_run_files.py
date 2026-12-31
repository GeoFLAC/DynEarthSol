#!/usr/bin/env python3
"""Check the files of runs that fail, are killed or end normally.

Usage: check_run_files.py EXECUTABLE OUTPUT_DIRECTORY

A frame or marker file has its name only when it is complete. A file-size limit stops the write
of a frame over that of an earlier run, once as a write error and once as a kill: the earlier
file stays byte for byte, and only <file>.part is incomplete. The Python readers skip it.

<model>.manifest: a run whose input or setup fails writes no file. A real run writes its start
record before the adjustment; [runtime.stages] then lists each stage that ended, as passed, failed
or skipped, and [runtime.end] gives the error of a failed run. A killed run has no [runtime.end];
its record names the process and the Slurm or PBS job.
2vtk.py does not count a run without a frame. The run creates the directory of sim.modelname, or
stops before the adjustment.
"""
import argparse
import importlib.util
import os
from pathlib import Path
import resource
import signal
import subprocess
import sys
import time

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


def records(folder, name='run'):
    """The records of the manifest, oldest first: {section: {key: value}} each."""
    found = []
    for line in (folder / f'{name}.manifest').read_text().splitlines():
        if line.startswith('['):
            if line == '[runtime.model]':
                found.append({})
            section = found[-1].setdefault(line.strip('[]'), {})
        elif ' = ' in line and not line.startswith('#'):
            key, value = line.split(' = ', 1)
            section[key] = value
    return found


def stages(record):
    """The checklist without the times, which setup, adjust and time_loop must have if they ran."""
    listed = record['runtime.stages']
    result = {k: v for k, v in listed.items() if not k.endswith('_time_sec')}
    for name, value in result.items():
        timed = name in ('setup', 'adjust', 'time_loop') and value != 'skipped'
        assert (f'{name}_time_sec' in listed) == timed, listed
        assert not timed or float(listed[f'{name}_time_sec']) >= 0, listed
    return result


SETUP = {'input': 'passed', 'setup': 'passed'}
NO_ADJUST = {**SETUP, 'adjust': 'skipped'}
FINISHED = {**NO_ADJUST, 'first_frame': 'passed', 'time_loop': 'passed'}
RESTART = dict(sim__is_restarting='yes', sim__restarting_from_modelname='run', sim__restarting_from_frame=1)
# Isostasy of an elastic box under gravity, in steps of 1 s: far longer than this test.
ISOSTASY = dict(control__gravity=10, control__has_moving_mesh='yes', ic__isostasy_adjustment_time_in_yr=1)


def check_failed_start(exe, out):
    """A failed input check or setup leaves every file of a finished run as it is."""
    folder = out / 'start'
    run(exe, folder, 0)
    assert [stages(r) for r in records(folder)] == [FINISHED]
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


def check_failed_run(exe, out):
    """A failure in each stage of a real run is in its record, and a restart keeps the earlier ones."""
    folder = out / 'failed'
    for frame, listed in ((0, {**NO_ADJUST, 'first_frame': 'failed'}), (1, {**FINISHED, 'time_loop': 'failed'})):
        blocked = folder / f'run.save.{frame:06}.vtkhdf.part'   # a folder: the frame cannot open
        blocked.mkdir(parents=True)
        log = run(exe, folder, EXIT_IO_OPEN)
        [record] = records(folder)
        end = record['runtime.end']
        assert stages(record) == listed, record['runtime.stages']
        assert list(end)[:3] == ['end_time', 'stopped_by', 'wall_time'], end
        assert (end['stopped_by'], end['exit_code'], end['exit_category']) == ('error', '20', 'I/O'), end
        assert f"Error: {end['message']}\n" in log and 'H5Fcreate' in end['message'], (end, log)
        assert end['last_step'] == str(2 * frame), end
        blocked.rmdir()

    # The write of a frame fails, below the size of a frame and above that of the text files.
    run(exe, folder, EXIT_IO_RW, size_limit=50000)
    [record] = records(folder)
    assert stages(record) == {**NO_ADJUST, 'first_frame': 'failed'}, record
    assert record['runtime.end']['exit_code'] == str(EXIT_IO_RW), record
    assert 'Writing' in record['runtime.end']['message'], record

    blocked = folder / 'run.monitor_point_0.csv'
    blocked.mkdir()
    run(exe, folder, EXIT_IO_OPEN, monitor__enabled='yes', monitor__num_points=1,
        monitor__points_x='[0.5]', monitor__points_z='[-0.5]')
    blocked.rmdir()
    [record] = records(folder)
    assert stages(record) == {**SETUP, 'adjust': 'failed'}, record
    assert record['runtime.end']['last_step'] == '0', record

    # The velocity passes the setup and overflows in the time loop.
    run(exe, folder, EXIT_RUNTIME_NAN, control__fixed_dt=0, bc__vbc_val_z1=-1e200, sim__max_steps=50)
    [record] = records(folder)
    assert stages(record) == {**FINISHED, 'time_loop': 'failed'}, record
    assert 'NaN' in record['runtime.end']['message'], record

    run(exe, folder, 0)
    blocked = folder / 'run.save.000001.vtkhdf.part'
    blocked.mkdir()
    run(exe, folder, EXIT_IO_OPEN, **RESTART, sim__max_steps=4)
    blocked.rmdir()
    run(exe, folder, 0, **RESTART, sim__max_steps=4)
    assert [stages(r) for r in records(folder)] == \
        [FINISHED, {**NO_ADJUST, 'first_frame': 'failed'}, FINISHED]


def check_adjustment(exe, out):
    """A complete adjustment is listed as passed; a killed one leaves the checklist open."""
    folder = out / 'adjusted'
    run(exe, folder, 0, **{**ISOSTASY, 'ic__isostasy_adjustment_time_in_yr': 1e-6})
    [record] = records(folder)
    assert stages(record) == {**FINISHED, 'adjust': 'passed'}, record

    folder = out / 'killed'
    write_case(folder, ISOSTASY)
    with (folder / 'run.log').open('w') as log:
        process = subprocess.Popen([str(exe), 'run.cfg'], cwd=folder, stdout=log, stderr=subprocess.STDOUT,
                                   env=dict(os.environ, SLURM_JOB_ID='4711', PBS_JOBID='12.server'))
    try:
        for _ in range(300):
            if (folder / 'run.manifest').is_file() and 'setup_time_sec' in (folder / 'run.manifest').read_text():
                break
            assert process.poll() is None, (folder / 'run.log').read_text()[-2000:]
            time.sleep(0.1)
    finally:
        process.kill()
        process.wait()
    [record] = records(folder)
    assert stages(record) == SETUP and 'runtime.end' not in record, record
    assert record['runtime.model']['pid'] == str(process.pid), record
    env = record['runtime.env']
    assert (env['SLURM_JOB_ID'], env['PBS_JOBID']) == ('4711', '12.server'), record


def check_readers(exe, out):
    """A restart from another model that wrote no frame is not the parent of the frames on disk."""
    spec = importlib.util.spec_from_file_location('des2vtk', HERE.parents[1] / '2vtk.py')
    des2vtk = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(des2vtk)
    folder = out / 'readers'
    child = {**RESTART, 'sim__modelname': 'child', 'sim__max_steps': 4}
    run(exe, folder, 0)
    blocked = folder / 'child.save.000001.vtkhdf.part'
    blocked.mkdir()
    run(exe, folder, EXIT_IO_OPEN, **child)
    blocked.rmdir()
    assert des2vtk.read_run_records(str(folder / 'child')) == []
    run(exe, folder, 0, **child)
    assert len(records(folder, 'child')) == 2 and len(des2vtk.read_run_records(str(folder / 'child'))) == 1
    parent, frame = des2vtk.restart_origin(str(folder / 'child'))
    assert (Path(parent).resolve(), frame) == ((folder / 'run').resolve(), 1), (parent, frame)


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
    for check in (check_frame_write, check_failed_start, check_failed_run, check_adjustment,
                  check_readers, check_directory):
        check(exe, out)
    print('The files of failed, killed and finished runs passed.')


if __name__ == '__main__':
    main()
