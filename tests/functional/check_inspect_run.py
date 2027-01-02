#!/usr/bin/env python3
"""Check what utils/inspect_run.py says about runs in each state.

Usage: check_inspect_run.py EXECUTABLE OUTPUT_DIRECTORY

A finished, a failed, a stopped and a killed run; a frame with a NaN, without its marker file,
without a value that a restart reads, or of an earlier restart revision; a new run under the name of
an earlier one; a name without a run. The frame that the tool names for a restart does restart.
"""
import argparse
import json
import os
from pathlib import Path
import shutil
import signal
import subprocess
import sys
import time

import h5py

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from check_early_stop import STOPPED, model, signal_run
from check_run_files import EXIT_IO_OPEN, EXIT_RUNTIME_NAN, ISOSTASY, RESTART, run, write_case
from des_test_utils import edit_checkpoint, write_config

TOOL = HERE.parents[1] / 'utils' / 'inspect_run.py'
sys.path.insert(0, str(TOOL.parent))
from inspect_run import FRAME_VALUES, MARKER_VALUES, STATE_VALUES


def call(prefix, *options):
    return subprocess.run([sys.executable, str(TOOL), str(prefix), *options], text=True, capture_output=True)


def inspect(prefix):
    """The JSON line of the tool; the text form must work on the same run."""
    done, text = call(prefix, '--json'), call(prefix)
    assert done.returncode == text.returncode == 0, (done.stderr, text.stderr)
    [line] = done.stdout.splitlines()

    def refuse(constant):
        raise AssertionError(f'{constant} is not JSON: {line}')
    report = json.loads(line, parse_constant=refuse)
    # A script matches the values as single words, the text says the state with spaces.
    assert ' ' not in report['state'] and report['state'].replace('_', ' ') in text.stdout, text.stdout
    if report['restart']:
        needs = report['restart']['needs_conversion']
        said = needs + (' (a later build wrote the frame)' if needs == 'unknown' else '')
        assert f'needs utils/convert_checkpoint.py: {said}\n' in text.stdout, (said, text.stdout)
    number = report['unfinished_frame']
    assert ('partial: ' in text.stdout) == (number is not None), text.stdout
    assert number is None or f'partial:  frame {number}, its write did not end\n' in text.stdout, text.stdout
    return report


def check_finished(exe, out):
    folder = out / 'finished'
    run(exe, folder, 0)
    report = inspect(folder / 'run')
    assert (report['state'], report['last_stage']) == ('finished', 'time_loop'), report
    assert report['end']['stopped_by'] == 'max_steps' and report['end']['last_step'] == 2, report
    assert report['frame']['last'] == report['restart']['frame'] == 1, report
    assert report['frame']['step'] == 2 and report['dt_over_median'] == 1, report
    assert report['frame']['nonfinite'] == {} and 0 < report['frame']['min_mesh_quality'] <= 1, report
    assert report['frame']['fields']['temperature']['min'] > 0, report
    assert report['restart']['needs_conversion'] == 'no' and report['unfinished_frame'] is None, report
    # The parts add up to the wall time, each rounded to a millisecond.
    wall = report['end']['wall_time_sec']
    assert abs(sum(report['time_shares'].values()) - 1) * wall < 0.005, report

    # A failed run can have a dt of 0, and a time that DES could not read is "unknown".
    manifest = folder / 'run.manifest'
    record = manifest.read_text()
    for frame in 0, 1:
        edit_checkpoint(folder / f'run.save.{frame:06d}', replace={'dt_sec': 0})
    start = next(line for line in record.splitlines() if line.startswith('start_time'))
    for other in ('start_utc = 2026-09-26T23:53:59Z', 'start_time = unknown'):
        manifest.write_text(record.replace(start, other))
        report = inspect(folder / 'run')
    assert report['frame']['dt_sec'] == 0 and report['dt_over_median'] is None, report
    assert report['restart']['frame'] == 1 and not report['has_files_of_earlier_run'], report

    # .info only lists the frames of the run; without it, those on disk count.
    info = folder / 'run.info'
    rows = info.read_text().splitlines()
    info.write_text(''.join(row.split()[0] + ' 7' * (len(row.split()) - 1) + '\n' for row in rows))
    assert without_age(inspect(folder / 'run')) == without_age(report)
    info.write_text(rows[0] + '\n')
    assert inspect(folder / 'run')['frame']['last'] == 0
    info.unlink()
    assert without_age(inspect(folder / 'run')) == without_age(report)


def without_age(report):
    return {key: value for key, value in report.items() if key != 'newest_file_age_sec'}


def check_frames(exe, out):
    """The restart frame is the last one that a restart can read and that holds no NaN."""
    folder = out / 'frames'
    run(exe, folder, 0, sim__has_separate_marker_file='yes')
    last = folder / 'run.save.000001'

    for revision, needs in ((0, 'yes'), (3, 'maybe'), (99, 'unknown')):
        shutil.copy(f'{last}.vtkhdf', folder / 'kept')
        set_attribute(f'{last}.vtkhdf', 'restart_revision', revision)
        report = inspect(folder / 'run')
        assert report['restart'] == {'frame': 1, 'restart_revision': revision, 'needs_conversion': needs}, report
        shutil.move(folder / 'kept', f'{last}.vtkhdf')

    # A pair of layout revision 4 needs its .chkpt file.
    shutil.copy(f'{last}.vtkhdf', folder / 'kept')
    with h5py.File(f'{last}.vtkhdf', 'r') as f:
        revision = int(f.attrs['restart_revision'])
    set_attribute(f'{last}.vtkhdf', 'revision', 4)
    edit_checkpoint(last, add={'markerset.nmarkers': [1]})
    assert inspect(folder / 'run')['restart']['frame'] == 0
    (folder / 'run.chkpt.000001.vtkhdf').touch()
    assert inspect(folder / 'run')['restart'] == {'frame': 1, 'restart_revision': revision, 'needs_conversion': 'yes'}
    (folder / 'run.chkpt.000001.vtkhdf').unlink()
    shutil.move(folder / 'kept', f'{last}.vtkhdf')

    marker = folder / 'run.marker.000001.vtkhdf'
    marker.rename(folder / 'kept')
    assert inspect(folder / 'run')['restart']['frame'] == 0
    shutil.copy(folder / 'run.marker.000000.vtkhdf', marker)    # of another frame
    assert inspect(folder / 'run')['restart']['frame'] == 0
    (folder / 'kept').replace(marker)
    assert inspect(folder / 'run')['restart']['frame'] == 1

    def one_nan(values):
        values[0] = float('nan')
        return values
    edit_checkpoint(last, replace={'temperature': one_nan})
    report = inspect(folder / 'run')
    assert report['frame']['last'] == 1 and report['frame']['nonfinite'] == {'temperature': 1}, report
    assert report['restart']['frame'] == 0, report

    Path(f'{last}.vtkhdf').write_bytes(b'not a frame')
    report = inspect(folder / 'run')
    assert 'error' in report['frame'] and report['restart']['frame'] == 0, report


def check_damaged(exe, out):
    """A last frame without a value that a restart reads: DES refuses it, and the tool says so and names
    the frame before it."""
    folder = out / 'damaged'
    run(exe, folder, 0)
    last = folder / 'run.save.000001'
    shutil.copy(f'{last}.vtkhdf', folder / 'sound')

    def refused(edit, name, by_des=True):
        edit()
        report, text = inspect(folder / 'run'), call(folder / 'run').stdout
        assert report['frame'] == {'last': 1, 'error': f'holds no {name}'}, (name, report)
        assert report['restart']['frame'] == 0, (name, report)
        assert f'damaged: holds no {name}\n' in text and 'restart:  from frame 0' in text, (name, text)
        if by_des:
            assert name in run(exe, folder, None, **RESTART, sim__max_steps=4), name
        shutil.copy(folder / 'sound', f'{last}.vtkhdf')

    for name in FRAME_VALUES + STATE_VALUES + MARKER_VALUES[1:]:
        refused(lambda: edit_checkpoint(last, drop=[name]), name)

    def empty_steps():
        edit_checkpoint(last, drop=['steps'])
        edit_checkpoint(last, add={'steps': []})
    refused(empty_steps, 'steps', by_des=False)
    refused(lambda: edit_checkpoint(last, drop=['VTKHDF/grid/CellData']), 'VTKHDF/grid/CellData', by_des=False)
    refused(lambda: set_attribute(f'{last}.vtkhdf', 'revision', None), 'revision', by_des=False)
    assert inspect(folder / 'run')['restart']['frame'] == 1

    # A value of the marker file.
    folder = out / 'damaged-markers'
    run(exe, folder, 0, sim__has_separate_marker_file='yes')
    marker = folder / 'run.marker.000001.vtkhdf'
    shutil.copy(marker, folder / 'sound')
    for name in ('steps', 'frame id') + MARKER_VALUES:
        drop_dataset(marker, name)
        report = inspect(folder / 'run')
        assert 'error' not in report['frame'] and report['restart']['frame'] == 0, (name, report)
        shutil.copy(folder / 'sound', marker)


def drop_dataset(path, name):
    with h5py.File(path, 'r+') as f:
        del f[name]


def set_attribute(path, name, value):
    with h5py.File(path, 'r+') as frame:
        if value is None:
            del frame.attrs[name]
        else:
            frame.attrs[name] = value


def check_failed(exe, out):
    folder = out / 'failed'
    run(exe, folder, EXIT_RUNTIME_NAN, control__fixed_dt=0, bc__vbc_val_z1=-1e200, sim__max_steps=50)
    report = inspect(folder / 'run')
    assert (report['state'], report['last_stage']) == ('failed', 'time_loop'), report
    assert report['end']['exit_code'] == EXIT_RUNTIME_NAN and 'NaN' in report['end']['message'], report
    assert report['frame']['nonfinite'] and report['time_shares'] is None, report
    assert report['restart'] is None, report    # the velocity is infinite from frame 0 on


def check_name_used_again(exe, out):
    """The frames of an earlier run do not count for a new one that stops before its first frame."""
    folder = out / 'again'
    run(exe, folder, 0)
    time.sleep(1.1)    # the times in the files have whole seconds
    blocked = folder / 'run.save.000000.vtkhdf.part'
    blocked.mkdir()
    run(exe, folder, EXIT_IO_OPEN)
    blocked.rmdir()
    report = inspect(folder / 'run')
    assert (report['state'], report['last_stage']) == ('failed', 'first_frame'), report
    assert report['frame'] is report['restart'] is None, report
    assert report['has_files_of_earlier_run'], report

    # A restart that fails there continues the run whose frames it keeps.
    run(exe, folder, 0)
    time.sleep(1.1)
    blocked = folder / 'run.save.000001.vtkhdf.part'
    blocked.mkdir()
    run(exe, folder, EXIT_IO_OPEN, **RESTART, sim__max_steps=4)
    report = inspect(folder / 'run')
    assert report['state'] == 'failed' and report['restart']['frame'] == 1, report
    assert not report['has_files_of_earlier_run'], report


def check_interrupted(exe, out):
    """A signal stops one run with a frame and kills the other."""
    for name, signum in (('stopped', signal.SIGTERM), ('killed', signal.SIGKILL)):
        folder = out / name
        folder.mkdir(parents=True, exist_ok=True)
        write_config(folder / 'run.cfg', model('plane_strain_elastic/plane_strain_elastic.cfg', 'run', 10**8))
        code = signal_run(exe, folder, 'run', signum, (folder / 'run.save.000002.vtkhdf').is_file)
        report = inspect(folder / 'run')
        if name == 'stopped':
            assert code == STOPPED and report['state'] == 'stopped', report
            assert report['end']['restart_frame'] == report['restart']['frame'], report
            restart = dict(RESTART, sim__restarting_from_frame=report['restart']['frame'])
            run(exe, folder, 0, **restart, sim__max_steps=report['frame']['step'] + 1)
        else:
            assert (report['state'], report['last_stage']) == ('no_end_record', 'first_frame'), report
            assert report['end'] is report['time_shares'] is None and report['pid'] > 0, report
            assert 0 <= report['newest_file_age_sec'] < 60 and report['restart']['frame'] >= 1, report


def check_unfinished_frame(exe, out):
    """The frame that the last start of the run was writing, not one that an earlier run left."""
    folder = out / 'unfinished'
    run(exe, folder, 0)

    def leave(name, age):
        path = folder / f'run.{name}.vtkhdf.part'
        path.touch()
        os.utime(path, (time.time() - age, time.time() - age))

    leave('save.000018', 3600)
    assert inspect(folder / 'run')['unfinished_frame'] is None
    leave('save.000003', 0)
    leave('marker.000003', 0)
    assert inspect(folder / 'run')['unfinished_frame'] == 3
    # Nothing says when a run without a manifest began.
    (folder / 'run.manifest').unlink()
    (folder / 'run.save.000003.vtkhdf.part').unlink()
    assert inspect(folder / 'run')['unfinished_frame'] == 18


def check_signal_in_adjustment(exe, out):
    folder = out / 'adjustment'
    write_case(folder, ISOSTASY)
    manifest = folder / 'run.manifest'
    signal_run(exe, folder, 'run', signal.SIGTERM,
               lambda: manifest.is_file() and 'setup_time_sec' in manifest.read_text())
    report = inspect(folder / 'run')
    assert (report['state'], report['stages']['adjust'], report['frame']) == ('stopped', 'failed', None), report


def check_no_run(out):
    done = call(out / 'nothing', '--json')
    assert done.returncode == 1 and not done.stdout and 'no run' in done.stderr, done


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument('executable', type=Path)
    parser.add_argument('output', type=Path)
    args = parser.parse_args()
    exe, out = args.executable.resolve(), args.output.resolve()
    for check in (check_finished, check_frames, check_damaged, check_failed, check_name_used_again,
                  check_unfinished_frame, check_interrupted, check_signal_in_adjustment):
        check(exe, out)
    check_no_run(out)
    print('The reports on finished, failed, stopped and killed runs passed.')


if __name__ == '__main__':
    main()
