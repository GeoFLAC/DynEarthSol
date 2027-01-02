#!/usr/bin/env python
'''Say how a run ended or how far it is, whether its last frame is sound, and where to restart it.

Reads <modelname>.manifest, .info and the frames, and changes nothing. The exit code is 0 when the
inspection worked, whatever the state of the run, and 1 when no run has that name.
doc/provenance.md describes the fields of the --json line.

Usage: python utils/inspect_run.py <modelname> [--json]
       <modelname> may include a directory prefix, no extension.
'''
import argparse
from datetime import datetime
import glob
import json
import math
import os
import re
import sys
import time

# A run on some network file systems cannot lock its files.
os.environ['HDF5_USE_FILE_LOCKING'] = 'FALSE'

import h5py
import numpy as np

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from Dynearthsol import frames_on_disk, manifest_records, marker_filename
from convert_checkpoint import FILE_REVISION, PAIR_REVISION, RESTART_REVISION

# The single values that every restart reads, as restart() in dynearthsol.cxx does: those of every
# frame, those of a frame with checkpoint data, and those of the markers.
FRAME_VALUES = ('steps', 'nnode', 'nelem', 'nseg', 'time_sec')
STATE_VALUES = ('info_display_next_step', 'compensation_pressure', 'bottom_temperature', 'dt', 'last step dt',
                'max_global_vel_mag', 'reference_frame_time', 'last_remesh_time', 'nremesh', 'max_surf_vel')
MARKER_VALUES = ('markerset.nmarkers', 'markerset.last_id', 'markerset.reserved_space')

TIMES = ('init', 'compute', 'remesh', 'output', 'phase_change', 'surface')


def number(text):
    '''A value of the manifest as a number, if it is one.'''
    for kind in (int, float):
        try:
            return kind(text)
        except ValueError:
            pass
    return text


def run_state(end):
    if end is None:
        return 'no_end_record'
    if end['stopped_by'] == 'error':
        return 'failed'
    return 'finished' if end['stopped_by'] in ('max_steps', 'max_time_in_yr') else 'stopped'


def first_start(records):
    '''When the run of the last record began, before its restarts under the same name; None if the
    manifest does not reach back to it.'''
    for record in reversed(records):
        run = record['runtime.model']
        if run['restarting'] != 'yes' or \
                os.path.normpath(run['restart_from_model']) != os.path.normpath(run['modelname']):
            return instant(run.get('start_time', 'unknown'))    # builds before 2026-09-26 wrote start_utc
    return None


def instant(text):
    '''A time of DES, such as 2026-09-26T18:53:59-05:00 CDT; None for "unknown".'''
    return None if text == 'unknown' else datetime.fromisoformat(text.split()[0])


def listed_frames(model):
    '''The frames of the run, which are the rows of .info; empty without .info. The last row does not
    count if its write is not complete.'''
    if not os.path.isfile(model + '.info'):
        return set()
    with open(model + '.info') as f:
        return {int(line.split()[0]) for line in f if line.endswith('\n')}


def is_of_earlier_run(path, start):
    '''Whether the frame was written before the run began. A fresh run keeps the .info and the frames
    of an earlier run of its name until it writes its first frame.'''
    try:
        with h5py.File(path, 'r') as f:
            written = instant(f['provenance'].attrs.get('write_time', 'unknown') if 'provenance' in f else 'unknown')
    except OSError:
        return False
    return written is not None and written < start


def write_times(paths):
    '''{path: the time of its last write}, without the files that do not exist. A run that goes on
    renames its .part files at any moment.'''
    times = {}
    for path in paths:
        try:
            times[path] = os.path.getmtime(path)
        except FileNotFoundError:
            pass    # never written, or the run has just renamed it
    return times


def unfinished_frame(parts, start):
    '''The frame that the run was writing at its end, None if it ended every write. A run writes one
    frame at a time, so an older .part file is what an earlier run left.'''
    frames = [(written, path) for path, written in parts.items() if re.search(r'\.save\.\d+\.vtkhdf\.part$', path)]
    if not frames:
        return None
    written, path = max(frames)
    return None if start and written < start.timestamp() else int(path.split('.')[-3])


def nonfinite(f):
    '''{dataset: count of NaN and Inf} of a frame or marker file, for those that hold any.'''
    counts = {}
    for name, data in f.items():
        if isinstance(data, h5py.Dataset) and data.dtype.kind == 'f':
            bad = int(np.count_nonzero(~np.isfinite(data[...])))
            if bad:
                counts[name] = bad
    return counts


def field_ranges(f):
    '''{field: its finite extrema over all components} of the nodal and element fields of a frame.'''
    ranges = {}
    for group in ('PointData', 'CellData'):
        for name in f['VTKHDF/grid/' + group]:
            values = f[name][...]
            values = values[np.isfinite(values)]
            if values.size:
                ranges[name] = dict(min=values.min().item(), max=values.max().item())
    return ranges


def value(f, name):
    '''A single value of a frame, None if it does not hold it.'''
    return None if absent(f, [name]) else f[name][0].item()


def absent(f, names):
    return [name for name in names if name not in f or not f[name].size]


def damage(f):
    '''What a frame of its revision should hold and does not; empty for a sound one.'''
    if 'revision' not in f.attrs:
        return ['revision']
    lost = ['VTKHDF/grid/' + group for group in ('PointData', 'CellData') if 'VTKHDF/grid/' + group not in f]
    # utils/convert_checkpoint.py adds what an earlier revision does not hold.
    if f.attrs['revision'] == FILE_REVISION:
        lost += absent(f, FRAME_VALUES)
        # The frame of a fatal error holds no segments and no checkpoint data.
        if 'segment' in f and f.attrs.get('restart_revision', 0) == RESTART_REVISION:
            lost += absent(f, STATE_VALUES)
            if 'markerset.nmarkers' in f:
                lost += absent(f, MARKER_VALUES)
    return lost


def describe_frame(frame, path):
    try:
        with h5py.File(path, 'r') as f:
            lost = damage(f)
            if lost:
                return dict(last=frame, error='holds no ' + ', '.join(lost))
            ranges = field_ranges(f)
            return dict(last=frame, step=value(f, 'steps'),
                        time_yr=value(f, 'time_yr'), dt_sec=value(f, 'dt_sec'),
                        walltime_sec=value(f, 'walltime_sec'), nnode=value(f, 'nnode'), nelem=value(f, 'nelem'),
                        nonfinite=nonfinite(f),
                        min_mesh_quality=ranges.get('mesh quality', {}).get('min'), fields=ranges)
    except OSError as e:
        return dict(last=frame, error=str(e))


def dt_over_median(frames):
    '''The dt of the last frame over the median of all; None if the last one has none or the median is 0.'''
    times = []
    for _, path in frames:
        try:
            with h5py.File(path, 'r') as f:
                times.append(value(f, 'dt_sec'))
        except OSError:
            times.append(None)
    if not times or times[-1] is None:
        return None
    median = np.median([dt for dt in times if dt is not None]).item()
    return times[-1] / median if median else None


def needs_conversion(layout, revision):
    '''Whether a restart of this version needs utils/convert_checkpoint.py for the frame, as
    check_restart_revision() in dynearthsol.cxx decides.'''
    if layout == PAIR_REVISION:
        return 'yes'
    if revision > RESTART_REVISION:
        return 'unknown'    # a later build wrote it
    if revision == RESTART_REVISION:
        return 'no'
    return 'maybe' if revision >= 1 else 'yes'    # maybe: it depends on the cfg


def restart_from(model, frame, path):
    '''What a restart needs to know about the frame; None if none can read it, or if it holds NaN.'''
    try:
        with h5py.File(path, 'r') as f:
            if damage(f):
                return None
            layout, revision = int(f.attrs['revision']), int(f.attrs.get('restart_revision', 0))
            has_markers = 'markerset.nmarkers' in f
            if layout == PAIR_REVISION:
                readable = has_markers and os.path.isfile('%s.chkpt.%06d.vtkhdf' % (model, frame))
            else:
                readable = layout == FILE_REVISION and 'segment' in f and \
                    (has_markers or is_marker_file(marker_filename(model, frame), f))
            if not readable or nonfinite(f):
                return None
    except OSError:
        return None
    return dict(frame=frame, restart_revision=revision, needs_conversion=needs_conversion(layout, revision))


def is_marker_file(path, f):
    '''Whether path holds the markers of the open frame f, all of them finite.'''
    if not os.path.isfile(path):
        return False
    with h5py.File(path, 'r') as marker:
        if absent(f, ['frame id']) or absent(marker, ('steps', 'frame id') + MARKER_VALUES):
            return False
        return marker['frame id'][0] == f['frame id'][0] and not nonfinite(marker)


def inspect(model):
    '''The report on a run, None if no run has that name.'''
    records = manifest_records(model)
    listed = listed_frames(model)
    on_disk = frames_on_disk(model)
    if not records and not on_disk:
        return None
    # Later frames on disk are of an earlier run of its name.
    frames = [(frame, path) for frame, path in on_disk if not listed or frame in listed]
    start = first_start(records)
    has_earlier = bool(start and frames and is_of_earlier_run(frames[-1][1], start))
    if has_earlier:
        frames = []

    record = records[-1] if records else {}
    stages = [(name, result) for name, result in record.get('runtime.stages', {}).items()
              if not name.endswith('_time_sec')]
    end = record.get('runtime.end')
    end = {key: number(value) for key, value in end.items()} if end else None
    parts = write_times(glob.glob(glob.escape(model) + '.*.part'))
    others = write_times([model + '.manifest', model + '.info'] + [path for _, path in on_disk[-1:]])
    newest = max([*others.values(), *parts.values()])
    shares = None
    if end and end.get('wall_time_sec') and 'compute_time_sec' in end:
        shares = {name: end[name + '_time_sec'] / end['wall_time_sec'] for name in TIMES if name + '_time_sec' in end}
    restarts = (restart_from(model, frame, path) for frame, path in reversed(frames))
    return dict(
        model=model,
        state=run_state(end) if records else 'no_manifest',
        last_stage=stages[-1][0] if stages else None,
        stages=dict(stages),
        runner=record.get('runtime.host', {}).get('runner'),
        pid=number(record.get('runtime.model', {}).get('pid', '')) or None,
        newest_file_age_sec=round(time.time() - newest, 1),
        end=end,
        time_shares=shares,
        dt_over_median=dt_over_median(frames),
        frame=describe_frame(*frames[-1]) if frames else None,
        restart=next((r for r in restarts if r), None),
        has_files_of_earlier_run=has_earlier,
        unfinished_frame=unfinished_frame(
            parts, instant(record.get('runtime.model', {}).get('start_time', 'unknown'))))


def without_nan(value):
    '''The value with null for each NaN and Inf, which JSON does not have.'''
    if isinstance(value, dict):
        return {key: without_nan(item) for key, item in value.items()}
    return None if isinstance(value, float) and not math.isfinite(value) else value


def as_text(report):
    end, frame, restart = (report[key] for key in ('end', 'frame', 'restart'))
    lines = ['%s: %s' % (report['model'], report['state'].replace('_', ' '))]
    if report['stages']:
        lines.append('stages:   ' + ', '.join('%s %s' % stage for stage in report['stages'].items()))
    if end:
        lines.append('end:      %s at %s' % (end['stopped_by'], end.get('end_time', 'unknown time'))
                     + (', exit code %s' % end['exit_code'] if 'exit_code' in end else ''))
        if 'message' in end:
            lines.append('message:  %s' % end['message'])
    else:
        lines.append('activity: newest file %.0f s old' % report['newest_file_age_sec']
                     + ('; process %(pid)s of %(runner)s' % report if report['pid'] else ''))
    if report['time_shares']:
        lines.append('time:     ' + ', '.join('%s %.0f%%' % (name, 100 * share)
                                               for name, share in report['time_shares'].items()))
    if frame and None not in (frame.get('step'), frame.get('time_yr')):
        lines.append('progress: frame %(last)d, step %(step)d, %(time_yr).6g yr' % frame
                     + (', dt %.4g s' % frame['dt_sec'] if frame['dt_sec'] is not None else '')
                     + (' (%.3g of the median)' % report['dt_over_median']
                        if report['dt_over_median'] is not None else ''))
    if frame:
        lines.append('frame %d:  ' % frame['last'] + (
            'damaged: ' + frame['error'] if 'error' in frame else
            'NaN or Inf in ' + ', '.join('%s (%d)' % item for item in frame['nonfinite'].items())
            if frame['nonfinite'] else 'no NaN or Inf')
            + (', lowest mesh quality %.3g' % frame['min_mesh_quality']
               if frame.get('min_mesh_quality') is not None else ''))
    if report['has_files_of_earlier_run']:
        lines.append('frames:   none yet; those of this name are of an earlier run')
    if restart:
        lines.append('restart:  from frame %(frame)d, needs utils/convert_checkpoint.py: %(needs_conversion)s' % restart
                     + (' (a later build wrote the frame)' if restart['needs_conversion'] == 'unknown' else ''))
    else:
        lines.append('restart:  no frame to restart from')
    if report['unfinished_frame'] is not None:
        lines.append('partial:  frame %d, its write did not end' % report['unfinished_frame'])
    return '\n'.join(lines)


def main():
    p = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    p.add_argument('modelname', help='model output path prefix, no extension')
    p.add_argument('--json', action='store_true', help='print one line of JSON')
    args = p.parse_args()
    report = inspect(args.modelname)
    if report is None:
        sys.exit('Error: no run %s: neither a .manifest nor a .save.NNNNNN.vtkhdf frame' % args.modelname)
    print(json.dumps(without_nan(report), allow_nan=False) if args.json else as_text(report))


if __name__ == '__main__':
    main()
