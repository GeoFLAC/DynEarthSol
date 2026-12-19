#!/usr/bin/env python3
"""Check that a run restarts from each of its frames and continues bit-exactly.

Usage: restart_every_frame.py EXECUTABLE CONFIG OUTPUT_DIRECTORY [--set SECTION.KEY=VALUE ...]
                              [--jobs N] [--restarts-only]

1. Every frame holds a checkpoint. A restart from each frame of a run before its
   last step must reproduce every later frame of the fresh run, byte for byte. With
   sim.has_output_during_remeshing, this includes the frames before and after a remesh.
   The restarted frame must hold the averaged fields of the frame it repeats, as arrays where
   that frame has arrays and as second names of the step's own fields where it has those.
   Every frame of the fresh run and of each restart holds the same names.
   With monitor.enabled, each restart continues a copy of the fresh run's monitor CSV
   files, which must end equal to the fresh run's. The restarts run --jobs at a time, each
   on one thread, so a comparison never depends on the order of a parallel sum.
2. The markers in their own files (sim.has_separate_marker_file) must continue
   bit-exactly across a restart from frame 1: from such a run with the switch off, from
   a run with the markers in the frames with the switch on, and from such a run's frame
   as utils/convert_checkpoint.py copies it with its marker file. A frame with the marker
   file of another write must stop the restart with exit 22 and the converter, and
   Dynearthsol.py must not take it: frame 2 with the equal marker file that the restart from
   the converted frame 1 wrote, and frame 1 with the marker file of frame 2. With its own
   marker file whose marker times are changed, frame 1 must restart. A frame with the
   markers, converted into a directory that holds an earlier conversion with its marker
   file, must keep that pair as <file>.old, byte for byte. A conversion whose last replace
   fails, and one that stops on a .info of another run, must leave the earlier conversion
   in the directory as it was. Frame 1 with a later restart revision, as a later build
   writes, in both files or in the marker file alone, must stop the restart with exit 22
   and the converter before it writes anything.
3. A run with sim.has_marker_output = no must refuse a restart, and the converter its frame:
   no frame holds the markers.
4. A restart from a frame without checkpoint data, as the frame written at a fatal error,
   must stop with exit 22. So must one from a frame without the restart revision, as a build
   before it wrote; after utils/convert_checkpoint.py it must continue bit-exactly.
5. A restart reads no .info: one from a copy of frame 1 alone must continue bit-exactly.
6. Dynearthsol.py, on a copy of the fresh run: the frames are the frame column of .info, and
   each frame's step, time and mesh sizes are the frame's own (time to the bit, not .info's 7
   digits). A frame whose file is gone, or that lacks these values (as from a build that did
   not write them), takes its .info row. Without .info, the frames are those on disk.

--restarts-only runs part 1 alone: parts 2-6 do not depend on the dimension.

The output directory keeps the configs, logs and comparison.json.
"""
import argparse
from concurrent.futures import ThreadPoolExecutor
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))   # Dynearthsol.py
from des_test_utils import check_same_fields, read_config, run_des
CONVERTER = ROOT / 'utils' / 'convert_checkpoint.py'
sys.path.insert(0, str(CONVERTER.parent))
from convert_checkpoint import FILE_REVISION, PAIR_REVISION, RESTART_REVISION  # the revisions' one place
from convert_checkpoint import COMPACTION_RECORDS, RECORD_GROUPS
SIDE_SUPPORT_DIRECT = 1   # the restart revision before the side wall support reference


# These differ between two processes; every other dataset must be equal.
PER_PROCESS = ('walltime_sec', 'frame id')


def run(executable, cfg, output, name, timeout, **sim):
    cfg['sim'].update(modelname=name, **sim)
    if cfg.has_section('monitor'):
        cfg['monitor']['output_prefix'] = name + '_monitor'
    return run_des(executable, output, name, cfg, timeout, check=False).returncode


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


AVERAGED = ('velocity averaged', 'plastic strain-rate averaged', 'strain-rate averaged',
            'stress averaged')


def averaged_values(output, name, frame):
    """The averaged arrays of a frame, by name: their bytes, and whether each is a second name
    of the step's own array, which visititems() in fields() does not visit."""
    import h5py
    with h5py.File(output / f'{name}.save.{frame:06d}.vtkhdf', 'r') as stream:
        return {n: (stream[n][()].tobytes(), stream[n] == stream[n[:-len(' averaged')]])
                for n in AVERAGED if n in stream}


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


def check_readers(output, frames):
    """Part 6, on a copy of the fresh run's frames and .info in output/readers."""
    import h5py
    import Dynearthsol
    d = output / 'readers'
    d.mkdir()
    for path in [output / 'fresh.info'] + [output / f'fresh.save.{f:06d}.vtkhdf' for f in frames]:
        shutil.copyfile(path, d / path.name)
    model = str(d / 'fresh')
    frame_file = lambda f: d / f'fresh.save.{f:06d}.vtkhdf'

    def values(frame):
        with h5py.File(frame_file(frame), 'r') as stream:
            return dict(steps=int(stream['steps'][0]), time=float(stream['time_sec'][0]),
                        nnode=int(stream['nnode'][0]), nelem=int(stream['nelem'][0]))

    def read(des, i):
        return dict(steps=des.steps[i], time=des.time[i], nnode=des.nnode_list[i],
                    nelem=des.nelem_list[i])

    rows = [line.split() for line in (d / 'fresh.info').read_text().splitlines() if line.strip()]
    row_of = {int(r[0]): dict(steps=int(r[1]), time=float(r[2]), nnode=int(r[5]),
                              nelem=int(r[6])) for r in rows}
    assert [int(r[0]) for r in rows] == frames, 'fresh.info does not list the frames on disk'
    assert any(row_of[f]['time'] != values(f)['time'] for f in frames), \
        'the .info times equal the frames\'; the check cannot tell the two sources apart'
    gone, old = frames[2], frames[1]
    des = Dynearthsol.Dynearthsol(model)
    assert des.frames == frames, des.frames
    for i, f in enumerate(frames):
        assert read(des, i) == values(f), (f, read(des, i))
    # A frame whose file is gone, and a frame without the values: their .info rows.
    shutil.move(frame_file(gone), d / 'gone.vtkhdf')
    with h5py.File(frame_file(old), 'r+') as stream:
        del stream['steps']
    des = Dynearthsol.Dynearthsol(model)
    assert des.frames == frames, des.frames
    for f in (gone, old):
        assert read(des, frames.index(f)) == row_of[f], f
    # Without .info: the frames on disk.
    (d / 'fresh.info').unlink()
    des = Dynearthsol.Dynearthsol(model)
    assert des.frames == [f for f in frames if f != gone], des.frames


def convert(output, model, frame, outdir):
    return subprocess.run([sys.executable, str(CONVERTER), str(output / model), str(frame),
                           '-o', str(output / outdir)], capture_output=True, text=True)


def check_frame_id(executable, cfg, output, timeout):
    '''The fresh run's frames, which hold their markers, hold distinct ids; frames of the split
    run with the marker file of another write, and with their own marker file edited.'''
    import h5py
    import Dynearthsol

    ids = []
    for path in sorted(output.glob('fresh.save.*.vtkhdf')):
        with h5py.File(path, 'r') as stream:
            ids.append(int(stream['frame id'][0]))
    assert len(ids) > 2 and len(set(ids)) == len(ids), f'The fresh frames hold the ids {ids}'

    def pair(name, frame, marker):
        shutil.copyfile(output / f'split.save.{frame:06d}.vtkhdf',
                        output / f'{name}.save.{frame:06d}.vtkhdf')
        shutil.copyfile(output / marker, output / f'{name}.marker.{frame:06d}.vtkhdf')
        return output / f'{name}.marker.{frame:06d}.vtkhdf'

    # Frame 2 with fromconverted's marker file of frame 2, which equals split's but for its id
    # (main() compares the two): another run of the same mesh and step.
    pair('rerun', 2, 'fromconverted.marker.000002.vtkhdf')
    code = run(executable, cfg, output, 'rerun2', timeout, is_restarting='yes',
               restarting_from_modelname=str(output / 'rerun'), restarting_from_frame='2')
    assert code == 22, f'A restart with the marker file of another run exited with {code}'
    assert 'frame ids differ' in (output / 'rerun2.log').read_text()
    # Frame 1 with the marker file of frame 2: another step of the same run.
    pair('stepped', 1, 'split.marker.000002.vtkhdf')
    for name, frame in (('rerun', 2), ('stepped', 1)):
        converted = convert(output, name, frame, name + '-converted')
        assert converted.returncode != 0 and 'frame ids differ' in converted.stderr, converted
        assert Dynearthsol.Dynearthsol(str(output / name)).marker_file(frame) is None, name

    with h5py.File(pair('edited', 1, 'split.marker.000001.vtkhdf'), 'r+') as stream:
        stream['VTKHDF/markerset/PointData/markerset.time'][...] += 1.0
    code = run(executable, cfg, output, 'edited1', timeout, is_restarting='yes',
               restarting_from_modelname=str(output / 'edited'), restarting_from_frame='1')
    assert code == 0, f'A restart with edited marker times exited with {code}'

    # A frame whose id was removed.
    pair('noid', 1, 'split.marker.000001.vtkhdf')
    with h5py.File(output / 'noid.save.000001.vtkhdf', 'r+') as stream:
        del stream['frame id'], stream['VTKHDF/grid/FieldData/frame id']
    code = run(executable, cfg, output, 'noid1', timeout, is_restarting='yes',
               restarting_from_modelname=str(output / 'noid'), restarting_from_frame='1')
    assert code == 22, f'A restart from a frame with no frame id exited with {code}'
    assert 'has no frame id' in (output / 'noid1.log').read_text()
    converted = convert(output, 'noid', 1, 'noid-converted')
    assert converted.returncode != 0 and 'holds no frame id' in converted.stderr, converted

    # The converter: split's frame 1 is in converted/ with its marker file; a frame 1 under
    # the same name with the markers inside replaces it there, and the earlier pair is kept.
    (output / 'joined-as-split').mkdir()
    shutil.copyfile(output / 'fresh.save.000001.vtkhdf',
                    output / 'joined-as-split' / 'split.save.000001.vtkhdf')
    names = ('split.save.000001.vtkhdf', 'split.marker.000001.vtkhdf')
    check_failed_replace_restores(output, names)
    earlier = [(output / 'converted' / name).read_bytes() for name in names]
    assert convert(output, 'joined-as-split/split', 1, 'converted').returncode == 0
    assert not (output / 'converted' / names[1]).exists(), \
        'The converter left the marker file of an earlier conversion beside the new frame'
    for name, data in zip(names, earlier):
        assert (output / 'converted' / (name + '.old')).read_bytes() == data, \
            f'The converter did not keep the earlier {name} as {name}.old'


def check_failed_replace_restores(output, names):
    '''Convert joined-as-split's frame 1 into converted/ with the replace of the frame made to
    fail, as on a locked destination: the earlier pair NAMES must stay byte for byte, with no
    file of the failed conversion left.'''
    before = {p.name: p.read_bytes() for p in (output / 'converted').iterdir()}
    assert all(name in before for name in names), sorted(before)
    # The converter runs in its own process, with os.replace made to fail for the frame only.
    failing = (
        'import os, runpy, sys\n'
        'replace = os.replace\n'
        'def fail(a, b):\n'
        '    if str(b).endswith(".save.000001.vtkhdf"):\n'
        '        raise PermissionError(1, "Operation not permitted", str(b))\n'
        '    replace(a, b)\n'
        'os.replace = fail\n'
        'sys.argv = sys.argv[1:]\n'
        'runpy.run_path(sys.argv[0], run_name="__main__")\n')
    converted = subprocess.run([sys.executable, '-c', failing, str(CONVERTER),
                                str(output / 'joined-as-split' / 'split'), '1',
                                '-o', str(output / 'converted')], capture_output=True, text=True)
    assert converted.returncode != 0 and 'Operation not permitted' in converted.stderr, converted
    after = {p.name: p.read_bytes() for p in (output / 'converted').iterdir()}
    assert after == before, ('A failed replace changed the earlier conversion',
                             sorted(set(after) ^ set(before)))


def check_info_keeps_destination(output):
    '''A .vtkhdf pair (PAIR_REVISION) made from fresh's frame 1, without its step and mesh sizes,
    which the converter takes from .info: converted once, then again with a .info of another
    time, which must stop and leave the first conversion.'''
    import h5py
    d = output / 'pair'
    d.mkdir()
    save = d / 'pair.save.000001.vtkhdf'
    shutil.copyfile(output / 'fresh.save.000001.vtkhdf', save)
    with h5py.File(save, 'r+') as stream:
        stream.attrs['revision'] = PAIR_REVISION
        for name in ('steps', 'nnode', 'nelem', 'nseg'):
            del stream[name]
    with h5py.File(save, 'r') as stream:
        ndims = stream.attrs['ndims']
    with h5py.File(d / 'pair.chkpt.000001.vtkhdf', 'w') as stream:
        stream.attrs['revision'] = PAIR_REVISION
        stream.attrs['ndims'] = ndims
    shutil.copyfile(output / 'fresh.info', d / 'pair.info')
    assert convert(output, 'pair/pair', 1, 'pair-converted').returncode == 0
    first = (output / 'pair-converted' / 'pair.save.000001.vtkhdf').read_bytes()
    rows = (d / 'pair.info').read_text().splitlines(keepends=True)
    for i, row in enumerate(rows):
        cols = row.split()
        if cols and int(cols[0]) == 1:
            rows[i] = row.replace(cols[2], ('%12.6e' % (2 * float(cols[2]) + 1)).strip(), 1)
    (d / 'pair.info').write_text(''.join(rows))
    converted = convert(output, 'pair/pair', 1, 'pair-converted')
    assert converted.returncode != 0 and 'the .info is of another run' in converted.stderr, converted
    assert (output / 'pair-converted' / 'pair.save.000001.vtkhdf').read_bytes() == first, \
        'A conversion that stopped on .info changed the frame of an earlier conversion'
    assert not list((output / 'pair-converted').glob('*.tmp')), 'The converter left its .tmp file'


def check_mixed_pair_refused(output):
    '''The pair of check_info_keeps_destination with a checkpoint file of another revision,
    ndims or time, as an earlier run under the same name leaves: the converter stops on each.'''
    import h5py
    chkpt = output / 'pair' / 'pair.chkpt.000001.vtkhdf'
    with h5py.File(output / 'pair' / 'pair.save.000001.vtkhdf', 'r') as stream:
        ndims, time = int(stream.attrs['ndims']), float(stream['time_sec'][0])
    edits = {'revision': lambda stream: stream.attrs.__setitem__('revision', PAIR_REVISION - 1),
             'ndims': lambda stream: stream.attrs.__setitem__('ndims', 5 - ndims),
             'time': lambda stream: stream.create_dataset('time', data=[2 * time + 1])}
    messages = {'revision': 'this tool reads a pair of revision', 'ndims': 'they are not one pair',
                'time': 'they are not one pair'}
    for name, edit in edits.items():
        with h5py.File(chkpt, 'w') as stream:
            stream.attrs['revision'] = PAIR_REVISION
            stream.attrs['ndims'] = ndims
            edit(stream)
        converted = convert(output, 'pair/pair', 1, 'pair-mixed')
        assert converted.returncode != 0 and messages[name] in converted.stderr, (name, converted)


def check_converter_revisions(output):
    '''The converter stamps the revisions of the frames this DES writes, so that a converted
    frame restarts: a bump in binaryio.hpp needs one in utils/convert_checkpoint.py.'''
    import h5py
    with h5py.File(output / 'fresh.save.000001.vtkhdf', 'r') as stream:
        written = int(stream.attrs['revision']), int(stream.attrs['restart_revision'])
    assert written == (FILE_REVISION, RESTART_REVISION), (
        f'DES writes frames of revision {written[0]}.{written[1]}, utils/convert_checkpoint.py '
        f'those of {FILE_REVISION}.{RESTART_REVISION}: set its revisions and give it the new records')


def check_later_revision_refused(executable, cfg, output, timeout):
    '''Split frame 1 with a restart revision one above this build's, in both files and in the
    marker file alone.'''
    import h5py
    later = RESTART_REVISION + 1
    for name, edited in (('laterboth', ('save', 'marker')), ('latermarker', ('marker',))):
        for kind in ('save', 'marker'):
            shutil.copyfile(output / f'split.{kind}.000001.vtkhdf',
                            output / f'{name}.{kind}.000001.vtkhdf')
        for kind in edited:
            with h5py.File(output / f'{name}.{kind}.000001.vtkhdf', 'r+') as stream:
                stream.attrs.create('restart_revision', later, dtype='int32')   # as DES writes it
        code = run(executable, cfg, output, name + '1', timeout, is_restarting='yes',
                   restarting_from_modelname=str(output / name), restarting_from_frame='1',
                   has_separate_marker_file='yes')
        assert code == 22, f'A restart from {name} exited with {code}'
        log = (output / (name + '1.log')).read_text()
        assert 'mismatching revision' in log and 'A later build wrote it' in log, log
        converted = convert(output, name, 1, name + '-converted')
        assert converted.returncode != 0 and f'restart revision {later}' in converted.stderr, converted
        assert not (output / (name + '-converted')).exists(), f'The converter wrote {name}'


def check_compaction_names(executable, cfg, output, timeout, later):
    '''A compaction-flow frame 1 written back as one of restart revision 2, with the records
    under their earlier names and phi in "melt fraction": a restart refuses it and names the
    converter, and converted it restarts to the bits of the run.'''
    import h5py
    for kind in ('save', 'marker'):
        path = output / f'cfold.{kind}.000001.vtkhdf'
        shutil.copyfile(output / f'split.{kind}.000001.vtkhdf', path)
        with h5py.File(path, 'r+') as stream:
            stream.attrs.create('restart_revision', 2, dtype='int32')   # as DES writes it
    def virtual_root(stream, name, path):
        # as DES writes a root name: a virtual dataset that maps to the group's dataset by path
        if name in stream:
            del stream[name]
        layout = h5py.VirtualLayout(shape=stream[path].shape, dtype=stream[path].dtype)
        layout[...] = h5py.VirtualSource('.', path, shape=stream[path].shape)
        stream.create_virtual_dataset(name, layout)
    with h5py.File(output / 'cfold.save.000001.vtkhdf', 'r+') as stream:
        for old, new in COMPACTION_RECORDS.items():
            for group in RECORD_GROUPS:
                if group + new in stream:
                    stream.move(group + new, group + old)
                    if new in stream:
                        del stream[new]
                    virtual_root(stream, old, group + old)
        phi = stream['liquid porosity'][()]
        for name in ('liquid porosity', 'porosity'):
            for group in ('',) + RECORD_GROUPS:
                if group + name in stream:
                    del stream[group + name]
        stream['VTKHDF/grid/CellData/melt fraction'] = phi
        virtual_root(stream, 'melt fraction', 'VTKHDF/grid/CellData/melt fraction')
    restart = dict(is_restarting='yes', restarting_from_frame='1', has_separate_marker_file='yes')
    code = run(executable, cfg, output, 'cfold1', timeout,
               restarting_from_modelname=str(output / 'cfold'), **restart)
    assert code == 22, f'A compaction-flow restart of revision 2 exited with {code}'
    log = (output / 'cfold1.log').read_text()
    assert 'convert_checkpoint.py' in log and 'compaction-flow records' in log, log
    converted = convert(output, 'cfold', 1, 'cfold-converted')
    assert converted.returncode == 0, converted
    assert run(executable, cfg, output, 'cfold2', timeout,
               restarting_from_modelname=str(output / 'cfold-converted' / 'cfold'), **restart) == 0
    return {key + '-cfnames': diff for key, diff in differences(output, 'split', 'cfold2', later).items()
            if diff}


def check_direct_revision(executable, cfg, output, timeout, later):
    '''Split frame 1 as a frame of SIDE_SUPPORT_DIRECT, which lacks the side wall support
    reference: it restarts without the converter, to the bits of its converted copy and, but for
    that record, which it builds below frame 1's surface, of the run; with a side wall of a free
    normal it exits 22 and names the converter, and converted it restarts.'''
    import h5py
    with h5py.File(output / 'split.save.000001.vtkhdf', 'r') as stream:
        if 'liquid porosity' in stream:
            # A compaction-flow frame of revision 1 or 2 holds the records under their earlier
            # names: it never restarts directly (2d-ep-irregular in CI checks the direct path).
            return check_compaction_names(executable, cfg, output, timeout, later)
    record = 'side wall support reference'
    for kind in ('save', 'marker'):
        path = output / f'direct.{kind}.000001.vtkhdf'
        shutil.copyfile(output / f'split.{kind}.000001.vtkhdf', path)
        with h5py.File(path, 'r+') as stream:
            stream.attrs.create('restart_revision', SIDE_SUPPORT_DIRECT, dtype='int32')
            for name in (record, 'Checkpoint/' + record):
                if name in stream:
                    del stream[name]
    with h5py.File(output / 'split.save.000001.vtkhdf', 'r') as stream:
        assert record in stream, f'split.save.000001 holds no {record}: the run had no gravity'
    converted = convert(output, 'direct', 1, 'direct-converted')
    assert converted.returncode == 0, converted
    restart = dict(is_restarting='yes', restarting_from_frame='1', has_separate_marker_file='yes')
    assert run(executable, cfg, output, 'direct1', timeout,
               restarting_from_modelname=str(output / 'direct'), **restart) == 0
    assert run(executable, cfg, output, 'direct2', timeout,
               restarting_from_modelname=str(output / 'direct-converted' / 'direct'), **restart) == 0
    for name in ('direct1', 'direct2'):   # direct and converted: both say where the support comes from
        assert "takes the support below this frame's surface" in (output / (name + '.log')).read_text(), name
    assert "takes the support below" not in (output / 'tosplit.log').read_text()   # a 5.2 frame with its record
    # A frame with a marker file of restart revision 0, which no build after it restarts directly.
    shutil.copyfile(output / 'split.save.000001.vtkhdf', output / 'oldmarker.save.000001.vtkhdf')
    shutil.copyfile(output / 'split.marker.000001.vtkhdf', output / 'oldmarker.marker.000001.vtkhdf')
    with h5py.File(output / 'oldmarker.marker.000001.vtkhdf', 'r+') as stream:
        del stream.attrs['restart_revision']
    code = run(executable, cfg, output, 'oldmarker1', timeout,
               restarting_from_modelname=str(output / 'oldmarker'), **restart)
    assert code == 22, f'A restart with a marker file of revision 0 exited with {code}'
    log = (output / 'oldmarker1.log').read_text()
    assert 'mismatching revision' in log and 'oldmarker.marker' in log, log
    result = differences(output, 'direct2', 'direct1', later)
    for key, diff in differences(output, 'split', 'direct1', later).items():
        diff = [d for d in diff if d.split('/')[-1] != record]
        if diff:
            result[key + '-run'] = diff
    # x1 with a free normal: a side wall that reads the support.
    held = cfg['bc'].get('vbc_x1')
    cfg['bc']['vbc_x1'] = '0'
    try:
        code = run(executable, cfg, output, 'direct3', timeout,
                   restarting_from_modelname=str(output / 'direct'), **restart)
        assert code == 22, f'A restart of revision {SIDE_SUPPORT_DIRECT} on a free wall exited with {code}'
        log = (output / 'direct3.log').read_text()
        assert 'convert_checkpoint.py' in log and 'free normal' in log, log
        assert run(executable, cfg, output, 'direct4', timeout,
                   restarting_from_modelname=str(output / 'direct-converted' / 'direct'), **restart) == 0
        # Without gravity nothing reads the support: the free wall restarts directly.
        gravity = cfg['control'].get('gravity')
        cfg['control']['gravity'] = '0'
        try:
            code = run(executable, cfg, output, 'direct5', timeout,
                       restarting_from_modelname=str(output / 'direct'), **restart)
            assert code == 0, f'A restart of revision {SIDE_SUPPORT_DIRECT} without gravity exited with {code}'
        finally:
            if gravity is None:
                del cfg['control']['gravity']
            else:
                cfg['control']['gravity'] = gravity
    finally:
        if held is None:
            del cfg['bc']['vbc_x1']
        else:
            cfg['bc']['vbc_x1'] = held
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
    parser.add_argument('--jobs', type=int, default=min(6, os.cpu_count() or 1),
                        help='Restarts of part 1 that run at a time (default: the cores, at most 6)')
    parser.add_argument('--restarts-only', action='store_true',
                        help='Run part 1 only: parts 2-6 check files and Python code that do not '
                             'depend on the dimension, so one run of them is enough')
    args = parser.parse_args()
    if args.jobs < 1:
        parser.error('--jobs must be at least 1')
    executable, output = args.executable.resolve(), args.output.resolve()
    if not executable.is_file() or not args.source.is_file():
        raise FileNotFoundError('Executable and source config must exist')
    output.mkdir(parents=True, exist_ok=False)

    cfg = read_config(args.source, strict=False)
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
    check_same_fields(output, 'fresh')
    monitored = cfg.getboolean('monitor', 'enabled', fallback=False)
    if monitored:
        assert monitor_files(output, 'fresh'), 'The fresh run wrote no monitor CSV file'
    # A run restarted from its last frame runs no step: it has no later frame to compare.
    last_step = step_of(output, 'fresh', frames[-1])
    starts = [f for f in frames if step_of(output, 'fresh', f) < last_step]

    def restart(frame):
        name = f'from{frame}'
        if monitored:
            for path in monitor_files(output, 'fresh'):
                shutil.copyfile(path, output / path.name.replace('fresh_', name + '_', 1))
        own = read_config(strict=False)   # run() updates its config: one for each restart
        own.read_dict(cfg)
        return name, run(executable, own, output, name, args.timeout, is_restarting='yes',
                         restarting_from_modelname=str(output / 'fresh'),
                         restarting_from_frame=str(frame))
    with ThreadPoolExecutor(args.jobs) as pool:
        restarts = list(pool.map(restart, starts))
    for frame, (name, code) in zip(starts, restarts):
        assert code == 0, f'Restart from frame {frame} exited with {code}'
        assert frames_of(output, name) == [f for f in frames if f >= frame], name
        check_same_fields(output, name)
        result.update(differences(output, 'fresh', name, [f for f in frames if f > frame]))
        # The restarted frame holds the averaged fields of the frame it repeats.
        if averaged_values(output, 'fresh', frame) != averaged_values(output, name, frame):
            result[f'{name}.{frame}'] = ['averaged fields']
        if monitored:
            for path in monitor_files(output, 'fresh'):
                if path.read_bytes() != (output / path.name.replace('fresh_', name + '_', 1)).read_bytes():
                    result[f'{name}.{path.name}'] = ['monitor CSV']
    if args.restarts_only:
        (output / 'comparison.json').write_text(json.dumps(result, indent=2) + '\n')
        assert not result, result
        print(f'PASS: restart from each of frames {starts[0]}-{starts[-1]} reproduces the run')
        return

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
    check_converter_revisions(output)
    converted = convert(output, 'split', 1, 'converted')
    assert converted.returncode == 0, converted
    assert (output / 'converted' / 'split.marker.000001.vtkhdf').exists()
    assert run(executable, cfg, output, 'fromconverted', args.timeout, is_restarting='yes',
               restarting_from_modelname=str(output / 'converted' / 'split'),
               restarting_from_frame='1', has_separate_marker_file='yes') == 0
    result.update(differences(output, 'split', 'fromconverted', later))
    check_frame_id(executable, cfg, output, args.timeout)
    check_info_keeps_destination(output)
    check_mixed_pair_refused(output)
    check_later_revision_refused(executable, cfg, output, args.timeout)
    result.update(check_direct_revision(executable, cfg, output, args.timeout, later))

    # 3. No marker output: no frame holds the markers.
    assert run(executable, cfg, output, 'nomarkers', args.timeout, is_restarting='no',
               has_marker_output='no') == 0
    code = run(executable, cfg, output, 'nomarkers1', args.timeout, is_restarting='yes',
               restarting_from_modelname=str(output / 'nomarkers'), restarting_from_frame='1')
    assert code != 0, 'A restart from a frame without markers must fail'
    assert 'holds no markers' in (output / 'nomarkers1.log').read_text()
    converted = convert(output, 'nomarkers', 1, 'nomarkers-converted')
    assert converted.returncode != 0 and 'holds no markers' in converted.stderr, converted

    # 4. A frame without checkpoint data: a copy of frame 1 without the segments.
    shutil.copyfile(output / 'fresh.save.000001.vtkhdf', output / 'nockpt.save.000001.vtkhdf')
    with h5py.File(output / 'nockpt.save.000001.vtkhdf', 'r+') as stream:
        for name in ('segment', 'Checkpoint/segment'):
            if name in stream:
                del stream[name]
    code = run(executable, cfg, output, 'nockpt1', args.timeout, is_restarting='yes',
               restarting_from_modelname=str(output / 'nockpt'), restarting_from_frame='1')
    assert code == 22, f'A restart from a frame without checkpoint data exited with {code}'
    assert 'holds no checkpoint data' in (output / 'nockpt1.log').read_text()
    # A copy of frame 1 without the restart revision.
    shutil.copyfile(output / 'fresh.save.000001.vtkhdf', output / 'norev.save.000001.vtkhdf')
    with h5py.File(output / 'norev.save.000001.vtkhdf', 'r+') as stream:
        del stream.attrs['restart_revision']
    code = run(executable, cfg, output, 'norev1', args.timeout, is_restarting='yes',
               restarting_from_modelname=str(output / 'norev'), restarting_from_frame='1')
    assert code == 22, f'A restart from a frame without the restart revision exited with {code}'
    log = (output / 'norev1.log').read_text()
    assert 'mismatching revision' in log and 'convert_checkpoint.py' in log, log
    converted = convert(output, 'norev', 1, 'norev-converted')
    assert converted.returncode == 0, converted
    assert run(executable, cfg, output, 'norev2', args.timeout, is_restarting='yes',
               restarting_from_modelname=str(output / 'norev-converted' / 'norev'),
               restarting_from_frame='1', has_marker_output='yes',
               has_separate_marker_file='no') == 0
    result.update(differences(output, 'fresh', 'norev2', [f for f in frames if f > 1]))

    # 5. A copy of frame 1 without .info. run() keeps the options of the parts before.
    shutil.copyfile(output / 'fresh.save.000001.vtkhdf', output / 'noinfo.save.000001.vtkhdf')
    assert run(executable, cfg, output, 'noinfo1', args.timeout, is_restarting='yes',
               restarting_from_modelname=str(output / 'noinfo'), restarting_from_frame='1',
               has_marker_output='yes', has_separate_marker_file='no') == 0
    assert '.info' not in (output / 'noinfo1.log').read_text()
    result.update(differences(output, 'fresh', 'noinfo1', [f for f in frames if f > 1]))

    # 6. The Python reader.
    check_readers(output, frames)

    (output / 'comparison.json').write_text(json.dumps(result, indent=2) + '\n')
    assert not result, result
    print(f'PASS: restart from each of frames {starts[0]}-{starts[-1]} reproduces the run; '
          'frames without markers or checkpoint data, with the marker file of another write, '
          'or of a later restart revision are refused; a frame from before the side-wall record restarts '
          'directly, but not on a free-normal side wall; a failed conversion keeps the earlier one; '
          'a frame without .info restarts; '
          'Dynearthsol.py lists the frames of .info with the frames\' values')


if __name__ == '__main__':
    main()
