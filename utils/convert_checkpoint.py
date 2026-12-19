#!/usr/bin/env python
'''Convert a checkpoint into a .vtkhdf checkpoint frame that DES restarts from.

usage: python utils/convert_checkpoint.py MODEL FRAME -o DIR

MODEL is the run's output path prefix, without an extension; FRAME is the frame of
the checkpoint. The input is a des-binary pair (MODEL.save.NNNNNN and
MODEL.chkpt.NNNNNN, without an extension), a .vtkhdf pair, or a checkpoint frame
(MODEL.save.NNNNNN.vtkhdf, with its MODEL.marker.NNNNNN.vtkhdf if the run wrote the
markers apart). A pair becomes one frame that holds both files' records. A checkpoint
without init_elem_size_n, written by a build without MMG, also gets the records that
the MMG remesher reads:
  init_elem_size_n     the volume-weighted mean size of the elements around each
                       node, as initialize_elem_size_n() in remeshing.cxx computes
                       it at step 0, here on the checkpoint's mesh: the sizes that
                       the last remesh made, or the first mesh's, as deformed since.
                       A size target that an MMG build sets at step 0 (as for a
                       weak zone, in adopt_initial_mmg_output() in mesh.cxx) is not
                       in such a checkpoint;
  refined_elem_size_n  equal to init_elem_size_n, as init() sets it;
  surface dh           zero.
A checkpoint without max_surf_vel gets it as zero.
A checkpoint of a compaction-flow run before restart revision 3 gets the names of that
revision (COMPACTION_RECORDS); its phi goes from "melt fraction" to "liquid porosity", and
"porosity" becomes phi plus the cavitation void.
A checkpoint without side wall support reference gets it empty: a restart with gravity then
builds the support of the free-normal side walls below the checkpoint's surface, as the
initial surface that a later build keeps is not in such a checkpoint.
The frame, and a marker file copied with it, get the restart revision that DES checks
(the restart_revision attribute). A checkpoint frame or marker file of a restart revision
above RESTART_REVISION, as a later build writes, is refused.
The frame keeps its volume_old: where that is of a build before restart revision 1, the
first step after the restart gives the elements at the top no volume change, as that
build gave them in every step.
A pair whose frame does not hold its step and mesh sizes (steps, nnode, nelem,
nseg), as from a build that did not write them into the frames, gets them from
the frame's row in MODEL.info: DES takes them from the frame.
The frame and MODEL.info go to DIR, and DES restarts from them with
  restarting_from_modelname = DIR/<the last part of MODEL>
  restarting_from_frame = FRAME
An earlier conversion of the frame in DIR is kept as <file>.old (.old2, ...), as DES
keeps a frame that a restart writes over.
A des-binary save frame becomes a file of named arrays that only the restart reads;
2vtk-legacy.py converts the frame itself.
'''
import argparse
import os
import shutil
import sys

import h5py
import numpy as np

HEADERLEN = 4096    # the ASCII header of a des-binary file
# The frame revisions, for the Python tools and tests, which take them from here. FILE_REVISION
# and RESTART_REVISION are those of binaryio.hpp: DES restarts only from a frame of its own two
# (tests/functional/restart_every_frame.py checks this tool against a frame DES wrote).
# A frame's revision is FILE_REVISION.RESTART_REVISION, 5.0 for one without restart_revision; a
# pair has PAIR_REVISION. A "Serves:" line above a helper for some revisions only names them.
PAIR_REVISION = 4       # the layout of a .save/.chkpt pair, in both formats
FILE_REVISION = 5       # one frame holds the checkpoint
RESTART_REVISION = 3    # the data that a restart reads

# Restart revision 3 names the records of a compaction-flow run (control.porosity_evolution_option
# = 3) for it; the frame's "porosity" became phi plus the void, and phi went to "liquid porosity".
COMPACTION_RECORDS = {}
# The compaction-flow records that restart() reads at revision 3 without a fallback; a frame of an
# earlier build that lacks one cannot be converted (the reader does not guess them).
REQUIRED_COMPACTION_RECORDS = (
    'dt_compaction', 'compaction_cfl_eff', 'compaction_pt_resid_win', 'dt_compaction_diff',
    'dt_compaction_rate', 'phi_n', 'compaction_fluid_clamped', 'compaction_fluid_pinned',
    'compaction_fluid_outflux', 'compaction_fluid_voladv', 'compaction_fluid_source',
    'compaction_fluid_clip', 'compaction_fluid_outflux_raw', 'compaction_fluid_pinned_top',
    'compaction_fluid_rock', 'compaction_heat_adv', 'compaction_heat_rock',
    'compaction_nsolid_markers')

# The groups that hold a record of a frame. DES gives each also a root name: a virtual dataset that
# maps to the group's dataset by its path, so a rename must build the root anew.
RECORD_GROUPS = ('Checkpoint/', 'VTKHDF/grid/CellData/', 'VTKHDF/grid/PointData/', 'VTKHDF/grid/')


def set_root(f, name):
    '''Give the record NAME of the open frame F its root name again: a link to the one group
    dataset of that name (a root virtual dataset would map to the path before a rename).'''
    held = [group + name for group in RECORD_GROUPS if group + name in f]
    assert len(held) == 1, (name, held)
    if name in f:
        del f[name]
    f[name] = f[held[0]]

I4, U4, F8 = np.int32, np.uint32, np.float64


def die(msg):
    sys.exit('Error: ' + msg)


# Serves: a des-binary pair (revision 4).
def layout(ndims):
    '''Each des-binary record: its C++ type and its column count (0: one value per row),
    as the .vtkhdf writers of revision 4 gave the record of the same name: the frame and
    checkpoint writers in output.cxx and the marker writers in markerset.cxx. Only
    '<set> size' is des-binary's own (read_binary splits it). A key that starts with '.' is
    a field of a marker set, '<set>.<field>'.'''
    npe, nstr = ndims + 1, ndims * (ndims + 1) // 2
    rec = {'connectivity': (I4, npe), 'segment': (I4, ndims), 'segflag': (I4, 1),
           'bcflag': (U4, 0), '.coord': (F8, ndims), '.eta': (F8, npe)}
    for name in ('coordinate', 'coord0', 'velocity', 'velocity averaged', 'force',
                 'PT residual force', 'displacement'):
        rec[name] = (F8, ndims)
    for name in ('strain', 'strain-rate', 'stress', 'stress averaged'):
        rec[name] = (F8, nstr)
    for name in ('steps', 'nnode', 'nelem', 'nseg', 'info_display_next_step',
                 'dt controls version', 'monitor point count', 'monitor point elements',
                 'PT skip scale update', 'initial equilibrium done', 'output start step',
                 'next regular frame', 'output step interval', 'nremesh',
                 'dv surface acc facets', 'vtopo_len', 'vtopo_int', 'vtopo_dbl_len',
                 '.elem', '.mattype', '.id', '.genesis'):
        rec[name] = (I4, 0)
    for name in ('walltime_sec', 'time_sec', 'dt_sec', 'temperature', 'pore pressure',
                 'radiogenic source', 'plastic strain', 'plastic strain-rate', 'viscosity',
                 'density', 'mesh quality', 'material', 'dynamic friction coefficient',
                 'friction state variable', 'time', 'compensation_pressure',
                 'bottom_temperature', 'dt', 'max_global_vel_mag', 'reference_frame_time',
                 'last_remesh_time', 'dt controls', 'monitor point positions',
                 'monitor point weights', 'pending pore pressure increment',
                 'PT initial residual maximum', 'output start time', 'output time interval',
                 'dv surface acc', 'dhacc', 'volume_old', 'plstrain_remesh',
                 'init_elem_size_n', 'refined_elem_size_n', 'surface dh', 'stressyy',
                 'vtopo_dbl', '.time', '.z', '.distance', '.slope'):
        rec[name] = (F8, 0)
    return rec


# Serves: a des-binary pair (revision 4).
def read_binary(path):
    '''The ndims and the named arrays of a des-binary file. Its header lists each record's
    name and byte offset in write order; a record ends where the next one starts.'''
    with open(path, 'rb') as f:
        data = f.read()
    lines = data[:HEADERLEN].split(b'\0')[0].decode().splitlines()
    words = dict(w.split('=') for w in lines[0].split()[2:])
    if int(words['revision']) != PAIR_REVISION:
        die('%s has layout revision %s; this tool reads revision %d'
            % (path, words['revision'], PAIR_REVISION))
    ndims = int(words['ndims'])
    entries = [(int(line.rsplit('\t', 1)[1]), line.rsplit('\t', 1)[0]) for line in lines[1:]]
    offsets = [off for off, _ in entries]
    assert offsets == sorted(offsets), path     # an empty record shares the next one's offset
    ends = offsets[1:] + [len(data)]
    table = layout(ndims)
    arrays = {}
    for (off, name), end in zip(entries, ends):
        buf = data[off:end]
        if name == 'provenance':        # build and host text; the restart does not read it
            continue
        if name == 'side_prof_sizes':
            die('%s holds side-wall profiles (remeshing_option = 13), which this tool '
                'does not convert' % path)
        if name.endswith(' size'):      # a marker set: nmarkers, or nmarkers, last_id, reserved_space
            counts = np.frombuffer(buf, I4)
            keys = ('.nmarkers',) if counts.size == 1 else ('.nmarkers', '.last_id', '.reserved_space')
            for key, value in zip(keys, counts):
                arrays[name[:-len(' size')] + key] = np.array([value], I4)
            continue
        key = name[name.index('.'):] if '.' in name else name
        if key not in table:
            die('%s has the record "%s", whose layout this tool does not know' % (path, name))
        dtype, cols = table[key]
        a = np.frombuffer(buf, dtype)
        arrays[name] = a.reshape(-1, cols) if cols else a
    return ndims, arrays


# Serves: a pair (revision 4), des-binary or .vtkhdf.
def check_pair(save, chkpt, ndims, times):
    '''Stop unless the two files of a pair have one ndims and, where both hold it, one time:
    a stale checkpoint of an earlier run under the same name would else join the frame.'''
    if ndims[0] != ndims[1]:
        die('%s has ndims %d and %s has ndims %d: they are not one pair'
            % (save, ndims[0], chkpt, ndims[1]))
    if None not in times and times[0] != times[1]:
        die('%s has time %r s and %s has time %r s: they are not one pair'
            % (save, times[0], chkpt, times[1]))


# Serves: a des-binary pair (revision 4), which becomes one frame.
def write_hdf5(path, ndims, arrays):
    '''Write each array under its name at the file root, as HDF5Input in binaryio.cxx
    reads it, and assert that every array reads back unchanged.'''
    with h5py.File(path, 'w') as f:
        f.attrs['ndims'] = np.int32(ndims)
        f.attrs['revision'] = np.int32(FILE_REVISION)
        for name, a in arrays.items():
            f.create_dataset(name, data=a)
    with h5py.File(path, 'r') as f:
        for name, a in arrays.items():
            assert np.array_equal(f[name][()], a), name


# Serves: add_element_sizes().
def element_size_records(coord, conn):
    '''The MMG element-size records of a mesh, by initialize_elem_size_n() in
    remeshing.cxx. 0.433 and 0.118 are its sizefactor (remeshing.cxx), rounded as
    there: the match with DES needs the same values.'''
    nnode, ndims = coord.shape
    edges = coord[conn[:, 1:]] - coord[conn[:, :1]]
    if ndims == 2:
        e0, e1 = edges[:, 0], edges[:, 1]
        vol = 0.5 * np.abs(e0[:, 0] * e1[:, 1] - e0[:, 1] * e1[:, 0])
        size = np.sqrt(vol / 0.433)
    else:
        vol = np.abs(np.linalg.det(edges)) / 6
        size = np.cbrt(vol / 0.118)
    num = np.zeros(nnode)
    den = np.zeros(nnode)
    for k in range(conn.shape[1]):
        np.add.at(num, conn[:, k], size * vol)
        np.add.at(den, conn[:, k], vol)
    init = num / den
    return {'init_elem_size_n': init, 'refined_elem_size_n': init.copy(),
            'surface dh': np.zeros(nnode)}


# Serves: a pair (revision 4) of a build without MMG. A frame of revision 5 holds the records, as
# every build that writes one has MMG.
def add_element_sizes(path):
    """Add the MMG element-size records to the frame at PATH if it has none; say which."""
    with h5py.File(path, 'r+') as f:
        if 'init_elem_size_n' in f:
            return 'with MMG'
        for name, a in element_size_records(f['coordinate'][()], f['connectivity'][()]).items():
            f.create_dataset(name, data=a)
    return 'without MMG, element-size records added'


# Serves: a pair (revision 4); a frame of revision 5 holds both records.
def add_plastic_strain_increment(path):
    '''Add the step's plastic-strain increment and the dt of its step, which DES reads from the
    checkpoint data, to a converted pair that lacks them. A pair held the increment as
    'plastic strain-rate', and its 'dt' is the next step's. A pair with averaged output (it holds
    'stress averaged') held the window's rate there instead: its increment is that rate times
    'dt', so that the restarted run's first frame, which writes the increment over its dt, shows
    the pair's rate. Returns a note.'''
    added = []
    with h5py.File(path, 'r+') as f:
        if 'plastic strain increment' not in f:
            increment = f['plastic strain-rate'][()]
            if 'stress averaged' in f:
                increment = increment * f['dt'][0]
            f.create_dataset('plastic strain increment', data=increment)
            added.append('plastic strain increment')
        if 'last step dt' not in f:
            f.create_dataset('last step dt', data=f['dt'][()])
            added.append('last step dt')
    return ', added %s' % ' and '.join(added) if added else ''


# Serves: a pair and a frame of 5.0; a frame holds max_surf_vel from restart revision 1 on.
def add_surface_speed(path):
    '''Add the top's largest surface-process speed, which compute_dt reads, to a frame that
    lacks it, as zero: the value with which the build that wrote the frame restarted. Returns
    a note.'''
    with h5py.File(path, 'r+') as f:
        if 'max_surf_vel' in f:
            return ''
        f.create_dataset('max_surf_vel', data=np.zeros_like(f['dt'][()]))
    return ', added max_surf_vel'


# Serves: a pair, a frame of 5.0 or 5.1, and a frame of a run without gravity; a frame of a run
# with gravity holds the record from restart revision 2 on.
def add_side_support(path):
    '''Add the side-wall support, which a restart with gravity reads, to a frame that lacks it,
    empty: DES then builds it below the frame's surface. Returns a note.'''
    with h5py.File(path, 'r+') as f:
        if 'side wall support reference' in f:
            return ''
        f.create_dataset('side wall support reference', data=np.zeros(0, F8))
    return ', added an empty side wall support reference'


# Serves: a frame of a compaction-flow run before restart revision 3; it alone holds 'pf elem'.
def rename_compaction_records(path):
    '''Give the records of a compaction-flow frame the names of restart revision 3: phi, which the
    frame held as "melt fraction", goes to "liquid porosity", and "porosity" becomes phi plus the
    cavitation void. The hydraulic "porosity" and "permeability" that such a frame held are not
    those of the run and go. Returns a note.'''
    with h5py.File(path, 'r+') as f:
        if 'melt fraction' not in f:
            return ''
        for old, new in COMPACTION_RECORDS.items():
            moved = False
            for group in RECORD_GROUPS:
                if group + old in f:
                    f.move(group + old, group + new)
                    moved = True
            if moved:
                if old in f:
                    del f[old]
                set_root(f, new)
        phi = f['melt fraction'][()]
        for name in ('porosity', 'permeability', 'melt fraction'):
            for group in ('',) + RECORD_GROUPS:
                if group + name in f:
                    del f[group + name]
        f['Checkpoint/liquid porosity'] = phi
        set_root(f, 'liquid porosity')
        pore = phi + f['vapour porosity'][()] if 'vapour porosity' in f else phi
        f['VTKHDF/grid/CellData/porosity'] = pore
        set_root(f, 'porosity')
        missing = [name for name in REQUIRED_COMPACTION_RECORDS if name not in f]
        if 'compaction_fluid_extruded' in f and 'compaction_heat_extruded' not in f:
            missing.append('compaction_heat_extruded')
    if missing:
        die('%s predates the compaction-flow records %s, which a restart of revision %d reads; '
            'restart from a frame of a later build' % (path, ', '.join(missing), RESTART_REVISION))
    return ', renamed the compaction-flow records'


# Serves: every converted frame and marker file; a pair and a frame of 5.0 lack restart_revision.
def set_restart_revision(path):
    '''Mark the file at PATH as one that a restart of RESTART_REVISION reads.'''
    with h5py.File(path, 'r+') as f:
        f.attrs['restart_revision'] = np.int32(RESTART_REVISION)     # int32, as DES writes it


# Serves: a frame of revision 5 and its marker file.
def check_restart_revision(path, stream):
    '''Stop unless the file at PATH, open as STREAM, is of a restart revision this tool
    converts: 0, of a build before the attribute, up to RESTART_REVISION.'''
    revision = int(stream.attrs.get('restart_revision', 0))
    if not 0 <= revision <= RESTART_REVISION:
        die('%s has restart revision %d; this tool converts a frame of restart revision 0 to %d'
            % (path, revision, RESTART_REVISION))


# Serves: a pair (revision 4); a frame of revision 5 holds steps, nnode, nelem and nseg.
def add_frame_sizes(path, source, model, frame):
    """Add steps, nnode, nelem and nseg from the frame's row in MODEL.info to the frame at
    PATH, converted from SOURCE, if it holds none of them; say which."""
    names = ('steps', 'nnode', 'nelem', 'nseg')
    with h5py.File(path, 'r+') as f:
        held = [name in f for name in names]
        if all(held):
            return ''
        assert not any(held), (path, held)
        row = None
        if os.path.isfile(model + '.info'):
            # columns as Output::write_info() in output.cxx: frame, steps, time, dt,
            # walltime, nnode, nelem, nseg
            with open(model + '.info') as stream:
                for line in stream:
                    cols = line.split()
                    if cols and int(cols[0]) == frame:
                        row = cols
        if row is None:
            die('%s holds no step and mesh sizes, and %s.info is missing or has no row of '
                'frame %d' % (source, model, frame))
        # A .info of another run under this name has a row of this frame too; its time has 7
        # digits (%12.6e in Output::write_info()). check_pair() also allows a pair without times.
        time = next((float(f[k][0]) for k in ('time_sec', 'time') if k in f), None)
        if time is not None and abs(float(row[2]) - time) > 1e-6 * abs(time):
            die('%s.info gives time %s s for frame %d, but %s is at %.6e s: the .info is of '
                'another run' % (model, row[2], frame, source, time))
        for name, col in zip(names, (1, 5, 6, 7)):
            f.create_dataset(name, data=np.array([int(row[col])], dtype=I4))
    return ', step and mesh sizes added from %s.info' % model


def main():
    p = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    p.add_argument('model', help='output path prefix of the run, without an extension')
    p.add_argument('frame', type=int, help='frame of the checkpoint')
    p.add_argument('-o', dest='outdir', required=True, help='directory for the converted frame')
    args = p.parse_args()

    if os.path.abspath(args.outdir) == os.path.abspath(os.path.dirname(args.model) or '.'):
        die('-o must name another directory than the run\'s: the tool never writes in place')
    base = os.path.basename(args.model)
    src = {k: '%s.%s.%06d' % (args.model, k, args.frame) for k in ('save', 'chkpt', 'marker')}
    dst = {k: os.path.join(args.outdir, '%s.%s.%06d.vtkhdf' % (base, k, args.frame))
           for k in ('save', 'marker')}
    save_revision = None
    if os.path.isfile(src['save'] + '.vtkhdf'):
        with h5py.File(src['save'] + '.vtkhdf', 'r') as save:
            save_revision = int(save.attrs['revision'])
    # A frame of this revision decides: a .chkpt file beside it is of an earlier run under the
    # same name, as a build of this revision writes none.
    if save_revision == FILE_REVISION:
        kind = 'checkpoint frame'
        with h5py.File(src['save'] + '.vtkhdf', 'r') as save:
            if 'segment' not in save:
                die('%s.vtkhdf is not a checkpoint frame' % src['save'])
            check_restart_revision(src['save'] + '.vtkhdf', save)
            has_markers = 'markerset.nmarkers' in save
            frame_id = save['frame id'][0] if 'frame id' in save else None
        # DES reads the frame's markers, else its marker file, so the marker file must be the
        # frame's: written with it, which the frame id of both tells.
        if not has_markers:
            if not os.path.isfile(src['marker'] + '.vtkhdf'):
                die('%s.vtkhdf holds no markers, and its marker file %s.vtkhdf is missing '
                    '(sim.has_marker_output = no): this checkpoint cannot restart'
                    % (src['save'], src['marker']))
            if frame_id is None:
                die('%s.vtkhdf holds no frame id, so nothing tells that %s.vtkhdf is its '
                    'marker file' % (src['save'], src['marker']))
            with h5py.File(src['marker'] + '.vtkhdf', 'r') as marker:
                if 'frame id' not in marker or marker['frame id'][0] != frame_id:
                    die('%s.vtkhdf is not the marker file of %s.vtkhdf: their frame ids '
                        'differ' % (src['marker'], src['save']))
                check_restart_revision(src['marker'] + '.vtkhdf', marker)
    elif os.path.isfile(src['chkpt'] + '.vtkhdf'):
        kind = '.vtkhdf pair'
        if save_revision != PAIR_REVISION:
            die('%s.vtkhdf beside %s.vtkhdf is missing or has layout revision %s; this tool reads '
                'a pair of revision %d' % (src['save'], src['chkpt'], save_revision, PAIR_REVISION))
        with h5py.File(src['save'] + '.vtkhdf', 'r') as save:
            if 'markerset.nmarkers' not in save:
                die('%s.vtkhdf holds no markers (sim.has_marker_output = no), and the checkpoint '
                    'of a pair holds only their ids: this checkpoint cannot restart' % src['save'])
        with h5py.File(src['save'] + '.vtkhdf', 'r') as save, \
                h5py.File(src['chkpt'] + '.vtkhdf', 'r') as chkpt:
            if int(chkpt.attrs['revision']) != PAIR_REVISION:
                die('%s.vtkhdf has layout revision %s; this tool reads a pair of revision %d'
                    % (src['chkpt'], chkpt.attrs['revision'], PAIR_REVISION))
            check_pair(src['save'] + '.vtkhdf', src['chkpt'] + '.vtkhdf',
                       (int(save.attrs['ndims']), int(chkpt.attrs['ndims'])),
                       tuple(float(f[k][0]) if k in f else None
                             for f, k in ((save, 'time_sec'), (chkpt, 'time'))))
            if 'init_elem_size_n' not in chkpt and 'side_prof_sizes' in chkpt:
                die('%s.vtkhdf holds side-wall profiles (remeshing_option = 13) without MMG, '
                    'which this tool does not convert' % src['chkpt'])
    elif os.path.isfile(src['chkpt']):
        kind = 'des-binary pair'
    elif save_revision is not None:
        die('%s.vtkhdf has layout revision %d and no checkpoint file beside it; this tool reads '
            'a pair or a frame of revision %d' % (src['save'], save_revision, FILE_REVISION))
    else:
        die('none of %s.vtkhdf, %s and %s.vtkhdf exists' % (src['chkpt'], src['chkpt'], src['save']))
    os.makedirs(args.outdir, exist_ok=True)
    # The frame is built in a temporary file. Only then does an earlier conversion of the frame
    # in DIR move aside, as DES keeps a frame that a restart writes over: to <file>.oldN, with
    # one N for the save and the marker file, so the two stay a pair. A failure removes what
    # this call wrote and puts the earlier pair back.
    tmp = dst['save'] + '.tmp'
    created, moved, n = [tmp], [], 1
    try:
        sizes = build_frame(kind, src, tmp, args.model, args.frame)
        while any(os.path.exists(backup(path, n)) for path in dst.values()):
            n += 1
        for path in dst.values():
            if os.path.exists(path):
                os.rename(path, backup(path, n))
                moved.append(path)
        if kind == 'checkpoint frame' and not has_markers:
            created.append(dst['marker'])
            shutil.copyfile(src['marker'] + '.vtkhdf', dst['marker'])
            set_restart_revision(dst['marker'])
        os.replace(tmp, dst['save'])
    except BaseException:
        for path in created:
            if os.path.exists(path):
                os.remove(path)
        for path in moved:
            os.rename(backup(path, n), path)
        raise
    print('%s: %s %s, converted' % (src['save'], kind, sizes))
    for path in moved:
        print('The earlier %s is kept as %s' % (path, backup(path, n)))

    if os.path.isfile(args.model + '.info'):
        shutil.copyfile(args.model + '.info', os.path.join(args.outdir, base + '.info'))
    print('Restart with:\n  restarting_from_modelname = %s\n  restarting_from_frame = %d'
          % (os.path.join(args.outdir, base), args.frame))


def backup(path, n):
    '''The name of the Nth kept copy of PATH, as rename_to_old_backup() in binaryio.cxx
    names it: PATH.old, PATH.old2, ...'''
    return path + '.old' + ('' if n == 1 else str(n))


def build_frame(kind, src, out, model, frame):
    '''Write the converted frame of SRC to OUT and return the note on what was added.'''
    if kind == '.vtkhdf pair':
        # The save file keeps its VTKHDF layout; the checkpoint's records join it at the root.
        shutil.copyfile(src['save'] + '.vtkhdf', out)
        with h5py.File(src['chkpt'] + '.vtkhdf', 'r') as chkpt, h5py.File(out, 'r+') as save:
            save.attrs['revision'] = np.int32(FILE_REVISION)     # int32, as DES writes it
            for name in chkpt:
                if isinstance(chkpt[name], h5py.Dataset) and name not in save:
                    save.create_dataset(name, data=chkpt[name][()])
    elif kind == 'des-binary pair':
        ndims, arrays = read_binary(src['save'])
        ndims_c, chkpt = read_binary(src['chkpt'])
        check_pair(src['save'], src['chkpt'], (ndims, ndims_c),
                   tuple(float(a[k][0]) if k in a else None
                         for a, k in ((arrays, 'time_sec'), (chkpt, 'time'))))
        for name, a in chkpt.items():
            arrays.setdefault(name, a)
        # The checkpoint's marker count makes a frame without markers look complete.
        if 'markerset.eta' not in arrays:
            die('%s holds no markers (sim.has_marker_output = no), and the checkpoint of a pair '
                'holds only their ids: this checkpoint cannot restart' % src['save'])
        write_hdf5(out, ndims, arrays)
    else:
        shutil.copyfile(src['save'] + '.vtkhdf', out)
    is_pair = kind != 'checkpoint frame'
    sizes = (add_frame_sizes(out, src['save'], model, frame) + add_plastic_strain_increment(out)
             if is_pair else '')
    note = (add_element_sizes(out) + sizes + add_surface_speed(out) + add_side_support(out)
            + rename_compaction_records(out))
    set_restart_revision(out)
    return note


if __name__ == '__main__':
    main()
