#!/usr/bin/env python3
"""Check where and how a frame stores its arrays.
Usage: frame_layout.py EXECUTABLE CONFIG OUTPUT_DIRECTORY

The initial position (horizon, location_x, location_y) and the tensor components are
HDF5 virtual datasets of a column of coord0 or of a tensor, which hold no data of their own.
1. DES writes them so in every frame of a run with sim.has_derived_fields, in their group
   and at the root, with the values of the column: of the averaged tensor where the frame
   holds one as an array, and of the step's own tensor where it does not (frame 0).
   The frame before a remesh holds the averaged arrays of the regular frame of its step (the
   window that ends on that step), and the frame after it holds them as arrays of its new mesh.
   Frame 0 of the new run holds the step's own velocity, strain rate, plastic strain rate and
   stress under the averaged names too, as HDF5 hard links, in their group and at the root.
   Every frame of a run holds the same names, with derived fields and without.
2. 2vtk.py -u adds them so to the frames of a run without derived fields.
3. 2vtk.py -u -o leaves DES's virtual datasets and their source arrays as they were.
4. 2vtk.py writes them into a .vtu.
In 2D the 3-component points and vectors are virtual datasets of the 2 columns at the root,
as ParaView draws only a 3-component array as vectors: in DES's frames (1), after
2vtk.py -u -o (3), the element vectors s1, s3 and heat flux of the boxes (5), and the
vectors that 2vtk.py -u -p adds (2) or, with -o, writes over DES's (5).
5. An array goes into PointData or CellData by what it is, not by its length. A 2 km x 1 km
   box at 0.5 km resolution has as many nodes as elements (8); at 1 km every node is on the
   boundary, so the boundary segments are as many as the nodes (6); at 0.4 km neither holds
   (17 nodes, 19 elements, 13 segments). Frame 0 of each, with every derived field but
   darcy-flux (the boxes have no hydraulics), must hold the same names in PointData and in
   CellData.
Each box also needs its restart state in the /Checkpoint group, outside VTKHDF, where ParaView
does not list it: none of its names is in PointData, CellData or the grid block, and each has
its root name.
6. A run that cannot write all of a frame, as on a full disk, stops with exit 21 (I/O). Here a
   limit on the size of a file makes the writes fail: from half of the frame on, where the
   error names an array, and in its last bytes, which HDF5 writes when it closes the file.
   The .info file must not list the frame.
The output directory keeps the configs, logs and frames.
"""
import argparse
from pathlib import Path
import re
import resource
import shutil
import signal
import subprocess
import sys

import h5py
import numpy as np

from des_test_utils import check_same_fields, read_config, run_des, write_config

ROOT = Path(__file__).resolve().parents[2]
TWO_VTK = ROOT / '2vtk.py'
# mesh.resolution: nnode == nelem, nnode == nseg, and neither
BOXES = {'tie': '0.5e3', 'boundary': '1e3', 'apart': '0.4e3'}
# The 2D vectors of each group, by name: a 2D tensor also has 3 components.
VECTORS = {'PointData': ('velocity', 'velocity averaged', 'displacement', 'total displacement',
                         'force', 'PT residual force'),
           'CellData': ('s1', 's3', 'heat flux', 'darcy flux')}


def run(executable, source, output, name, timeout, **sim):
    cfg = read_config(source)
    cfg['sim'].update(modelname=name, max_steps='2000', output_step_interval='1000',
                      is_outputting_averaged_fields='yes', has_output_during_remeshing='yes',
                      **sim)
    # Every quality check remeshes, one at each regular frame: frames before and after a
    # remesh hold no averaged tensors.
    cfg['mesh'].update(quality_check_step_interval='1000', min_quality='0.99')
    run_des(executable, output, name, cfg, timeout)
    frames = sorted(str(p) for p in output.glob(name + '.save.*.vtkhdf'))
    assert len(frames) >= 4, (name, frames)
    return frames


def run_box(executable, source, output, name, resolution, timeout):
    """Frame 0 of a box with every derived field but darcy-flux: its sizes and group names."""
    cfg = read_config(source)
    cfg['sim'].update(modelname=name, max_steps='0', has_derived_fields='yes',
                      derived_fields='[initial-position, invariants, tensor-components, '
                                     'principal-stress, heat-flux, reference-pressure, volume-drift]')
    cfg['mesh'].update(meshing_option='1', xlength='2e3', zlength='1e3', resolution=resolution)
    run_des(executable, output, name, cfg, timeout)
    check_vectors(output / (name + '.save.000000.vtkhdf'), name, ('s1', 's3', 'heat flux'))
    with h5py.File(output / (name + '.save.000000.vtkhdf'), 'r') as f:
        sizes = int(f['nnode'][0]), int(f['nelem'][0]), int(f['segment'].shape[0])
        groups = {g: set(f['VTKHDF/grid/' + g]) for g in ('PointData', 'CellData')}
        checkpoint = set(f['Checkpoint'])
        shown = groups['PointData'] | groups['CellData'] | set(f['VTKHDF/grid'])
        if not checkpoint or checkpoint & shown or any(n not in f for n in checkpoint):
            sys.exit(f'FAIL {name}: /Checkpoint holds {sorted(checkpoint)}; in VTKHDF too: '
                     f'{sorted(checkpoint & shown)}; without a root name: '
                     f'{sorted(n for n in checkpoint if n not in f)}')
    return sizes, groups


def check_failed_writes(executable, source, output, timeout):
    cfg = read_config(source)
    cfg['sim'].update(modelname='cut', max_steps='0')
    write_config(output / 'cut.cfg', cfg)

    def run_cut(limit):
        def limit_file_size():
            signal.signal(signal.SIGXFSZ, signal.SIG_IGN)   # a write then fails instead of killing the run
            resource.setrlimit(resource.RLIMIT_FSIZE, (limit, limit))
        return subprocess.run([str(executable), 'cut.cfg'], cwd=output, text=True, timeout=timeout,
                              stdout=subprocess.PIPE, stderr=subprocess.STDOUT, preexec_fn=limit_file_size)

    result = run_cut(resource.RLIM_INFINITY)
    size = (output / 'cut.save.000000.vtkhdf').stat().st_size
    if result.returncode:
        sys.exit(f'FAIL: without a limit the run ends with exit {result.returncode}')
    (output / 'cut.info').unlink()
    frame = r"'cut\.save\.000000\.vtkhdf' failed"
    for limit, error in (size // 2, "Error: Writing '/[^']+' in " + frame), (size - 1, "Error: Writing " + frame):
        result = run_cut(limit)
        if result.returncode != 21 or not re.search(error, result.stdout):
            sys.exit(f'FAIL: a frame of {size} bytes cut at {limit} must give exit 21 and "{error}", not '
                     f'exit {result.returncode} and:\n{result.stdout[-2000:]}')
        if (output / 'cut.info').exists():
            sys.exit(f'FAIL: cut.info lists a frame of {size} bytes that was cut at {limit}')


def column_fields(f):
    """{name: (group, source, column)}, as DES chooses them: the averaged tensor where the
    frame holds one, not a second name of the step's own tensor."""
    ndims = f['VTKHDF/grid/PointData/coord0'].shape[1]
    components = ('XX', 'ZZ', 'XZ') if ndims == 2 else ('XX', 'YY', 'ZZ', 'XY', 'XZ', 'YZ')
    fields = {'horizon': ('PointData', 'coord0', ndims - 1),
              'location_x': ('PointData', 'coord0', 0)}
    if ndims == 3:
        fields['location_y'] = ('PointData', 'coord0', 1)
    grid = 'VTKHDF/grid/CellData/'
    for name in ('strain', 'strain-rate', 'stress'):
        src = name + ' averaged'
        if grid + src not in f or f[grid + src] == f[grid + name]:
            src = name
        for d, c in enumerate(components):
            fields[name + ' ' + c] = ('CellData', src, d)
    return fields


def check_aliases(path, label):
    """Every column field is virtual, in its group and at the root, and equals its column.
    Returns the number of frames that took an averaged tensor."""
    with h5py.File(path, 'r') as f:
        averaged = 0
        for name, (group, src, column) in column_fields(f).items():
            grid = 'VTKHDF/grid/' + group + '/'
            expected = f[grid + src][:, column]
            for where in (grid + name, name):
                if where not in f or not f[where].is_virtual:
                    sys.exit(f'FAIL {label}: {path}: {where} is missing or not virtual')
                if not np.array_equal(f[where][()], expected):
                    sys.exit(f'FAIL {label}: {path}: {where} differs from column {column} of {src}')
            averaged += src.endswith(' averaged')
        return averaged > 0


def check_first_frame_links(path, label):
    """Each averaged name of the frame is a second name of the step's own array."""
    with h5py.File(path, 'r') as f:
        for group, name in (('PointData', 'velocity'), ('CellData', 'plastic strain-rate'),
                            ('CellData', 'strain-rate'), ('CellData', 'stress')):
            for prefix in ('VTKHDF/grid/' + group + '/', ''):
                a = prefix + name + ' averaged'
                if a not in f or f[a] != f[prefix + name]:
                    sys.exit(f'FAIL {label}: {path}: {a} is not a second name of {prefix + name}')


def check_remesh_frames(paths, label):
    """The first two frames of a step, its regular frame and the frame before its remesh, hold
    the same averaged arrays; the third, after the remesh, holds arrays of its own mesh, not
    second names of the step's own fields. Returns the number of steps checked."""
    names = ('velocity averaged', 'plastic strain-rate averaged', 'strain-rate averaged',
             'stress averaged')
    by_step = {}
    for path in paths:
        with h5py.File(path, 'r') as f:
            by_step.setdefault(int(f['steps'][0]), []).append(path)
    checked = 0
    for step, group in by_step.items():
        if len(group) < 3:
            continue
        with h5py.File(group[0], 'r') as a, h5py.File(group[1], 'r') as b:
            for n in names:
                if n not in b or not np.array_equal(a[n][()], b[n][()]):
                    sys.exit(f'FAIL {label}: {group[1]}: {n} is not that of {group[0]}')
        with h5py.File(group[2], 'r') as c:
            rows = {'velocity averaged': int(c['nnode'][0])}
            for n in names:
                own = n[:-len(' averaged')]
                if (n not in c or c[n] == c[own] or c[n].shape[0] != rows.get(n, int(c['nelem'][0]))
                        or not np.isfinite(c[n][()]).all()):
                    sys.exit(f'FAIL {label}: {group[2]}: {n} is not an array of its mesh')
        checked += 1
    return checked


def check_vectors(path, label, required=()):
    """2D: the 3-component points and vectors are virtual datasets of their root arrays, which
    hold the 2 columns; their third column is unmapped and reads 0. Checks each of VECTORS that
    the frame holds; required: the ones it must hold."""
    assert set(required) <= {n for names in VECTORS.values() for n in names}, required
    with h5py.File(path, 'r') as f:
        if f['VTKHDF/grid/PointData/coord0'].shape[1] != 2:
            return
        pairs = [('VTKHDF/grid/Points', 'coordinate')]
        if 'VTKHDF/markerset/Points' in f:
            pairs.append(('VTKHDF/markerset/Points', 'markerset.coord'))
        pairs += [('VTKHDF/grid/' + group + '/' + n, n) for group, names in VECTORS.items()
                  for n in names if 'VTKHDF/grid/' + group + '/' + n in f or n in required]
        for vector, root in pairs:
            if vector not in f:
                sys.exit(f'FAIL {label}: {path}: it has no {vector}')
            v, r = f[vector], f[root]
            if not v.is_virtual or r.is_virtual or v.shape != (r.shape[0], 3) or r.shape[1] != 2:
                sys.exit(f'FAIL {label}: {path}: {vector} is not a 3-column virtual dataset '
                         f'of the stored 2-column {root}')
            a = v[()]
            if not (np.array_equal(a[:, :2], r[()]) and not a[:, 2].any()):
                sys.exit(f'FAIL {label}: {path}: {vector} is not {root} with a zero column')


def update(frames, output, name, options):
    """Run 2vtk.py with options on copies of the frames, in their own directory."""
    work = output / name
    work.mkdir()
    model = Path(frames[0]).name.split('.save.')[0]
    shutil.copy(output / (model + '.info'), work)
    for frame in frames:
        shutil.copy(frame, work)
    with (output / (name + '.log')).open('w') as stream:
        subprocess.run([sys.executable, str(TWO_VTK)] + options + [model], cwd=work,
                       stdout=stream, stderr=subprocess.STDOUT, check=True)
    return work, model


def main():
    p = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    p.add_argument('executable', type=Path)
    p.add_argument('config', type=Path)
    p.add_argument('output', type=Path)
    p.add_argument('--timeout', type=int, default=900)
    args = p.parse_args()
    output = args.output.resolve()
    if output.exists():
        shutil.rmtree(output)
    output.mkdir(parents=True)
    executable, config = args.executable.resolve(), args.config.resolve()

    # 1. DES
    derived = run(executable, config, output, 'derived', args.timeout, has_derived_fields='yes',
                  derived_fields='[initial-position, invariants, tensor-components]')
    kinds = [check_aliases(path, 'DES') for path in derived]
    check_first_frame_links(derived[0], 'DES')
    if not check_remesh_frames(derived, 'DES'):
        sys.exit('FAIL: the run must remesh on a step with a regular frame')
    check_same_fields(output, 'derived')
    for path in derived:
        check_vectors(path, 'DES')
    if not (any(kinds) and not all(kinds)):
        sys.exit(f'FAIL: the run must hold frames with and without averaged tensors: {kinds}')

    # 2. 2vtk.py -u on a run without derived fields
    plain = run(executable, config, output, 'plain', args.timeout)
    check_same_fields(output, 'plain')
    work, model = update(plain, output, 'plain-update', ['-u', '-p'])
    for path in sorted(work.glob(model + '.save.*.vtkhdf')):
        check_aliases(path, '2vtk.py -u -p')
        check_vectors(path, '2vtk.py -u -p', ('s1', 's3'))

    # 3. 2vtk.py -u -o keeps DES's virtual datasets and their sources
    work, model = update(derived, output, 'derived-update', ['-u', '-o'])
    for before in derived:
        after = work / Path(before).name
        check_aliases(after, '2vtk.py -u -o')
        check_vectors(after, '2vtk.py -u -o')
        with h5py.File(before, 'r') as a, h5py.File(after, 'r') as b:
            for group, src, _ in set(column_fields(a).values()):
                path = 'VTKHDF/grid/' + group + '/' + src
                if not np.array_equal(a[path][()], b[path][()]):
                    sys.exit(f'FAIL 2vtk.py -u -o: {after}: {path} changed')

    # 4. 2vtk.py writes the fields into a .vtu
    work, model = update(derived, output, 'derived-vtu', [])
    names = set(column_fields(h5py.File(derived[-1], 'r')))
    vtu = sorted(work.glob(model + '.*.vtu'))
    assert vtu, work
    text = vtu[-1].read_text(errors='replace')
    missing = sorted(n for n in names if f'Name="{n}"' not in text)
    if missing:
        sys.exit(f'FAIL 2vtk.py: {vtu[-1]} has no {missing}')

    # 5. The groups of boxes whose array lengths coincide
    frames = {name: run_box(executable, config, output, name, resolution, args.timeout)
              for name, resolution in BOXES.items()}
    sizes = {name: s for name, (s, _) in frames.items()}
    (tn, te, _), (bn, _, bs), (an, ae, as_) = sizes['tie'], sizes['boundary'], sizes['apart']
    if tn != te or bn != bs or an in (ae, as_):
        sys.exit(f'FAIL: the boxes have {sizes} nodes/elements/segments; the test needs '
                 'nnode == nelem, nnode == nseg and a mesh with neither')
    work, model = update([output / 'apart.save.000000.vtkhdf'], output, 'apart-update',
                         ['-u', '-o', '-p'])
    check_vectors(work / 'apart.save.000000.vtkhdf', '2vtk.py -u -o -p', ('s1', 's3', 'heat flux'))
    apart = frames['apart'][1]
    for name, tie in ('nnode == nelem', frames['tie'][1]), ('nnode == nseg', frames['boundary'][1]):
        for group in ('PointData', 'CellData'):
            if tie[group] != apart[group]:
                sys.exit(f'FAIL: {group} differs where {name}: only there '
                         f'{sorted(tie[group] - apart[group])}, missing {sorted(apart[group] - tie[group])}')

    # 6. A frame that is not written completely
    check_failed_writes(executable, config, output, args.timeout)
    print(f'PASS: the column fields are virtual datasets of their columns in {len(derived)} '
          'DES frames; 2vtk.py -u adds them so, -u -o keeps them, and the .vtu holds them; '
          'in 2D the nodal and element vectors are virtual datasets of their 2 columns, '
          'also those 2vtk.py -u -p writes; '
          f'where nnode == nelem ({tn}) and where nnode == nseg ({bn}), the {len(apart["PointData"])} nodal and '
          f'{len(apart["CellData"])} element arrays are in the groups of a mesh with neither; '
          'the restart state is in /Checkpoint only, with its root names; '
          'a frame that cannot be written stops the run with exit 21')


if __name__ == '__main__':
    main()
