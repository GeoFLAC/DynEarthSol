#!/usr/bin/env python3
"""Check that the markers stay in the rock when a surface process of the user's own moves the top.

    check_own_process.py --ndims 2|3

Option 101 of control.surface_process_option is a template in bc.cxx. This check fills it in with a
uniform change, builds this source tree in a temporary folder, and moves the top of the column of
column.cfg up or down by 50 m, in 3D by 25 m. The markers must keep their place in the rock. An
erosion must remove those above the new surface. A deposition must add sediment markers in the new layer,
in 2D as many as option 102 does (3D has no such option).

make runs with fieldcheck=1, as for the build that run_tests.py needs, and its other default
variables: export HDF5_INCLUDE_DIR and HDF5_LIB_DIR if your build names them.
"""
import argparse
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
from des_test_utils import checkpoint_arrays, read_config, run_des  # noqa: E402

ROOT = HERE.parents[2]
TEMPLATE = 'double dh = 0;\n            {\n                // dh == ....\n'
RATE = 1e-2     # m/s
# In 3D the fixed timestep of column.cfg is too long once 40 m of the top elements are gone.
STEPS = {2: 20000, 3: 10000}
STILL = .1      # m; the column's elastic answer to the load is half of it


def build(folder, dim):
    """Build this tree in folder, with the template's change at the rate that the cfg gives as
    surface_diffusivity. Return the executable."""
    for path in ROOT.iterdir():
        if path.name in ('3x3-C', 'tetgen', 'triangle'):
            shutil.copytree(path, folder/path.name)     # make writes their objects
        elif path.is_dir() and path.name != '.git':
            (folder/path.name).symlink_to(path)
        elif path.suffix in ('.cxx', '.hpp', '.o') or path.name == 'Makefile' or \
                path.name.startswith(('.build-flags', '.feature-deps', '.link-flags')):
            shutil.copy2(path, folder)
    source = (ROOT/'bc.cxx').read_text()
    assert source.count(TEMPLATE) == 1, 'bc.cxx has no single template of option 101'
    (folder/'bc.cxx').write_text(source.replace(
        TEMPLATE, TEMPLATE.replace('= 0;', '= var.steps ? var.surfinfo.surf_diff * var.dt : 0;')))
    make = subprocess.run(['make', f'ndims={dim}', 'fieldcheck=1'], cwd=folder, text=True, stdout=subprocess.PIPE,
                          stderr=subprocess.STDOUT)
    assert make.returncode == 0, f'make with option 101 filled in stops:\n{make.stdout[-3000:]}'
    return folder/f'dynearthsol{dim}d'


def run(exe, folder, name, dim, **control):
    """The markers of the first and the last frame: id, genesis and height."""
    cfg = read_config(HERE/'column.cfg')
    cfg['sim'].update(modelname=name, has_marker_output='yes', max_steps=str(STEPS[dim]))
    cfg['mesh']['quality_check_step_interval'] = '500'
    cfg['markers'] = {'markers_per_element': '20'}
    cfg['control'].update(control)
    if dim == 3:
        cfg['bc'].update(vbc_y0='1', vbc_y1='1', vbc_val_y0='0', vbc_val_y1='0')
    run_des(exe, folder, name, cfg)
    frames = []
    for path in sorted(folder.glob(f'{name}.save.*.vtkhdf')):
        data = checkpoint_arrays(path.with_suffix(''), [f'markerset.{n}' for n in ('id', 'genesis', 'coord')])
        ident, genesis, coord = data.values()
        frames.append((ident, genesis, coord.reshape(len(ident), dim)[:, -1]))
    return frames[0], frames[-1]


def check(dim, folder):
    exe = build(folder, dim)
    change = RATE*float(read_config(HERE/'column.cfg')['control']['fixed_dt'])*STEPS[dim]
    expected = None
    if dim == 2:
        _, (_, genesis, _) = run(exe, folder, 'reference', dim, surface_process_option='102',
                                 pelagic_sedimentation_rate=str(RATE))
        expected = (genesis == 2).sum()         # 2: deposited
        print(f'option 102, deposition: sediment {expected}')
        assert expected > 0

    for name, top in (('deposition', change), ('erosion', -change)):
        (id0, _, z0), (id1, genesis, z1) = run(
            exe, folder, name, dim, surface_process_option='101', pelagic_sedimentation_rate='0',
            surface_diffusivity=str(np.sign(top)*RATE))
        start = dict(zip(id0, z0))
        rock = genesis == 0                     # 0: there from the start
        moved = max(abs(z-start[i]) for i, z in zip(id1[rock], z1[rock]))
        assert moved <= STILL, f'{name}: a marker moves {moved:g} m in the rock'
        kept = set(id1[rock])
        assert all((i in kept) == (z < top) for i, z in start.items() if abs(z-top) > STILL), \
            f'{name}: the markers that stay are not those below the new surface'
        layer = z1[genesis == 2]
        print(f'{dim}D {name}: markers {len(start)} -> {len(kept)}, sediment {len(layer)}, moved {moved:.3f} m')
        assert np.all((layer > -STILL) & (layer < top)), f'{name}: a sediment marker outside the new layer'
        if name == 'erosion':
            assert len(layer) == 0 and len(kept) < len(start)
        else:
            assert len(layer) == expected if dim == 2 else len(layer) > 0


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument('--ndims', type=int, choices=(2, 3), required=True)
    with tempfile.TemporaryDirectory(prefix='des-own-process-') as tmp:
        check(parser.parse_args().ndims, Path(tmp))
