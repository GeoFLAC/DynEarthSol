#!/usr/bin/env python3
"""Check that a dynamic step never outruns the P-wave of the stiffest element.

A two-layer elastic box, a stiff and a soft layer, with the soft material as
mat.mattype_ref, in both material orders and with global velocity scaling on
and off. The automatic dynamic step comes from the reference material, so it
needs the cap at half the P-wave crossing time of the stiffest element. Each
run checks that every step stays at or below that time for the elements that
hold only the stiff material, and that the velocity does not grow.
"""

import argparse
import math
from pathlib import Path
import sys

import h5py
import numpy as np

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))
sys.path.insert(0, str(ROOT/'tests/functional'))
from Dynearthsol import Dynearthsol
from des_test_utils import read_config, run_des

STIFF = dict(rho=2700., bulk=65e9, shear=40e9)
SOFT = dict(rho=2400., bulk=5e9, shear=3e9)
INTERFACE_DEPTH = 0.5


def config(stiff_first, gvs, dim):
    cfg = read_config(ROOT/'tests/functional/pt_hydrostatic_equilibrium.cfg')
    # Fine enough that whole elements lie on each side of the interface.
    cfg['mesh']['resolution'] = '0.125' if dim == 2 else '0.25'
    cfg['sim'].pop('output_time_interval_in_yr', None)
    cfg['sim'].update(modelname='cap', max_time_in_yr='1e4', max_steps='20', output_step_interval='1')
    cfg['control'].update(is_quasi_static='false', use_global_velocity_scaling=str(gvs).lower(),
                          has_PT='false', has_moving_mesh='false', has_hydraulic_diffusion='false',
                          has_thermal_diffusion='false', gravity='0', damping_option='0', dt_fraction='1')
    cfg['bc'].update(vbc_x1='1', stress_val_z1='-1000')
    mats = [STIFF, SOFT] if stiff_first else [SOFT, STIFF]
    cfg['ic'].update(has_body_force_adjustment='false', mattype_option='1', num_mattype_layers='2',
                     layer_mattypes='[0,1]' if stiff_first else '[1,0]',
                     mattype_layer_depths=f'[{INTERFACE_DEPTH}]')
    cfg['mat'].update(num_materials='2', alpha='[0]', mattype_ref='1' if stiff_first else '0',
                      rho0='[{},{}]'.format(*(m['rho'] for m in mats)),
                      bulk_modulus='[{},{}]'.format(*(m['bulk'] for m in mats)),
                      shear_modulus='[{},{}]'.format(*(m['shear'] for m in mats)))
    return cfg, (0 if stiff_first else 1)


def heights(x, conn, dim):
    """Smallest height of each simplex: d*volume over its largest facet."""
    p = x[conn]
    if dim == 2:
        e = [p[:, 1]-p[:, 0], p[:, 2]-p[:, 1], p[:, 0]-p[:, 2]]
        area = 0.5*np.abs(e[0][:, 0]*(-e[2][:, 1]) - e[0][:, 1]*(-e[2][:, 0]))
        longest = np.max([np.linalg.norm(v, axis=1) for v in e], axis=0)
        return 2*area/longest
    vol = np.abs(np.einsum('ij,ij->i', p[:, 1]-p[:, 0], np.cross(p[:, 2]-p[:, 0], p[:, 3]-p[:, 0])))/6
    faces = [(0, 1, 2), (0, 1, 3), (0, 2, 3), (1, 2, 3)]
    big = np.max([0.5*np.linalg.norm(np.cross(p[:, b]-p[:, a], p[:, c]-p[:, a]), axis=1)
                  for a, b, c in faces], axis=0)
    return 3*vol/big


def check(exe, dim, out, stiff_first, gvs):
    name = f'{"stiff" if stiff_first else "soft"}-first-gvs-{"on" if gvs else "off"}'
    folder = out/f'{dim}d-{name}'
    cfg, stiff_id = config(stiff_first, gvs, dim)
    run_des(exe, folder, 'cap', cfg)
    model = Dynearthsol(str(folder/'cap'))
    x = model.read_field(0, 'coordinate')
    conn = model.read_field(0, 'connectivity')
    material = model.read_field(0, 'material')
    z = x[conn][:, :, -1]
    # Elements wholly on the stiff side of the interface hold only the stiff material.
    stiff_side = np.sign(np.mean(z[material == stiff_id]) + INTERFACE_DEPTH)
    pure = np.all(np.sign(z + INTERFACE_DEPTH) == stiff_side, axis=1) & (material == stiff_id)
    assert pure.any(), f'{name}: no element holds only the stiff material'
    cp = math.sqrt((STIFF['bulk'] + 4*STIFF['shear']/3)/STIFF['rho'])
    bound = 0.5*heights(x, conn, dim)[pure].min()/cp

    failures = []
    peak = 0.0
    for k, frame in enumerate(model.frames):
        path = folder/f'cap.save.{k:06d}.vtkhdf'
        with h5py.File(path, 'r') as f:
            dt = float(np.asarray(f['Checkpoint/dt'][()]).ravel()[0])
        if dt > bound*(1 + 1e-12):
            failures.append(f'{name} frame {k}: step {dt:.6e} s above the stiff P-wave bound {bound:.6e} s')
            break
        peak = max(peak, float(np.abs(model.read_field(frame, 'velocity')).max()))
    if peak > 1e-3:
        failures.append(f'{name}: peak velocity {peak:.3e} m/s, the run is unstable')
    for message in failures:
        print('FAIL', message)
    if not failures:
        print(f'PASS {dim}D {name}: step <= {bound:.4e} s, peak velocity {peak:.3e} m/s')
    return not failures


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('exe')
    parser.add_argument('out')
    parser.add_argument('--ndims', type=int, choices=(2, 3), required=True)
    args = parser.parse_args()
    out = Path(args.out)/'dynamic_dt_cap'
    ok = all([check(args.exe, args.ndims, out, stiff_first, gvs)
              for stiff_first in (True, False) for gvs in (True, False)])
    return 0 if ok else 1


if __name__ == '__main__':
    sys.exit(main())
