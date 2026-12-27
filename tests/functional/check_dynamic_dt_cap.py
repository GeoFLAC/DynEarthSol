#!/usr/bin/env python3
"""Check that a dynamic step never outruns the P-wave of the stiffest element.

A two-layer elastic box, a stiff and a soft layer, with the soft material as
mat.mattype_ref, in both material orders and with global velocity scaling on
and off. The automatic dynamic step comes from the reference material, so it
needs the cap at half the P-wave crossing time of the stiffest element. Each
run checks that every step stays at or below that time for the elements that
hold only the stiff material, and that the velocity does not grow.

Restarts without global velocity scaling keep the saved step unless its controls
or its dynamic-step inputs changed. The restart cases: stiffer materials, a
checkpoint written before the cap (no saved inputs, an uncapped step), an unused
material added, a changed alpha and a changed mat.mattype_ref, which must take the
step of a fresh run with the new inputs, and an unchanged continuation on a moving
mesh, which must stay bit for bit.
"""

import argparse
import copy
import math
from pathlib import Path
import sys

import h5py
import numpy as np

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))
sys.path.insert(0, str(ROOT/'tests/functional'))
from Dynearthsol import Dynearthsol
from des_test_utils import compare_continuation, read_config, run_des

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


def stiff_bound(model, frame, dim, stiff_id):
    x = model.read_field(frame, 'coordinate')
    conn = model.read_field(frame, 'connectivity')
    material = model.read_field(frame, 'material')
    z = x[conn][:, :, -1]
    side = np.sign(np.mean(z[material == stiff_id]) + INTERFACE_DEPTH)
    pure = np.all(np.sign(z + INTERFACE_DEPTH) == side, axis=1) & (material == stiff_id)
    assert pure.any(), 'no element holds only the stiff material'
    cp = math.sqrt((STIFF['bulk'] + 4*STIFF['shear']/3)/STIFF['rho'])
    return 0.5*heights(x, conn, dim)[pure].min()/cp


def resume(exe, folder, cfg, name, steps, source=None):
    cfg = copy.deepcopy(cfg)
    cfg['sim'].update(modelname=name, max_steps=str(steps), is_restarting=str(source is not None).lower())
    if source is not None:
        cfg['sim'].update(restarting_from_modelname=str(source), restarting_from_frame='1')
    run_des(exe, folder, name, cfg)
    return Dynearthsol(str(folder/name))


def first_step(folder, name):
    """The time from frame 1, where the run resumed, to frame 2: the first resumed step."""
    t = []
    for k in (1, 2):
        with h5py.File(folder/f'{name}.save.{k:06d}.vtkhdf', 'r') as f:
            t.append(float(np.asarray(f['VTKHDF/grid/time_sec'][()]).ravel()[0]))
    return t[1] - t[0]


def check_restarts(exe, dim, out):
    ok = True
    cfg, stiff_id = config(True, False, dim)

    # 1. Resumed with stiffer materials: the fresh run had the soft material in both layers.
    folder = out/f'{dim}d-restart-stiffer'
    soft = copy.deepcopy(cfg)
    soft['mat'].update(rho0=f"[{SOFT['rho']},{SOFT['rho']}]", bulk_modulus=f"[{SOFT['bulk']},{SOFT['bulk']}]",
                       shear_modulus=f"[{SOFT['shear']},{SOFT['shear']}]")
    resume(exe, folder, soft, 'fresh', 2)
    model = resume(exe, folder, cfg, 'resumed', 4, folder/'fresh')
    ok &= report(f'{dim}D restart with stiffer materials', first_step(folder, 'resumed'),
                 stiff_bound(model, 1, dim, stiff_id))

    # 2. A checkpoint from before the cap: no saved dynamic-step inputs, and an uncapped step.
    folder = out/f'{dim}d-restart-old'
    resume(exe, folder, cfg, 'fresh', 2)
    with h5py.File(folder/'fresh.save.000001.vtkhdf', 'r+') as f:
        saved = 'Checkpoint/dynamic step inputs' in f
        # Each checkpoint value is also a virtual dataset at the root; change both copies.
        for path in ('Checkpoint/dynamic step inputs', 'dynamic step inputs'):
            if path in f:
                del f[path]
        dt = np.asarray(f['Checkpoint/dt'][()])*4.6
        for path in ('Checkpoint/dt', 'dt'):
            if path in f:
                del f[path]
                f[path] = dt
    if not saved:
        print(f'FAIL {dim}D restart from a pre-cap checkpoint: the checkpoint lacks the dynamic step inputs')
        ok = False
    else:
        model = resume(exe, folder, cfg, 'resumed', 4, folder/'fresh')
        ok &= report(f'{dim}D restart from a pre-cap checkpoint', first_step(folder, 'resumed'),
                     stiff_bound(model, 1, dim, stiff_id))

    # 3. An unused material added on restart: the restart must work and keep the cap.
    folder = out/f'{dim}d-restart-extra-material'
    resume(exe, folder, cfg, 'fresh', 2)
    extra = copy.deepcopy(cfg)
    extra['mat'].update(num_materials='3', rho0=extra['mat']['rho0'][:-1] + f",{SOFT['rho']}]",
                        bulk_modulus=extra['mat']['bulk_modulus'][:-1] + f",{SOFT['bulk']}]",
                        shear_modulus=extra['mat']['shear_modulus'][:-1] + f",{SOFT['shear']}]")
    try:
        model = resume(exe, folder, extra, 'resumed', 4, folder/'fresh')
        ok &= report(f'{dim}D restart with an unused material added', first_step(folder, 'resumed'),
                     stiff_bound(model, 1, dim, stiff_id))
    except Exception as e:
        print(f'FAIL {dim}D restart with an unused material added: {str(e)[:200]}')
        ok = False

    # 4. Changed alpha (hot rock is lighter) and changed mat.mattype_ref: the first resumed
    # step equals the step of a fresh run with the new inputs. The mesh is fixed.
    hot = copy.deepcopy(cfg)
    hot['bc'].update(surface_temperature='1273', mantle_temperature='1273')
    hot_alpha = copy.deepcopy(hot)
    hot_alpha['mat']['alpha'] = '[3e-5,0]'
    soft_layers = copy.deepcopy(cfg)
    soft_layers['ic']['layer_mattypes'] = '[1,1]'
    soft_ref0 = copy.deepcopy(soft_layers)
    soft_ref0['mat']['mattype_ref'] = '0'
    for label, before, after in (('alpha', hot, hot_alpha), ('mat.mattype_ref', soft_layers, soft_ref0)):
        folder = out/f'{dim}d-restart-{label.replace(".", "-")}'
        resume(exe, folder, before, 'fresh', 2)
        resume(exe, folder, after, 'resumed', 4, folder/'fresh')
        resume(exe, folder, after, 'reference', 2)
        step, fresh = first_step(folder, 'resumed'), first_step(folder, 'reference')
        if abs(step - fresh) > 1e-9*fresh:
            print(f'FAIL {dim}D restart with changed {label}: first step {step:.6e} s, fresh {fresh:.6e} s')
            ok = False
        else:
            print(f'PASS {dim}D restart with changed {label}: first step {step:.6e} s = fresh {fresh:.6e} s')

    # 5. An unchanged continuation on a moving mesh stays bit for bit.
    folder = out/f'{dim}d-restart-continue'
    moving = copy.deepcopy(cfg)
    moving['control']['has_moving_mesh'] = 'true'
    resume(exe, folder, moving, 'fresh', 12)
    resumed = resume(exe, folder, moving, 'resumed', 12, folder/'fresh')
    try:
        payloads = compare_continuation(folder, 'fresh', resumed)
        print(f'PASS {dim}D unchanged moving-mesh continuation: {payloads} payloads match')
    except AssertionError as e:
        print(f'FAIL {dim}D unchanged moving-mesh continuation: {str(e)[:300]}')
        ok = False
    return ok


def report(name, step, bound):
    if step > bound*(1 + 1e-12):
        print(f'FAIL {name}: first step {step:.6e} s above the stiff P-wave bound {bound:.6e} s')
        return False
    print(f'PASS {name}: first step {step:.4e} s <= {bound:.4e} s')
    return True


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('exe')
    parser.add_argument('out')
    parser.add_argument('--ndims', type=int, choices=(2, 3), required=True)
    args = parser.parse_args()
    out = Path(args.out)/'dynamic_dt_cap'
    ok = all([check(args.exe, args.ndims, out, stiff_first, gvs)
              for stiff_first in (True, False) for gvs in (True, False)])
    ok = check_restarts(args.exe, args.ndims, out) and ok
    return 0 if ok else 1


if __name__ == '__main__':
    sys.exit(main())
