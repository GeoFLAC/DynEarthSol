#!/usr/bin/env python3
"""Check the penalty on the volume drift: the soft stress that update_force() puts on it.

Two plastic boxes with a remesh at each mesh check, a box of strong rock that dilates, a ridge, a viscous
box, boxes that shorten uniformly and a fixed mesh.

1. The "volume drift" of each frame is ln(V/V_ref) less its average to the nodes and back, from the
   frame's own mesh and "volume_ref". The
   "volume drift stress" follows from it, the bulk modulus and the dilation angle at the plastic strain
   of the element. Only long runs show what a dependence on the stress does (volume_drift_stress()).
2. A fault that weakens to 1 MPa gathers an RMS drift below 0.009 on the last mesh. It is 0.012
   without the penalty.
3. A remesh does not reset the drift that the penalty holds.
4. The force-balanced stress remap reaches its target with the penalty in the forces.
5. The surface processes move V_ref with the volume of the top elements: on a ridge that diffuses
   in a box at rest, these change by more than 10 %, with no drift above the elastic strain.
6. The penalty does not lock a slow viscous flow, as its reference volume relaxes with the Maxwell time:
   the first plume of the convection box of Blankenbach et al. (1989, case 1a) rises on 16 cells per
   side with an rms velocity within 4 % of that on 64 cells, 79.2 kappa/L. It is 74.6 without that.
7. A uniform change of volume is no drift: in each step of an explicit run, where viscous rock keeps its
   reference volume too, and in the large steps of the pseudo-transient solver.
8. A fixed mesh has no drift, and its frames hold no reference volume.
9. Equation (8b) of doc/time-step.md states the numbers of the code.
10. The share of the penalty in the internal work, which the log gives for each frame, is that of the sums over
   every tenth step of the work that the stress and the velocity of its frame give. A remesh keeps both sums,
   a uniform box has no share, and after a restart the log says that they start again.
11. A shortened box with a friction and a dilation angle of 30 degrees carries its exact limit load. It
   carries 0.91 of it without the part of the penalty for rock that dilates.
12. With pores that open, the penalty takes the dilation angle that the flow rule has left near the critical
   porosity, at most the friction angle.
"""
import argparse
from pathlib import Path
import re

import h5py
import numpy as np

from des_test_utils import (drift_penalty_law, read_config, run_des, simplex_volumes, volume_drift,
                            volume_drift_stress)

HERE = Path(__file__).resolve().parent
BULK = 50e9   # of 2d-ep-irregular.cfg


def run(exe, out, dilation=(0, 0), **sections):
    """Volume, connectivity, V_ref and the largest drift of each frame. The dilation angle goes from the
    first to the second value over a plastic strain of 0 to 0.1."""
    cfg = read_config(HERE/'2d-ep-irregular.cfg')
    cfg['sim'].update(modelname='drift', has_output_during_remeshing='yes',
                      has_derived_fields='yes', derived_fields='[volume-drift]')
    cfg['mat'].update(pls0='[0]', pls1='[0.1]', dilation_angle0=f'[{dilation[0]}]', dilation_angle1=f'[{dilation[1]}]')
    for name, values in sections.items():
        cfg[name].update(values)
    run_des(exe, out, 'input', cfg)
    frames = []
    for path in sorted(out.glob('drift.save.*.vtkhdf')):
        with h5py.File(path, 'r') as f:
            conn = f['connectivity'][:]
            volume = simplex_volumes(f['coordinate'][:], conn)
            drift = volume_drift(volume, f['volume_ref'][:], conn)
            np.testing.assert_allclose(f['volume drift'][:], drift, rtol=0, atol=1e-12)
            angle = np.interp(f['plastic strain'][:], (0, .1), dilation)
            np.testing.assert_allclose(f['volume drift stress'][:], volume_drift_stress(BULK, f['volume drift'][:], angle), rtol=1e-12)
            frames.append(dict(conn=conn, volume=volume, reference=f['volume_ref'][:], drift=np.abs(drift).max(),
                               step=int(np.ravel(f['steps'][()])[0])))
    for frame, share in zip(frames[1:], work_shares(out, len(frames) - 1)):
        frame['share'] = share
    return frames


def work_shares(out, count, since=''):
    """The share of the penalty in the internal work, in %, that the log gives for each of count frames."""
    found = re.findall(r'Volume drift penalty: (\S+) % of the internal work(.*)', (out/'input.log').read_text())
    assert [end for _, end in found] == [since]*count, found
    return [float(share) for share, _ in found]


def check_work_share(exe, out):
    """The share over the first steps of a box, against a frame at each step that the sums take, and after a restart."""
    cfg = read_config(HERE/'2d-ep-irregular.cfg')
    cfg['sim'].update(modelname='work', max_steps='100', output_step_interval='10',
                      has_derived_fields='yes', derived_fields='[volume-drift]')
    run_des(exe, out, 'input', cfg)
    expected = 0.
    for path in sorted(out.glob('work.save.*.vtkhdf'))[1:]:
        with h5py.File(path, 'r') as f:
            conn, x = f['connectivity'][:], f['coordinate'][:]
            corners, v, s = x[conn], f['velocity'][:][conn], f['stress'][:]
            edges = np.stack([corners[:, 1]-corners[:, 0], corners[:, 2]-corners[:, 0]], axis=1)
            gradient = np.linalg.solve(edges, np.stack([v[:, 1]-v[:, 0], v[:, 2]-v[:, 0]], axis=1))   # d_i v_j
            growth = np.trace(gradient, axis1=1, axis2=2)
            power = s[:, 0]*gradient[:, 0, 0] + s[:, 1]*gradient[:, 1, 1] + s[:, 2]*(gradient[:, 0, 1]+gradient[:, 1, 0])
            penalty = f['volume drift stress'][:]*growth
            scale = simplex_volumes(x, conn)*10*np.ravel(f['last step dt'][()])[0]
            expected = expected + np.stack([penalty*scale, (power+penalty)*scale])
    penalty, internal = np.abs(expected).sum(axis=1)
    share = work_shares(out, 10)[-1]
    print('share of the penalty in the internal work: %.3g %%, from the frames %.4g %%' % (share, 100*penalty/internal))
    assert abs(share*internal/(100*penalty) - 1) < 6e-3   # the log rounds to three digits

    cfg['sim'].update(is_restarting='yes', restarting_from_modelname='work', restarting_from_frame='5')
    run_des(exe, out, 'input', cfg)
    work_shares(out, 5, ' since the restart')


def limit_load(exe, out):
    """The load of a shortened box of strong rock that dilates, over its exact limit load."""
    angle, cohesion = 30, 44e6
    run(exe, out, dilation=(angle, angle),
        sim=dict(max_steps='70000', output_step_interval='35000'),
        mesh=dict(xlength='20e3', min_quality='0.3'), control=dict(surface_process_option='0'),
        bc=dict(vbc_val_x0='1e-9', vbc_val_x1='0'), ic=dict(weakzone_option='0'),
        mat=dict(cohesion0=f'[{cohesion}]', cohesion1=f'[{cohesion}]', friction_angle0=f'[{angle}]', friction_angle1=f'[{angle}]'))
    with h5py.File(max(out.glob('drift.save.*.vtkhdf')), 'r') as f:
        coordinate, conn, stress = f['coordinate'][:], f['connectivity'][:], f['stress'][:]
    # Each column is at yield: sigma_z - sigma_x = (N - 1) times the weight above + 2 c sqrt(N).
    top = coordinate[coordinate[:, 1] > -100]
    top = top[np.argsort(top[:, 0])]
    x, z = coordinate[conn].mean(axis=1).T
    ratio = (1 + np.sin(np.radians(angle)))/(1 - np.sin(np.radians(angle)))
    limit = (ratio - 1)*2700*10*(np.interp(x, *top.T) - z) + 2*cohesion*np.sqrt(ratio)
    volume = simplex_volumes(coordinate, conn)
    return np.average(stress[:, 1] - stress[:, 0], weights=volume)/np.average(limit, weights=volume)


def check_pore_limit(exe, out):
    """The penalty of rock whose dilation angle falls to zero as its pores open to the critical porosity."""
    start, critical, friction, dilation = .1, .1003, 10, 30
    cfg = read_config(HERE/'2d-ep-irregular.cfg')
    cfg['sim'].update(modelname='pores', max_steps='30000', output_step_interval='15000',
                      has_derived_fields='yes', derived_fields='[volume-drift]')
    cfg['control'].update(has_hydraulic_diffusion='yes', porosity_evolution_option='1')
    cfg['ic']['porosity_by_mattype'] = f'[{start}]'
    cfg['mat'].update(friction_angle0=f'[{friction}]', friction_angle1=f'[{friction}]', dilation_angle0=f'[{dilation}]',
                      dilation_angle1=f'[{dilation}]', critical_state_porosity=f'[{critical}]', hydraulic_perm='[1e-18]')
    run_des(exe, out, 'input', cfg)
    with h5py.File(max(out.glob('pores.save.*.vtkhdf')), 'r') as f:
        pores = np.maximum(f['porosity'][:], f['structural porosity'][:])
        drift, stress = f['volume drift'][:], f['volume drift stress'][:]
    sine = lambda angle: np.sin(np.radians(angle))
    left = np.minimum(sine(friction), sine(dilation)*np.clip((critical - pores)/(critical - start), 0, 1))
    np.testing.assert_allclose(stress, volume_drift_stress(BULK, drift, np.degrees(np.arcsin(left))), rtol=1e-9)
    return [int(n) for n in ((left == sine(friction)).sum(), ((left > 0) & (left < sine(friction))).sum(), (left == 0).sum())]


def plume_speed(exe, out):
    """The rms velocity in kappa/L of a square box of side L at the rise of its first plume."""
    side, kappa = 1e5, 1e-6
    cfg = read_config()
    cfg.read_dict(dict(
        sim=dict(modelname='plume', max_time_in_yr=str(.0179*side**2/kappa/3.15576e7),
                 output_time_interval_in_yr='1e20'),
        mesh=dict(meshing_option='1', xlength=str(side), ylength='1', zlength=str(side), resolution=str(side/16),
                  quality_check_step_interval='500', min_quality='0.4'),
        control=dict(gravity='10', characteristic_speed='1e-9', inertial_scaling='2e3'),
        bc=dict(vbc_val_x0='0', vbc_val_x1='0', vbc_z0='1', vbc_z1='1', has_winkler_foundation='no',
                has_water_loading='no', surface_temperature='273', mantle_temperature='1273', tbc_z0='1'),
        ic=dict(weakzone_option='0', temperature_option='5', temperature_anomaly_amplitude='50',
                temperature_anomaly_zcenter=str(-side/2), temperature_anomaly_xwidth=str(side/4),
                temperature_anomaly_zwidth=str(side/4)),
        # A viscosity for a Rayleigh number of 1e4.
        mat=dict(rheology_type='maxwell', rho0='[3300]', alpha='[3e-5]', heat_capacity='[1000]', therm_cond='[3.3]',
                 bulk_modulus='[50e9]', shear_modulus='[30e9]', min_viscosity='9.9e19', max_viscosity='9.9e19')))
    run_des(exe, out, 'input', cfg)
    with h5py.File(max(out.glob('plume.save.*.vtkhdf')), 'r') as f:
        volume = simplex_volumes(f['coordinate'][:], f['connectivity'][:])
        corners = f['velocity'][:][f['connectivity'][:]]
        # The integral of the square of the linear velocity in each triangle.
        square = ((corners**2).sum(axis=(1, 2)) + (corners.sum(axis=1)**2).sum(axis=1))/12
        return np.sqrt(np.average(square, weights=volume))*side/kappa


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument('executable', type=Path)
    parser.add_argument('output', type=Path)
    args = parser.parse_args()
    exe = args.executable.resolve()

    equation = r'p_e = K_e\,d_e \left[ %g + \frac{%g\,\sin\psi_e}{(1 + |d_e|/%g)^{%d/4}} \right]' % (*drift_penalty_law()[:3], 4*drift_penalty_law()[3])
    assert equation in (HERE.parents[1]/'doc/time-step.md').read_text(), equation

    weak = dict(sim=dict(max_steps='30000'), mesh=dict(min_quality='0.99', quality_check_step_interval='10000'),
                mat=dict(cohesion1='[1e6]', friction_angle1='[0]'))
    frames = run(exe, args.output/'weak', **weak)
    # The frames after the second remesh and before the third are on one mesh.
    remeshes = [i for i in range(1, len(frames)) if len(frames[i]['conn']) != len(frames[i-1]['conn'])]
    first, last = remeshes[1], remeshes[2]-1
    drift = volume_drift(frames[last]['volume'], frames[first]['volume'], frames[first]['conn'])
    gathered = np.sqrt((drift**2).mean())
    print('RMS drift on the last mesh: %.4f, largest %.3f' % (gathered, frames[last]['drift']))
    assert gathered < .009

    for i in remeshes:   # the frames before and after a remesh are of one step
        assert frames[i]['step'] == frames[i-1]['step'] and frames[i]['share'] == frames[i-1]['share']
    print('the penalty does %.3g %% of the internal work' % frames[-1]['share'])
    check_work_share(exe, args.output/'work')

    kept = [frames[i]['drift']/frames[i-1]['drift'] for i in remeshes]
    print('largest drift after each remesh over that before it:', *('%.2f' % x for x in kept))
    assert min(kept) > .2   # the interpolation averages about half of it away; a new reference leaves none

    run(exe, args.output/'remap', dilation=(10, 0), **{**weak, 'mesh': dict(weak['mesh'], force_balanced_stress_remap='yes')})
    log = (args.output/'remap/input.log').read_text()
    mismatch = [(float(a), float(b)) for a, b in re.findall(r'initial force mismatch RMS (\S+), final RMS (\S+),', log)]
    print('stress remap: force mismatch', *('%.1e to %.1e' % pair for pair in mismatch), sep='\n  ')
    assert len(mismatch) == 3 and all(final < 1e-6*initial for initial, final in mismatch)

    ridge = run(exe, args.output/'ridge', sim=dict(max_steps='4000', output_step_interval='1000'),
                mesh=dict(meshing_option='90', poly_filename=str(HERE/'2d-ridge.poly'), min_quality='0.01'),
                control=dict(surface_diffusivity='1e-3', gravity='0', characteristic_speed='1e-9'),
                bc=dict(vbc_val_x0='0', vbc_val_x1='0', has_winkler_foundation='no'))
    moved = np.abs(np.log(ridge[-1]['reference']/ridge[0]['reference'])).max()
    print('ridge: ln(V_ref) of a top element changed by %.3f, largest drift %.1e' % (moved, ridge[-1]['drift']))
    assert moved > .1 and ridge[-1]['drift'] < 1e-3

    load = limit_load(exe, args.output/'limit')
    print('strong rock that dilates: load over the exact limit load %.4f' % load)
    assert abs(load - 1) < .005

    counts = check_pore_limit(exe, args.output/'pores')
    print('elements whose dilation angle is the friction angle, falls, is zero:', *counts)
    assert min(counts) > 0

    speed = plume_speed(exe, args.output/'plume')
    print('rms velocity of the first plume: %.1f kappa/L' % speed)
    assert abs(speed/79.2 - 1) < .04

    for rheology in ('elastic', 'maxwell'):
        out = args.output/('uniform-' + rheology)
        cfg = read_config(HERE/'2d-ep-irregular.cfg')
        cfg['sim'].update(modelname='uniform', max_steps='11', output_step_interval='1',
                          has_derived_fields='yes', derived_fields='[volume-drift]')
        cfg['mesh'].update(meshing_option='1', xlength='10e3', resolution='10e3')   # two triangles
        cfg['control'].update(gravity='0', fixed_dt='1e7', surface_process_option='0')
        cfg['bc'].update(vbc_val_x0='0', vbc_val_x1='-2e-10', vbc_z0='1', vbc_z1='1',
                         has_winkler_foundation='no', has_water_loading='no')
        cfg['ic']['weakzone_option'] = '0'
        cfg['mat'].update(rheology_type=rheology, min_viscosity='1e18', max_viscosity='1e18')
        run_des(exe, out, 'input', cfg)
        frames = sorted(out.glob('uniform.save.*.vtkhdf'))
        assert len(frames) == 12
        penalty, moved = [], []
        for path in frames:
            with h5py.File(path, 'r') as f:
                penalty.append(np.abs(f['volume drift stress'][:]).max())
                moved.append(np.abs(f['volume_ref'][:]/5e7 - 1).max())
        print('uniform %s box, steps 0 to 11: largest penalty %.1e Pa, change of V_ref %.1e' % (rheology, max(penalty), max(moved)))
        assert max(penalty) < 1e-3 and max(moved) < 1e-12

    cfg = read_config(HERE/'2d-ep-irregular.cfg')
    cfg['sim'].update(modelname='uniform', max_steps='9', output_step_interval='9',
                      has_derived_fields='yes', derived_fields='[volume-drift]')
    cfg['mesh'].update(meshing_option='1', xlength='20e3')
    cfg['control'].update(has_PT='yes', PT_max_iter='200000', PT_relative_tolerance='1e-7',
                          gravity='0', fixed_dt='1e10')
    cfg['bc'].update(vbc_val_x0='0', vbc_val_x1='-2e-10', vbc_z0='1',
                     has_winkler_foundation='no', has_water_loading='no')
    cfg['ic']['weakzone_option'] = '0'
    cfg['mat']['rheology_type'] = 'elastic'
    run_des(exe, args.output/'uniform', 'input', cfg)
    with h5py.File(max((args.output/'uniform').glob('uniform.save.*.vtkhdf')), 'r') as f:
        volume = simplex_volumes(f['coordinate'][:], f['connectivity'][:])
        growth, drift = np.log(volume.sum()/f['volume_ref'][:].sum()), np.abs(f['volume drift'][:]).max()
    share, = work_shares(args.output/'uniform', 1)
    print('uniform box: ln(V/V_ref) %.1e, largest drift %.1e, share of the penalty %.1e %%' % (growth, drift, share))
    assert abs(growth) > 1e-4 and drift < 1e-3*abs(growth) and share < 1e-6

    cfg = read_config(HERE/'2d-ep-irregular.cfg')
    cfg['sim'].update(modelname='fixed', max_steps='20', output_step_interval='10')
    cfg['control']['has_moving_mesh'] = 'no'
    run_des(exe, args.output/'fixed', 'input', cfg)
    with h5py.File(max((args.output/'fixed').glob('fixed.save.*.vtkhdf')), 'r') as f:
        assert 'volume_ref' not in f
    work_shares(args.output/'fixed', 0)


if __name__ == '__main__':
    main()
