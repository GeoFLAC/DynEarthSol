#!/usr/bin/env python3
"""Verify explicit unsaturated transport in DES (verification levels U6, U7).

Usage: check_unsaturated_column.py EXECUTABLE OUTPUT_DIRECTORY [--ndims 3]

- transient: Gardner column against Srivastava and Yeh (1991). A water table at
  the base (their initial state for zero flux) receives a top infiltration
  flux. Checks: the error falls with resolution, the per-step fluid balance
  closes, and pressure goes negative (the unsaturated path runs).
- sharp front: a constant flux into dry van Genuchten soil (n = 8) against
  the travelling wave (Philip, 1957). Front height and profile error fall
  with resolution.
- steady: van Genuchten and Brooks-Corey columns reach the exact steady
  profile for a top flux. Storage does not enter the steady state, so a
  compressible pore fluid shortens the explicit run. In 2D the van Genuchten
  column also runs with saturation-weighted storage.
- modes (2D): the 5 cm transient without PT (dynamic relaxation,
  inertial_scaling 1e5, with and without global velocity scaling) matches the
  PT result. The transport does not depend on how mechanics reaches
  equilibrium.
- restart: exact checkpoint continuation of a partly unsaturated column, on a
  fixed and on a remeshed mesh, with the pt_initial_checkpoint.py comparator.
"""
import argparse
import json
import math
from pathlib import Path
import sys

import numpy as np

ROOT = Path(__file__).resolve().parents[3]
sys.path[:0] = [str(ROOT), str(ROOT / 'benchmarks' / 'poromechanics')]
from unsaturated_reference import InfiltrationWave, SaturationLaw, srivastava_yeh, steady_pressure

G, RHO, MU = 9.81, 1000.0, 1.002e-3
GAMMA = RHO * G
YEAR = 365.2422 * 86400
KS, ALPHA_HEAD = 1 / 3.6e5, 10.0  # Srivastava and Yeh example: 1 cm/h, 0.1/cm
PERM = KS * MU / GAMMA


from des_case import read_config, restart_check, pore_saturation_options, run_model, write_json

def column(ndims, res, tend, dt, *, law_options, table=-1.0, flux=0.9 * KS, fluid_bulk=2.17e9, frames=4):
    """A laterally confined column, z in [-1, 0], water table at `table`,
    fixed p = 0 at the base and an inward flux at the top."""
    cfg = read_config(ROOT / 'tests/functional/pt_hydrostatic_equilibrium.cfg')
    cfg['sim'].update(modelname='column', max_time_in_yr=repr(tend / YEAR),
                      output_time_interval_in_yr=repr(tend / frames / YEAR),
                      max_steps='100000000', output_step_interval='100000000')
    width = repr(2 * res)
    cfg['mesh'].update(xlength=width, ylength=width, zlength='1', resolution=repr(res),
                       largest_size=repr(res), smallest_size=repr(res))
    if ndims == 3:
        # An unstructured mesh depends on the platform: one thin cell in it can multiply
        # the explicit hydraulic substeps.
        cfg['mesh']['meshing_elem_shape'] = '1'
    # Above the water table the soil weighs less than the saturated lithostatic
    # initial stress assumes; the initial PT equilibrium removes that imbalance.
    cfg['control'].update(gravity=repr(G), fixed_dt=repr(dt), has_thermal_diffusion='false',
                          PT_max_iter='100000')
    cfg['bc'].update(vbc_x1='1', hbc_x1='0', hbc_z0='2', hbc_z1='3',
                     hbc_val_z1=repr(-flux))
    cfg['ic'].update(hydrostatic_head=repr(table), porosity_by_mattype='[0.4]')
    cfg['mat'].update(hydraulic_perm=f'[{PERM!r}]', fluid_visc=f'[{MU!r}]',
                      fluid_bulk_modulus=f'[{fluid_bulk!r}]', **law_options)
    return cfg


def run(exe, cfg, case):
    case.mkdir(parents=True)
    return run_model(exe, case, cfg, 'column', timeout=1800)


# A node's content is rounded at ~eps times its pore volume on each update, with
# random sign. Relative to one step's inflow, that floor grows with nodes and
# substeps, so it is largest for the 2.5 cm columns in 3D.
BALANCE_TOL = 1e-8


def balance_error(model, inflow):
    """Largest per-step balance residual, relative to the larger of the step's
    terms and its imposed inflow (all terms vanish at a steady state)."""
    worst = 0.0
    for frame in model.frames[1:]:
        b = model.read_field(frame, 'fluid balance')
        worst = max(worst, abs(b[4]) / max(np.abs(b[:4]).max(), inflow))
    return worst


def transient(exe, out, ndims):
    """U6: Gardner column against Srivastava-Yeh at T = alpha*Ks*t/dtheta = 0.5."""
    ret = pore_saturation_options(SaturationLaw('gardner', ALPHA_HEAD / GAMMA))
    sy = dict(length=1.0, alpha=ALPHA_HEAD, ks=KS, dtheta=0.4, qa=0.0, qb=0.9 * KS)
    # The step stays fixed while the spatial mesh is refined.
    # This is an isothermal flow check, so unused heat diffusion is disabled.
    dt = 60.0 if ndims == 2 else 30.0
    rows = []
    for res in (0.05, 0.025):
        model = run(exe, column(ndims, res, 7200.0, dt, law_options=ret), out / f'transient-{res}')
        assert model.ndims == ndims, 'the executable and --ndims disagree'
        err = []
        for i, frame in enumerate(model.frames):
            z = model.read_field(frame, 'coordinate')[:, -1] + 1.0
            p = model.read_field(frame, 'pore pressure')
            k = np.exp(ALPHA_HEAD * p / GAMMA)
            err.append(float(np.max(np.abs(k - srivastava_yeh(z, model.time[i], **sy)))))
        inflow = 0.9 * KS * (2 * res)**(ndims - 1) * dt
        rows.append(dict(resolution=res, nodes=len(z), max_error=err, final_time=model.time[-1],
                         p_min=float(p.min()), balance=balance_error(model, inflow)))
    coarse, fine = rows
    assert coarse['p_min'] < -5e3 and fine['p_min'] < -5e3, 'column did not stay unsaturated'
    assert fine['max_error'][-1] <= 2.5e-2, fine
    for a, b in zip(coarse['max_error'][1:], fine['max_error'][1:]):
        assert a / b >= 2.2, (coarse['max_error'], fine['max_error'])
    assert max(r['balance'] for r in rows) <= BALANCE_TOL, rows
    return rows


def modes(exe, out, ndims, reference):
    """The 5 cm transient without PT, as tectonic and cycle runs are set up.

    In 3D the stable step of dynamic relaxation is about 5e-5 s, so the
    7,200 s run would take 1.4e8 steps, more than max_steps; main() runs this
    part in 2D only.
    """
    ret = pore_saturation_options(SaturationLaw('gardner', ALPHA_HEAD / GAMMA))
    sy = dict(length=1.0, alpha=ALPHA_HEAD, ks=KS, dtheta=0.4, qa=0.0, qb=0.9 * KS)
    rows = {}
    for gvs in ('false', 'true'):
        cfg = column(ndims, 0.05, 7200.0, 0.0, law_options=ret)
        cfg['control'].update(has_PT='false', inertial_scaling='1e5', use_global_velocity_scaling=gvs)
        cfg['ic']['has_body_force_adjustment'] = 'false'
        model = run(exe, cfg, out / f'modes-gvs-{gvs}')
        assert model.ndims == ndims, 'the executable and --ndims disagree'
        frame = model.frames[-1]
        z = model.read_field(frame, 'coordinate')[:, -1] + 1.0
        k = np.exp(ALPHA_HEAD * model.read_field(frame, 'pore pressure') / GAMMA)
        rows[gvs] = float(np.max(np.abs(k - srivastava_yeh(z, model.time[-1], **sy))))
        assert abs(rows[gvs] - reference) <= 0.1 * reference, (rows, reference)
    return rows


def steady(exe, out, ndims):
    """U7: steady van Genuchten and Brooks-Corey profiles for a flux of Ks/2.

    In 2D the error must fall with resolution: at second order for van
    Genuchten and at about first order for Brooks-Corey, whose air-entry kink
    limits it. In 3D the short steps at 2.5 cm would make 2e6 s of explicit
    run too long, so one 5 cm run must stay within 6% of the profile range.
    In 2D the 5 cm van Genuchten column also runs with the fluid storage
    weighted by saturation (mat.pore_saturation_storage_option = 1), which
    changes the approach but not the steady profile, and must close its
    balance. The smaller storage shortens the explicit substeps, so the 3D
    run would exceed the per-run time limit.
    """
    laws = {'van_genuchten': (SaturationLaw('van_genuchten', 1 / 2e3, 2.0, 0.1), 3.0),
            'brooks_corey': (SaturationLaw('brooks_corey', 1 / 1e3, 1.5, 0.05), 1.5)}
    rows = {}
    for name, (ret, rate) in laws.items():
        rows[name] = []
        # A compressible fluid shortens the explicit run; it changes no steady
        # profile.
        dt = 300.0 if ndims == 2 else 120.0
        runs = [(res, 0) for res in ((0.05, 0.025) if ndims == 2 else (0.05,))]
        if name == 'van_genuchten' and ndims == 2:
            runs.append((0.05, 1))
        pressures = {}
        for res, storage in runs:
            options = dict(pore_saturation_options(ret), pore_saturation_storage_option=str(storage))
            cfg = column(ndims, res, 2e6, dt, law_options=options, flux=0.5 * KS, fluid_bulk=4e4, frames=2)
            model = run(exe, cfg, out / (f'steady-{name}-{res}' + ('-weighted' if storage else '')))
            assert model.ndims == ndims, 'the executable and --ndims disagree'
            frame = model.frames[-1]
            z = model.read_field(frame, 'coordinate')[:, -1] + 1.0
            p = model.read_field(frame, 'pore pressure')
            pressures[res, storage] = p
            exact = steady_pressure(ret, z, flux=0.5 * KS, perm=PERM, mu=MU, rho=RHO, g=G)
            inflow = 0.5 * KS * (2 * res)**(ndims - 1) * dt
            row = dict(resolution=res, max_error_pa=float(np.max(np.abs(p - exact))),
                       p_range=float(-exact.min()), balance=balance_error(model, inflow))
            if storage:
                row.update(storage_option=storage,
                           change_pa=float(np.max(np.abs(p - pressures[res, 0]))))
                assert row['change_pa'] <= 1e-6 * row['p_range'], row
                assert row['balance'] <= BALANCE_TOL, row
                rows[f'{name}_weighted_storage'] = row
                continue
            rows[name].append(row)
        assert max(r['balance'] for r in rows[name]) <= BALANCE_TOL, rows[name]
        if ndims == 2:
            coarse, fine = rows[name]
            assert coarse['max_error_pa'] / fine['max_error_pa'] >= rate, rows[name]
            assert fine['max_error_pa'] <= 0.02 * fine['p_range'], rows[name]
        else:
            assert rows[name][0]['max_error_pa'] <= 0.06 * rows[name][0]['p_range'], rows[name]
    return rows


def front_position(z, se, level):
    """Height where Se first rises to level, going up from the base along one
    vertical edge of the column."""
    i = int(np.argmax(se >= level))
    assert i > 0, 'the front is not inside the column'
    return float(z[i-1] + (level - se[i-1]) / (se[i] - se[i-1]) * (z[i] - z[i-1]))


def sharp_front(exe, out, ndims):
    """A constant flux into dry soil against the travelling wave.

    Van Genuchten soil with n = 8 starts at a uniform 20 kPa suction, where
    kr is about 1e-25, and takes a flux of Ks/2 at the top; the base keeps
    the initial pressure. Behind the front Se = 0.81, and 10% to 90% of that
    rise lies within 3 cm, so an element spans the front on every mesh. An
    element takes the mean of its nodal kr, so the wet node of an element
    on the front passes water to the dry one; mass conservation still fixes
    how much water has entered. The check compares the height of the front
    (half of its Se rise) and the L1 distance of the Se profile, as a
    length, with the wave placed to hold the inflow, along the vertical
    edge at the smallest x (and y). The node spacing dz on that edge is
    the length scale: the meshers place its nodes evenly but not one
    resolution apart. An interpolated front height depends on where the
    front sits between two nodes, so the frames are taken after the wave
    has moved 0.25 and 0.5 m, a whole number of spacings on every mesh.
    In 2D both errors must fall under refinement, to at most dz/2 on the
    finest mesh, and between the frames the front must move at the wave's
    speed within 1%. 3D runs the 5 cm mesh only, as the next one takes
    hours; its five spacings per frame interval hold both errors within
    dz/2 and the speed within 2%. The solid is stiff, so the dilatation
    term of the content stays below 1e-6 of the front's gain.
    """
    ret = SaturationLaw('van_genuchten', 1e-3, 8.0, 0.05)
    p_init, flux, phi, fluid_bulk = -2e4, 0.5 * KS, 0.4, 1e6  # phi as column() sets it
    wave = InfiltrationWave(ret, phi=phi, storage=phi / fluid_bulk, perm=PERM, flux=flux,
                            p_init=p_init, mu=MU, rho=RHO, g=G)
    se_init, se_wet = float(ret.se(p_init)), float(ret.se(wave.p_wet))
    level = 0.5 * (se_init + se_wet)
    travel = 0.25                       # m the wave moves between saved frames
    interval = travel / wave.speed
    # Step-based output puts each frame at exactly that travel.
    steps = math.ceil(interval / (600.0 if ndims == 2 else 300.0))
    dt = interval / steps
    rows = []
    for res in ((0.05, 0.025, 0.0125) if ndims == 2 else (0.05,)):
        cfg = column(ndims, res, 2 * interval, dt, law_options=pore_saturation_options(ret), flux=flux,
                     fluid_bulk=fluid_bulk)
        cfg['sim'].update(output_time_interval_in_yr='1e9', output_step_interval=str(steps),
                          max_steps=str(2 * steps))
        cfg['ic'].update(pore_pressure_option='2', pore_pressure_value=repr(p_init))
        cfg['bc'].update(hbc_val_z0=repr(p_init))
        cfg['mat'].update(bulk_modulus='[1e10]', shear_modulus='[1e10]')
        model = run(exe, cfg, out / f'sharp-front-{res}')
        assert model.ndims == ndims, 'the executable and --ndims disagree'
        assert model.frames == [0, 1, 2], model.frames
        x = model.read_field(0, 'coordinate')
        edge = np.all(x[:, :-1] == x[:, :-1].min(axis=0), axis=1)
        order = np.argsort(x[edge, -1])
        z = x[edge, -1][order]
        dz = float(z[-1] - z[0]) / (len(z) - 1)
        assert np.allclose(np.diff(z), dz, rtol=1e-9, atol=0), ('uneven edge nodes', np.diff(z))
        assert abs(travel / dz - round(travel / dz)) < 1e-9, ('travel is not a whole number of spacings', dz)
        inflow = flux * (2 * res)**(ndims - 1) * dt
        row = dict(resolution=res, spacing=dz, balance=balance_error(model, inflow), frames=[])
        for i, frame in enumerate(model.frames[1:], 1):
            np.testing.assert_array_equal(model.read_field(frame, 'coordinate'), x)
            se = ret.se(model.read_field(frame, 'pore pressure')[edge][order])
            exact = ret.se(wave.column(z, model.time[i], bottom=-1.0))
            fine = np.linspace(-1.0, 0.0, 100001)
            front = front_position(fine, ret.se(wave.column(fine, model.time[i], bottom=-1.0)), level)
            row['frames'].append(dict(
                time=model.time[i], front=front,
                front_error=front_position(z, se, level) - front,
                l1_error=float(np.trapezoid(np.abs(se - exact), z) / (se_wet - se_init))))
        rows.append(row)
    assert max(r['balance'] for r in rows) <= BALANCE_TOL, rows
    for key in ('front_error', 'l1_error'):
        errors = [abs(r['frames'][-1][key]) for r in rows]
        assert all(b < a for a, b in zip(errors, errors[1:])), (key, rows)
        assert errors[-1] <= 0.5 * rows[-1]['spacing'], (key, rows)
    for r in rows:
        first, last = r['frames'][0], r['frames'][-1]
        moved = last['front'] - first['front']
        r['speed_error'] = (last['front_error'] - first['front_error']) / moved
        assert abs(r['speed_error']) <= (0.01 if ndims == 2 else 0.02), rows
    return rows


def restart(exe, out):
    """Exact continuation of a partly unsaturated column, fixed and remeshed."""
    result = {}
    for mode in ('fixed', 'remesh'):
        cfg = read_config(ROOT / 'tests/functional/pt_remesh_restart.cfg')
        cfg['control']['PT_absolute_tolerance'] = '1e-8'
        if mode == 'fixed':
            cfg['control']['has_moving_mesh'] = 'false'
        cfg['ic']['hydrostatic_head'] = '-0.5'
        cfg['mat'].update(pore_saturation_options(SaturationLaw('van_genuchten', 2e-4, 1.6, 0.1)))
        restart_check(exe, cfg, out / f'restart-{mode}', 4, 1, require_remesh=mode == 'remesh', timeout=600)
        result[mode] = 'exact'
    return result


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('executable', type=Path)
    p.add_argument('output', type=Path)
    p.add_argument('--ndims', type=int, choices=(2, 3), default=2)
    a = p.parse_args()
    exe, out, ndims = a.executable.resolve(), a.output.resolve(), a.ndims
    out.mkdir(parents=True, exist_ok=False)
    summary = dict(ndims=ndims, transient=transient(exe, out, ndims))
    if ndims == 2:
        summary['modes'] = modes(exe, out, ndims, summary['transient'][0]['max_error'][-1])
    summary.update(sharp_front=sharp_front(exe, out, ndims), steady=steady(exe, out, ndims),
                   restart=restart(exe, out))
    write_json(out / 'summary.json', summary)
    print(json.dumps(summary, indent=2))
    modes_note = ' (PT and dynamic relaxation)' if ndims == 2 else ''
    print(f'PASS: unsaturated transient{modes_note}, sharp front, steady profiles, exact restart and remeshing')


if __name__ == '__main__':
    main()
