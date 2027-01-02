#!/usr/bin/env python3
"""Exercise MMG refinement and recovery at thermal and material fronts."""
import argparse
from pathlib import Path
import shutil

import h5py
import numpy as np

from check_remesh_restart import configuration
from des_test_utils import edit_checkpoint, fields, physical_differences, run_des, simplex_heights, simplex_volumes
from Dynearthsol import Dynearthsol, scan_frames


def anomaly(ndims):
    cfg = configuration()
    # A small prescribed bottom displacement triggers a remesh each step.
    # Keep the interior well above the quality threshold so recovery is observable.
    h = .07 if ndims == 2 else .18
    cfg['mesh'].update(resolution=str(h), min_quality='.1', remeshing_option='1',
                       max_boundary_distortion='1e-7', mmg_verbose='-1',
                       mmg_max_temperature_difference=str(800*h),
                       mmg_min_density_contrast=str(.1*h), mmg_density_target_size=str(.45*h))
    cfg['sim'].update(output_step_interval='10')
    cfg['bc'].update(vbc_val_x0='0', vbc_val_x1='0', vbc_val_z0='-1e-4', vbc_val_z1='0')
    cfg['ic'].update(temperature_option='4', temperature_background='300',
                     temperature_anomaly_amplitude='500', temperature_anomaly_xcenter='.5',
                     temperature_anomaly_zcenter='-.5', temperature_anomaly_ycenter='.5',
                     temperature_anomaly_xwidth='.21', temperature_anomaly_ywidth='.21',
                     temperature_anomaly_zwidth='.21')
    cfg['mat']['alpha'] = '[2e-4]'
    return cfg


def run(exe, folder, cfg, ndims):
    log = run_des(exe, folder, 'input', cfg).stdout
    model = Dynearthsol(str(folder/cfg['sim']['modelname']))
    assert model.ndims == ndims
    # The last frame of each step is the post-remesh state.
    frames = {row['steps']: row for row in scan_frames(model.modelname)}
    assert log.count('Remeshing starts') == len(frames)-1 > 0
    rows = list(frames.values())
    last = Path(f"{model.modelname}.save.{rows[-1]['frame']:06d}")
    return last, rows


def check_recovery(exe, out, ndims, criteria, baseline):
    cfg = anomaly(ndims)
    cfg['mesh']['mmg_refinement_criteria'] = f'[{criteria}]'
    cfg['sim']['max_steps'] = '4'
    last, rows = run(exe, out/'active', cfg, ndims)
    counts = [row['nelem'] for row in rows[1:]]
    assert min(counts) > baseline, (baseline, counts)
    # Allow initial adaptation and MMG scatter, but catch alternating
    # refinement and collapse of the same band on successive remeshes.
    assert max(counts[1:]) < 1.25 * min(counts[1:]), counts
    with h5py.File(str(last)+'.vtkhdf', 'r') as checkpoint:
        np.testing.assert_array_equal(checkpoint['refined_elem_size_n'][:], checkpoint['init_elem_size_n'][:])

    # Remove the front without changing the mesh, criteria, or plastic history.
    seed = out/last.name
    shutil.copyfile(str(last)+'.vtkhdf', str(seed)+'.vtkhdf')
    edit_checkpoint(seed, replace={'temperature': 300.})
    cfg['sim'].update(modelname='uniform', is_restarting='true', max_steps='5',
                      restarting_from_modelname=str(out/'reset'),
                      restarting_from_frame=str(rows[-1]['frame']))
    _, recovered = run(exe, out/'recover', cfg, ndims)
    cfg['mesh']['mmg_remesh_size_recovery_ratio'] = '0'
    _, held = run(exe, out/'hold', cfg, ndims)
    coarse, fine = recovered[-1]['nelem'], held[-1]['nelem']
    assert coarse < min(min(counts), fine), (counts, coarse, fine)
    print(criteria, baseline, counts, 'uniform with/without recovery', coarse, fine)


def check_density_front(exe, out, ndims):
    # Hold temperature constant. In the wet cases the grain densities
    # are equal, so only pore space or water content can mark the front.
    for state in ('dry', 'saturated', 'partial'):
        cfg = anomaly(ndims)
        cfg['ic'].update(temperature_option='0', mattype_option='1', num_mattype_layers='2',
                         layer_mattypes='[0,1]', mattype_layer_depths='[0.5]')
        cfg['bc']['vbc_val_z0'] = '0'
        cfg['mesh'].update(min_quality='.99', remeshing_option='0', conservative_material_remap='true',
                           mmg_refinement_criteria='[density-contrast]')
        cfg['mat'].update(num_materials='2', rho0='[2650,3150]', alpha='[0]')
        if state != 'dry':
            cfg['control'].update(has_hydraulic_diffusion='true', has_poroelastic_pressure_feedback='false')
            cfg['mat'].update(rho0='[2650]', hydraulic_perm='[0]')
            cfg['ic'].update(porosity_by_mattype='[.1,.4]', pore_pressure_option='2', pore_pressure_value='40000')
        if state == 'partial':
            cfg['ic'].update(porosity_by_mattype='[.35]', pore_pressure_value='-50000')
            cfg['mat'].update(pore_saturation_option='[1]', pore_saturation_alpha='[1e-6,2e-4]')

        counts = []
        for threshold in ('.5', '.015'):
            cfg['mesh']['mmg_min_density_contrast'] = threshold
            _, rows = run(exe, out/state/f'contrast-{threshold}', cfg, ndims)
            counts.append(rows[-1]['nelem'])
        assert counts[0] < counts[1], (state, counts)
        print(state, 'density front', counts)


def check_output_volume_margin(exe, out, ndims, wet=False):
    # A refined thermal front contains cells above the remesh trigger but
    # below the retry threshold. Interior motion should suffice on this box.
    cfg = anomaly(ndims)
    mesh = cfg['mesh']
    mesh.update(mmg_refinement_criteria='[temperature-difference]',
                repair_after_mmg='yes', mmg_recover_altitude='yes',
                smallest_size='.35' if ndims == 2 else '.02',
                mmg_remesh_defensive_tiny_ratio='1.5')
    cfg['control']['has_thermal_diffusion'] = 'yes'
    cfg['mat'].update(therm_cond='[0]', heat_capacity='[1000]')
    mesh['meshing_verbosity'] = '0'
    if wet:
        cfg['control'].update(has_hydraulic_diffusion='yes', has_poroelastic_pressure_feedback='no')
        cfg['mat'].update(rheology_type='elasto-plastic', hydraulic_perm='[0]', num_materials='2')
        cfg['ic'].update(mattype_option='1', num_mattype_layers='2', layer_mattypes='[0,1]',
                         mattype_layer_depths='[0.1]', porosity_by_mattype='[.1,.2]',
                         pore_pressure_option='2', pore_pressure_value='40000')
        mesh['conservative_material_remap'] = 'yes'
    log = run_des(exe, out, 'input', cfg).stdout
    assert log.count('Remeshing starts') == 1, log
    if 'Local mesh repair after MMG:' not in log:
        # Different triangulations can already meet the margin on the
        # first pass. Verify that claim independently with repair off.
        mesh.update(repair_after_mmg='no', mmg_recover_altitude='no')
        baseline = run_des(exe, out/'unrepaired', 'input', cfg).stdout
        assert 'MMG attempt ' not in baseline and '[quality] WARNING' not in baseline, baseline
    assert 'MMG attempt ' not in log and '[quality] WARNING' not in log, log

    model = Dynearthsol(str(out/cfg['sim']['modelname']))
    frame = scan_frames(model.modelname)[-1]['frame']
    x, cells, quality = (model.read_field(frame, key)
                         for key in ('coordinate', 'connectivity', 'mesh quality'))
    # DES uses twice the triangle area or six times the tetrahedron volume
    # internally. Check the physical measure directly from the saved mesh.
    sizefactor = .433 if ndims == 2 else .118
    trigger = float(mesh['smallest_size'])*sizefactor*float(mesh['resolution'])**ndims
    ratio = simplex_volumes(x, cells).min()/trigger
    assert ratio >= np.sqrt(float(mesh['mmg_remesh_defensive_tiny_ratio']))*(1.-1.e-12), ratio
    assert quality.min() >= float(mesh['min_quality'])**(1 if ndims == 2 else 3)
    print('minimum cell volume / remesh trigger', ratio)


def check_altitude_recovery(exe, out, ndims):
    # The first refinement needs small elements. On the next adaptation
    # there is room to recover the shortest altitude by interior motion.
    cfg = anomaly(ndims)
    cfg['sim']['max_steps'] = '2'
    cfg['mesh'].update(mmg_refinement_criteria='[temperature-difference]',
                       repair_after_mmg='yes', smallest_size='.01')
    cfg['control']['has_thermal_diffusion'] = 'yes'
    cfg['mat'].update(therm_cond='[0]', heat_capacity='[1000]')

    def adapt(option):
        cfg['mesh']['mmg_recover_altitude'] = option
        folder = out/option
        _, rows = run(exe, folder, cfg, ndims)
        model = Dynearthsol(str(folder/cfg['sim']['modelname']))
        heights = []
        for row in rows:
            x, cells = (model.read_field(row['frame'], k) for k in ('coordinate','connectivity'))
            heights.append(simplex_heights(x, cells).min())
        fixed = x[model.read_field(rows[-1]['frame'],'bcflag').ravel() != 0]
        return heights, simplex_volumes(x,cells).sum(), fixed[np.lexsort(fixed.T)]

    before, volume, boundary = adapt('no')
    after, recovered, fixed = adapt('yes')
    np.testing.assert_allclose(after[1], before[1], rtol=1.e-10)
    assert after[1] < after[0] and after[2] >= after[1]*(1.-1.e-7), (before,after)
    np.testing.assert_allclose(recovered,volume,rtol=1.e-12)
    np.testing.assert_array_equal(fixed,boundary)
    print('minimum altitude without/with recovery', before, after)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('exe', type=Path)
    parser.add_argument('output', type=Path)
    parser.add_argument('--ndims', type=int, choices=(2, 3), required=True)
    args = parser.parse_args()
    out, ndims = args.output.resolve(), args.ndims
    out.mkdir(parents=True, exist_ok=False)

    def first_remesh(name, criteria=None):
        cfg = anomaly(ndims)
        if criteria:
            cfg['mesh']['mmg_refinement_criteria'] = f'[{criteria}]'
        return run(args.exe, out/name, cfg, ndims)

    default, rows = first_remesh('default')
    plastic, _ = first_remesh('plastic', 'plastic-strain')
    assert not physical_differences(fields(default), fields(plastic))
    for criterion in ('temperature-difference', 'density-contrast'):
        check_recovery(args.exe, out/criterion, ndims, criterion, rows[-1]['nelem'])

    check_output_volume_margin(args.exe, out/'margin', ndims)
    check_output_volume_margin(args.exe, out/'wet-margin', ndims, wet=True)
    check_altitude_recovery(args.exe, out/'altitude', ndims)
    check_density_front(args.exe, out/'fronts', ndims)
    combined, _ = first_remesh('combined', 'plastic-strain, temperature-difference, density-contrast')
    reversed_order, _ = first_remesh('reverse', 'density-contrast, temperature-difference, plastic-strain')
    assert not physical_differences(fields(combined), fields(reversed_order))


if __name__ == '__main__':
    main()
