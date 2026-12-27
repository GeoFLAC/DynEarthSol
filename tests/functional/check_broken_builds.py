#!/usr/bin/env python3
"""Check that a build that loses a field stops with the field's name (doc/field-table.md).

Usage: check_broken_builds.py OUTPUT_DIRECTORY [--make "ndims=2 fieldcheck=1"] [--jobs N]

Each case breaks one line of a copy of the sources, as a developer could by mistake, builds
it and runs it. The run, or its restart from frame 1, must stop with exit code 60 and the
case's message. The unbroken copy must pass both. The repository itself is not changed.

Build the 2D executable first and give the same options with --make, fieldcheck=1 among them: the
copies take its objects, so that each compiles one file.
"""
import argparse
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import shutil
import subprocess

ROOT = Path(__file__).resolve().parents[2]
from des_test_utils import read_config, run_des

EXIT_INTERNAL_ASSERT = 60   # exit_codes.hpp
COPIED = ('*.cxx', '*.hpp', '*.2d.o', 'Makefile', '.build-flags*.2d', '.link-flags.2d', '.feature-deps.2d.mk')
BUILT_IN = ('3x3-C', 'tetgen', 'triangle')   # make writes objects here, so a link would change the repository's

INITIAL_STRESS = '''    initial_stress_state(param, var, *var.stress, *var.stressyy, *var.old_mean_stress, *var.strain, var.compensation_pressure);
'''

# The one of the time step, not the one of the isostasy adjustment.
UPDATE_STRAIN_RATE = '''    update_strain_rate(var, *var.strain_rate);
    compute_dvoldt(var, *var.ntmp, *var.etmp);'''

# The one in update_mesh().
COMPUTE_MASS = '''        if (param.control.use_global_velocity_scaling) var.dt = compute_dt(param, var);
        compute_mass(param, var, var.max_vbc_val, *var.volume_n, *var.mass,
                     *var.tmass, *var.nodal_pressure_storage, *var.ymass, *var.tmp_result);'''

# The ones of the time step, not the ones of the isostasy adjustment.
FORCE = '''    update_force(param, var, *var.force, *var.force_residual, *var.tmp_result);
    if (var.local_step.wave_height_cutoff > 0.) integrate_local_waves(param,var,wave_displacement);
'''
VELOCITY = '''    update_velocity(param, var, *var.vel);
'''
SLOW_DT = '''        if ((slow_step || new_ti_limit || refresh_local) && !dt_chosen)
            var.dt = compute_dt(param, var, nullptr, local_steps);'''

ROTATE_STRESS = '''        if (param.mat.rheol_type & MatProps::rh_elastic)
            rotate_stress('''

UPDATE_VELOCITY = '''void update_velocity(const Param& param, const Variables& var, array_t& vel)
{
    MARK_CALL(var);
'''

REMESH_IF_NEEDED = '            double min_quality = remesh_if_needed(param, var);\n'

# After the masses of the step.
AFTER_MASSES = "        // Drain the async rotate_stress: the monitor and the slow-step updates below read\n"

# name: (file, the text to change, its replacement, the message)
CASES = {
    'allocation': ('fields.cxx', '        var.delta_plstrain = new double_vec(e);\n', '', 'delta_plstrain is not allocated'),
    'init': ('dynearthsol.cxx', INITIAL_STRESS, '', 'The run calls initial_weak_zone() before initial_stress_state()'),
    'write': ('output.cxx', 'bin.write_point_array(*var.surfinfo.dhacc, "dhacc");', '',
              "Output: the frame lacks 'dhacc'"),
    'group': ('output.cxx', 'bin.write_cell_array(*var.strain, "strain");',
              '{ const HDF5Output::CheckpointScope scope(bin); bin.write_cell_array(*var.strain, "strain"); }',
              "Output: 'strain' is in the frame's /Checkpoint group"),
    'read': ('dynearthsol.cxx', 'bin.read_array(*var.surfinfo.dhacc, "dhacc");', '',
             "The restart did not read 'dhacc'"),
    'guarded-read': ('dynearthsol.cxx', '        if (has_motion_dt)\n            bin.read_scalar(var.motion_dt, "motion dt");', '',
                     "The restart did not read 'motion dt'"),
    'profile-read': ('dynearthsol.cxx', '            rd(prof.elem_reldepth, "elem_reldepth", ne);\n', '',
                     "The restart did not read 'side_prof_elem_reldepth.x0'"),
    'mass': ('dynearthsol.cxx', COMPUTE_MASS, COMPUTE_MASS.split('\n')[0],
             'The isostasy adjustment left volume_n out of date'),
    # In one step without a frame: the next step makes the call again.
    'mass-once': ('dynearthsol.cxx', COMPUTE_MASS, COMPUTE_MASS.replace('compute_mass(', 'if (var.steps != 2) compute_mass('),
                  'The step left volume_n out of date, at step 2: its input volume changed'),
    'call-once': ('dynearthsol.cxx', ROTATE_STRESS, ROTATE_STRESS.replace('if (', 'if (var.steps != 2 && '),
                  'The step skipped rotate_stress(), at step 2'),
    'before-frame': ('dynearthsol.cxx', ROTATE_STRESS, ROTATE_STRESS.replace('if (', 'if (var.steps != 93 && '),
                     'Output: before this frame, the run skipped rotate_stress(), at step 93'),
    'second-update': ('dynearthsol.cxx', 'if (!param.control.has_PT) apply_vbcs(param, var, *var.vel);', '',
                      'The run calls update_coordinate() before apply_vbcs()'),
    'rebuild': ('dynearthsol.cxx', 'if (!result.flow_advanced_before_surface_diffusion) update_element_volumes(var);', '',
                'The isostasy adjustment skipped update_element_volumes()'),
    'step': ('dynearthsol.cxx', UPDATE_STRAIN_RATE, UPDATE_STRAIN_RATE.split('\n')[1],
             'The run calls compute_dvoldt() before update_strain_rate()'),
    'order': ('dynearthsol.cxx', FORCE+VELOCITY, VELOCITY+FORCE, 'The run calls update_velocity() before update_force()'),
    'slow-step': ('dynearthsol.cxx', SLOW_DT, '', 'The step skipped compute_dt(), at step 10'),
    'change': ('fields.cxx', UPDATE_VELOCITY, UPDATE_VELOCITY + '    (*var.temperature)[0] += 1;\n',
               'Error: update_velocity() changes temperature in step 1,'),
    'loop-change': ('dynearthsol.cxx', AFTER_MASSES,
                    '        if (slow_step) (*var.temperature)[0] += 1;\n' + AFTER_MASSES,
                    'Error: The time loop changes temperature in step 10,'),
    'every-step': ('dynearthsol.cxx', SLOW_DT, SLOW_DT.replace('(slow_step || new_ti_limit || refresh_local) && ', ''),
                   'Error: The run calls compute_dt() in step 1, which is not a step of its rows'),
    'wrong-step': ('dynearthsol.cxx', AFTER_MASSES, '        if (var.steps == 57) var.dt *= 0.9;\n' + AFTER_MASSES,
                   'Error: dt changed in step 51 to 59,'),
    # At the first frame, a step in which the run does not look for changes.
    'input': ('dynearthsol.cxx', AFTER_MASSES,
              '        if (var.steps == 93) (*var.coord)[0][0] += 1e-3;\n' + AFTER_MASSES,
              'Output: volume can be out of date, and a restart from this frame rebuilds it, at step 93: '
              'its input coord changed'),
    'remesh': ('remeshing.cxx', 'restore_stress_from_ref(param, var, surface_new, rs, var.stress, stressyy);', '',
               'The remesh did not carry stress'),
    'after-remesh': ('dynearthsol.cxx', REMESH_IF_NEEDED,
                     REMESH_IF_NEEDED + '            if (var.steps == 100) var.bottom_temperature += 1;\n',
                     'Error: bottom_temperature changed in step 100 to 186,'),
    'remesh-change': ('remeshing.cxx', '    check_remesh(param, var);\n', '    var.motion_dt = 0;\n    check_remesh(param, var);\n',
                      'Error: The remesh changes motion_dt,'),
}


def configuration():
    """A run with relief, a surface process, an isostasy adjustment, an inflow wall whose
    column a remesh restores, a remesh and frames between the mesh checks."""
    cfg = read_config(ROOT/'tests/functional/2d-ep-irregular.cfg')
    cfg['sim'].update(modelname='fresh', max_steps='200', output_step_interval='93',
                      has_output_during_remeshing='yes')
    cfg['mesh'].update(meshing_option='90', poly_filename=str(ROOT/'tests/functional/2d-ridge.poly'),
                       quality_check_step_interval='100', min_quality='0.99', remeshing_option='13')
    cfg['bc'].update(vbc_val_x0='1e-9')
    cfg['ic'].update(isostasy_adjustment_time_in_yr='1')
    cfg['control'].update(surface_process_option='1', surface_diffusivity='1e-3')
    return cfg


def build(folder, options, edit):
    """The executable of the sources with one edit, built in folder."""
    shutil.rmtree(folder, ignore_errors=True)
    folder.mkdir(parents=True)
    for pattern in COPIED:
        for source in ROOT.glob(pattern):
            shutil.copy2(source, folder)   # with its time, so that make keeps the objects
    for source in ROOT.iterdir():
        if source.name in BUILT_IN:
            shutil.copytree(source, folder/source.name)   # copies the times too
        elif source.is_dir() and source.name != '.git':
            (folder/source.name).symlink_to(source)
    if edit:
        name, old, new = edit
        text = (folder/name).read_text()
        assert text.count(old) == 1, f'{name} must hold this once: {old}'
        (folder/name).write_text(text.replace(old, new))
        (folder/name).with_suffix('.2d.o').unlink()   # a make that compares whole seconds could keep it
    with (folder/'make.log').open('w') as log:
        subprocess.run(['make', *options], cwd=folder, stdout=log, stderr=subprocess.STDOUT, check=True)
    return folder/'dynearthsol2d'


def check(output, options, name):
    edit, message = (CASES[name][:3], CASES[name][3]) if name in CASES else (None, None)
    folder = output/name
    exe = build(folder/'build', options, edit)
    run = run_des(exe, folder, 'fresh', configuration(), check=False)
    if run.returncode == 0:
        assert 'Remeshing finished' in run.stdout, f'{name}: the run has no remesh'
        cfg = configuration()
        cfg['sim'].update(modelname='again', is_restarting='yes', restarting_from_modelname='fresh',
                          restarting_from_frame='1')
        run = run_des(exe, folder, 'again', cfg, check=False)
    if message is None:
        assert run.returncode == 0, f'{name}: exit {run.returncode}\n{run.stdout[-500:]}'
        # The first step then resets the surface change of the last step before the frame.
        cfg['sim']['modelname'] = 'no-surface'
        cfg['control']['surface_process_option'] = '0'
        run = run_des(exe, folder, 'no-surface', cfg, check=False)
        assert run.returncode == 0, f'{name}: exit {run.returncode}\n{run.stdout[-500:]}'
    else:
        assert run.returncode == EXIT_INTERNAL_ASSERT and message in run.stdout, \
            f'{name}: exit {run.returncode}, expected "{message}"\n{run.stdout[-500:]}'
    shutil.rmtree(folder/'build')
    return f'{name}: ' + (message or 'the unbroken build runs and restarts')


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument('output', type=Path)
    parser.add_argument('--make', default='ndims=2 fieldcheck=1', help='the options of the 2D build (default: %(default)s)')
    parser.add_argument('--jobs', type=int, default=2, help='cases at a time (default: %(default)s)')
    args = parser.parse_args()
    output = args.output.resolve()
    with ThreadPoolExecutor(args.jobs) as pool:
        for line in pool.map(lambda name: check(output, args.make.split(), name), ['unbroken', *CASES]):
            print(line, flush=True)
    print('PASS')


if __name__ == '__main__':
    main()
