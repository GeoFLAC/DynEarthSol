#!/usr/bin/env python3
"""Run the functional tests of CI.

    run_tests.py 2|3 [--jobs N] [--only TEXT] [--list]

Needs dynearthsol2d or dynearthsol3d in the repository root, built with fieldcheck=1 as in CI. To
add a test, add a row to TESTS.
The rows start in the order of the table, --jobs at a time: put a long test near the top. A test
runs in tests/functional on one thread, and writes only to a temporary folder or to {out}, a path
of its own that does not exist yet. A test that needs more threads or other make variables is a
step in .github/workflows/functional-tests.yml.

A failure does not stop the other tests. Its output is printed, and the exit code is 1.
"""
import argparse
from concurrent.futures import ThreadPoolExecutor, as_completed
import os
from pathlib import Path
import shutil
import subprocess
import tempfile
import time

HERE = Path(__file__).resolve().parent

MASS = 'python3 hydromechanics/check_mass.py {exe} {out} --cases '
RESTART_2D = 'python3 restart_every_frame.py {exe} 2d-ep-irregular.cfg {out} --set sim.has_output_during_remeshing=yes '

# Dimensions, name, command. {exe} is the executable, {nd} the dimension, {two} is 2, or 1 with --jobs 1.
TESTS = [
    # One run, restarted from each frame, also those before and after a remesh; it also checks the
    # Python readers. The geotherm and thermal expansion make the remesh's bottom-temperature reset
    # change the masses, so the restart from the frame after a remesh fails if remesh() builds them
    # before that reset. min_quality = 0.99 remeshes at every quality check; a check interval equal
    # to output_step_interval puts one remesh at each averaged frame and keeps the restarts few. The
    # viscous law gives about 1e20-1e22 Pa s, inside the limits, so the resumed remesh's viscosity
    # reads the step's strain rate; it then fails if the frame holds only the averaged one.
    ('2', 'restart from every frame, with averaged output, viscosity, monitor points and a geotherm', RESTART_2D + '''
        --jobs {two} --set sim.is_outputting_averaged_fields=yes
        --set monitor.enabled=yes --set monitor.num_points=2 --set 'monitor.points_x=[30e3, 50e3]'
        --set 'monitor.points_z=[-2e3, -5e3]' --set monitor.remesh_output=both
        --set monitor.step_interval=500 --set monitor.output_stress=yes
        --set bc.mantle_temperature=1273 --set 'mat.alpha=[3e-5]'
        --set mat.rheology_type=elasto-visco-plastic --set mat.min_viscosity=1e18
        --set 'mat.visc_coefficient=[6e-20]' --set 'mat.visc_activation_energy=[0]'
        --set mesh.quality_check_step_interval=10000 --set mesh.min_quality=0.99'''),

    # Finite-density water and evolving pore properties, one row per case of check_mass.py.
    ('23', 'porosity-permeability laws', 'python3 hydromechanics/check_poroperm.py {exe} {out}'),
    *(('23', f'mass: {case}', MASS + case) for case in ('remap', 'heat')),
    ('2', 'mass: repeated-remap', MASS + 'repeated-remap'),
    ('23', 'recovery of the pores', 'python3 hydromechanics/check_recovery.py {exe} {out}'),
    *(('23', f'mass: {case}', MASS + case) for case in (
        'unsaturated-remap', 'long-substeps', 'pore-cycle', 'mass', 'surface', 'local-steps', 'biot-limit', 'opening-heat', 'opening',
        'unsaturated', 'relaxed-opening', 'unsaturated-flux')),
    ('2', 'coupled RSF shear heat and pore pressure',
     'python3 hydromechanics/check_heat_restart.py {exe} {out} --study --coupled'),
    ('2', 'hydraulic input', 'python3 hydromechanics/check_hydraulic_input.py {exe}'),
    ('23', 'mixed rock stiffness and flow',
     'python3 hydromechanics/check_mixed_hydraulics.py {exe} {out} --ndims {nd}'),
    ('23', 'reference fluid density', 'python3 hydromechanics/check_reference_density.py {exe} {out}'),

    # Duvaut-Lions leaves the stress above the yield limits for a time tau, and shear heating counts
    # that overstress work. A restart from every frame, frame 0 and the frames around each remesh
    # included, must continue bit-exactly.
    ('2', 'restart from every frame with Duvaut-Lions and shear heating', RESTART_2D + '''
        --jobs 1 --restarts-only
        --set mat.rheology_type=elasto-duvautlions --set 'mat.duvaut_lions_time=[1e10]'
        --set control.has_shear_heating=yes
        --set mesh.quality_check_step_interval=10000 --set mesh.min_quality=0.99'''),
    # High-pass damping keeps its mean velocity, rate and averaging time in each checkpoint and
    # interpolates the mean velocity through remeshing. A restart must continue bit-exactly.
    ('2', 'restart from every frame with high-pass damping', RESTART_2D + '''
        --jobs 1 --restarts-only
        --set control.has_highpass_damping=yes --set control.highpass_averaging_time=1e9
        --set mesh.quality_check_step_interval=10000 --set mesh.min_quality=0.99'''),
    # The ridge's diffusion moves the top at about 1e-7 m/s, 37-72 times the side walls' 1e-9 after
    # the halving in compute_dt, so compute_dt takes the surface speed. A restart from a frame at a
    # quality check runs that remesh's compute_dt before a surface step: the frame after the remesh
    # fails if the checkpoint lacks the surface speed.
    ('2', 'restart from every frame with a ridge that diffuses', RESTART_2D + '''
        --jobs 1 --restarts-only --set sim.max_steps=4000 --set sim.output_step_interval=1000
        --set mesh.meshing_option=90 --set mesh.poly_filename=2d-ridge.poly
        --set mesh.quality_check_step_interval=1000 --set mesh.min_quality=0.99
        --set control.surface_diffusivity=1e-3'''),
    # The fluid pressure and the porosity of compaction flow cross a restart and a remesh.
    *((nd, name, f'''python3 restart_every_frame.py {{exe}} {cfg} {{out}}
        --jobs 1 --restarts-only --set sim.has_output_during_remeshing=yes
        --set control.porosity_evolution_option=3 --set mat.rheology_type=maxwell
        --set ic.porosity_option=1 --set 'ic.porosity_by_mattype=[0.03]' --set ic.porosity_blob_amplitude=0.06
        --set ic.pore_pressure_option=3 --set mat.permeability_evolution_option=3
        --set 'mat.permeability_reference_porosity=[0.05]' --set 'mat.percolation_threshold=[0.02]'
        --set 'mat.compaction_viscosity_ratio=[1e3]'
        --set mesh.min_quality=0.99 --set bc.hbc_z1=2 --set bc.hbc_z0=3 --set bc.hbc_val_z0=-1e-12
        --set control.hydraulic_dt_multiplier=100''' + extra)
      for nd, name, cfg, extra in (
          ('2', 'restart from every frame of compaction flow', '2d-ep-irregular.cfg', '''
              --set sim.max_steps=20000 --set sim.output_step_interval=5000
              --set mesh.quality_check_step_interval=10000 --set mesh.is_restoring_bottom_every_step=yes'''),
          ('3', 'restart from every frame of compaction flow', '3d-evp-regular.cfg',
           ' --set mesh.quality_check_step_interval=200 --set mesh.resolution=10e3'),
          # The first steps on a wide top. Its nodes start in rows of equal x and then part, so a restart lists
          # them in another order, and the liquid balance is still small enough to show its last digits.
          ('3', 'restart from the first steps of compaction flow', '3d-evp-regular.cfg', '''
              --set mesh.quality_check_step_interval=100000 --set mesh.resolution=10e3
              --set mesh.ylength=60e3 --set sim.max_steps=40 --set sim.output_step_interval=10'''))),
    # The temperature dome from each frame, including both sides of a remesh. The marker, converter
    # and reader checks do not depend on the dimension: they run in 2D.
    ('3', 'restart from every frame', '''python3 restart_every_frame.py {exe} 3d-evp-regular.cfg {out}
        --jobs 1 --restarts-only --set sim.has_output_during_remeshing=yes'''),
    ('2', 'frame layout, the virtual columns in DES and 2vtk.py and the array groups',
     'python3 frame_layout.py {exe} 2d-ep-irregular.cfg {out}'),
    # The cfg, the defaults and the build block that each frame stores.
    ('23', 'records of each frame: cfg, defaults and build', 'python3 check_frame_cfg.py {exe} {out}'),
    ('2', 'frames at the end of a run and after a restart between mesh checks',
     'python3 run_end_frames.py {exe} 2d-ep-irregular.cfg {out}'),
    ('23', 'time step limits at restart', 'python3 check_restart_dt.py {exe} {out}'),
    ('2', 'explicit and GVS restart continuation', 'python3 check_remesh_restart.py {exe} {out}'),
    ('2', 'monitor CSV restart', 'python3 monitor_restart/run_monitor_restart.py --exe {exe} --threads 1'),

    ('23', 'material remapping', 'python3 check_material_remap.py {exe} {out} --ndims {nd} --hydraulic'),
    ('23', 'conservative temperature remapping', 'python3 check_temperature_remap.py {exe} {exe} {out} --ndims {nd}'),
    ('23', 'surface cosine decay', 'python3 check_surface_diffusivity.py {exe} {out}'),
    ('23', 'deposition', 'python3 check_material_surface.py {exe} {out} --ndims {nd}'),
    ('23', 'phase change', 'python3 check_material_phase_change.py {exe} {out} --ndims {nd}'),
    ('2', 'serpentinite above wet crust', 'python3 check_serpentinization.py {exe} {out}'),
    ('23', 'conservative scalar remapping', 'python3 check_plastic_strain_remap.py {exe} {exe} {out} --ndims {nd}'),
    *(('23', f'stress remapping: {case}', 'python3 check_stress_remap.py {exe} {exe} {out} --ndims {nd} --case ' + case)
      for case in ('yield-affine', 'fully-prescribed')),
    ('2', 'stress remapping: startup-boundary',
     'python3 check_stress_remap.py {exe} {exe} {out} --ndims 2 --case startup-boundary'),
    ('3', 'stress remapping: hinge modes',
     'python3 check_stress_remap.py {exe} {exe} {out} --ndims 3 --case all-free --resolution .26'),
    ('2', 'linear Biot content through remeshing', 'python3 hydromechanics/check_fluid_remap.py {exe} {out}'),
    ('2', 'exact simplex overlap moments', 'python3 hydromechanics/check_overlap.py {out}'),

    ('23', 'hydraulic subcycling', 'python3 hydromechanics/check_hydraulic_multirate.py {exe} {out} {nd}'),
    ('23', 'Darcy flux output', 'python3 hydromechanics/check_darcy_flux.py {exe}'),

    ('23', 'start, permeability and remesh of compaction flow',
     'python3 check_compaction_flow.py {exe} {out} --ndims {nd}'),
    ('23', 'flow and liquid balance of compaction flow',
     'python3 check_compaction_transport.py {exe} {out} --ndims {nd}'),
    ('23', 'compaction and its exact solutions',
     'python3 check_compaction_mechanics.py {exe} {out} --ndims {nd}'),

    ('2', 'RSF ATS benchmark subset', 'bash 2d-rsf-ats.sh'),
    ('2', 'restart in an earthquake', 'python3 check_earthquake_restart.py {exe} {out}'),
    # The remeshes leave many elements with too few markers. Where an element holds two materials, that
    # of the new marker is drawn.
    ('2', 'restart with new markers of a random material', RESTART_2D + '''
        --jobs {two} --restarts-only --set sim.max_steps=300 --set sim.output_step_interval=93
        --set mesh.quality_check_step_interval=100 --set mesh.min_quality=0.99
        --set mat.num_materials=2 --set ic.mattype_option=1 --set markers.replenishment_option=1
        --set markers.markers_per_element=4 --set markers.min_num_markers_in_element=6'''),
    ('2', 'prescribed-slip surface displacement', 'python3 check_slip_surface.py {exe} {out}'),
    # The Duvaut-Lions update against the Laghost simple-shear recursion, six relaxation times.
    ('2', 'Duvaut-Lions simple shear against Laghost',
     'python3 ../../benchmarks/duvaut_lions_simple_shear/run_benchmark.py --exe {exe} --workdir {out}'),
    ('3', 'Mohr-Coulomb material returns, 2D and 3D', '''make -C ../residual-assembly-test check ndims=2 backend=omp &&
        make -C ../residual-assembly-test check ndims=3 backend=omp'''),
    ('3', 'seismic moment from plastic strain, 2D and 3D', '''make -C ../earthquake-moment-test ndims=2 check &&
        make -C ../earthquake-moment-test ndims=3 check'''),
    ('2', 'elastic plane-strain stress update', 'python3 plane_strain_elastic/run_plane_strain_elastic.py {exe}'),
    ('2', 'viscous, Maxwell and EVP plane-strain stress update',
     'python3 plane_strain_elastic/run_plane_strain_viscous.py {exe}'),
    ('2', 'plane-strain phase changes read the mean of the three normal stresses',
     'python3 plane_strain_elastic/run_plane_strain_phase_pressure.py {exe}'),
    ('23', 'dynamic step capped by the stiffest P-wave',
     'python3 check_dynamic_dt_cap.py {exe} {out} --ndims {nd}'),
    ('2', 'stress of surface elements follows their volume change and growth',
     'python3 surface_volume/check_surface_volume.py {exe}'),
    ('2', 'markers after a restart with another mesh check interval',
     'python3 surface_volume/check_restart_markers.py {exe} {out}'),
    ('2', 'sediment in the basins of random surfaces',
     'python3 surface_volume/check_basin_filling.py {exe} {out}'),
    ('23', "markers under a surface process of the user's own", 'python3 surface_volume/check_own_process.py --ndims {nd}'),
    ('23', 'exact flow through a restored Winkler bottom',
     'python3 bottom_restore/check_bottom_restore.py {exe} {out} --ndims {nd}'),
    ('2', 'homogeneous initial stress', 'python3 initial_stress/check_initial_stress.py --exe {exe}'),
    ('23', 'reference pressure and initial stress under relief and water loading',
     'python3 initial_stress/check_topo_ref_pressure.py --exe {exe} --ndims {nd}'),
    ('23', 'slant-boundary conditions alone and at corners over several steps',
     'python3 bc/check_slant_corners.py {exe} --ndims {nd} --workdir {out}'),
    ('2', 'the same bits with any number of threads', 'python3 check_thread_count.py {exe} {out}'),
    ('2', 'external temperature input', 'python3 external_temperature/check_external_temperature.py --exe {exe}'),
    ('3', 'external temperature input', 'python3 external_temperature/check_external_temperature.py --exe3d {exe}'),
    ('2', 'runs that a signal or the wall time stops',
     'python3 check_early_stop.py {exe} {out} --jobs {two}'),
    ('2', 'files of failed, killed and finished runs', 'python3 check_run_files.py {exe} {out}'),
    ('2', 'compare.py refuses NaN and Inf in both runs', 'python3 check_compare_nan.py {exe} {out}'),
    ('2', 'what inspect_run.py says about a run', 'python3 check_inspect_run.py {exe} {out}'),
    ('2', 'bad config files are rejected', 'python3 bad_input/check_bad_input.py --exe {exe}'),
    ('3', 'bad mesh settings are rejected', 'python3 bad_input/check_bad_input.py --only-3d --exe3d {exe}'),
    ('2', 'a build without gwb refuses option 936', 'python3 gwb/check_gwb.py --exe {exe} --unsupported gwb/gwb-2d.cfg'),
]


def run(command):
    start = time.time()
    # A few tests set more threads. With more of them than cores, threads that spin while they wait keep the others from
    # a core: on 4 cores beside 3 other tests a step took 0.3 s instead of 0.1 ms. Passive ones sleep.
    env = dict(os.environ, OMP_NUM_THREADS='1', OPENBLAS_NUM_THREADS='1', OMP_WAIT_POLICY='passive')
    done = subprocess.run(['bash', '-c', command], cwd=HERE, env=env, text=True, errors='replace',
                          stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
    return done.returncode, done.stdout, time.time() - start


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument('ndims', choices=('2', '3'))
    parser.add_argument('--jobs', type=int, default=1, help='Tests that run at a time (default: 1)')
    parser.add_argument('--only', default='', metavar='TEXT', help='Only the tests with TEXT in their name')
    parser.add_argument('--list', action='store_true', help='Print the names, run nothing')
    args = parser.parse_args()

    tests = [(name, command) for dims, name, command in TESTS if args.ndims in dims and args.only in name]
    assert tests, f'No {args.ndims}D test has "{args.only}" in its name'
    if args.list:
        print('\n'.join(name for name, _ in tests))
        return 0
    exe = HERE.parents[1] / f'dynearthsol{args.ndims}d'
    assert exe.is_file(), f'{exe} does not exist: build it with make ndims={args.ndims} fieldcheck=1'

    work = Path(tempfile.mkdtemp(prefix='des-tests-'))
    start, failed = time.time(), []
    with ThreadPoolExecutor(args.jobs) as pool:
        runs = {pool.submit(run, ' '.join(command.split()).format(
                    exe=exe, nd=args.ndims, out=work / str(i), two=min(2, args.jobs))): name
                for i, (name, command) in enumerate(tests)}
        for future in as_completed(runs):
            code, output, seconds = future.result()
            print(f'{"FAIL" if code else "PASS"} {seconds:6.1f} s  {runs[future]}', flush=True)
            if code:
                failed.append(runs[future])
                print(f'{output}\n-- exit code {code}: {runs[future]}', flush=True)
    print(f'{len(tests) - len(failed)} of {len(tests)} tests passed in {time.time() - start:.0f} s')
    if failed:
        print('Failed, output above and files in', work, *failed, sep='\n  ')
        return 1
    shutil.rmtree(work)
    return 0


if __name__ == '__main__':
    raise SystemExit(main())
