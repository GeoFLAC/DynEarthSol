#!/usr/bin/env python3
"""Check bc.has_winkler_bottom_restore against the exact flow of a box in pure shear.

    check_bottom_restore.py EXE OUT --ndims 2|3

The side walls of the box of box.cfg move apart, so rock enters through the bottom, or together, so
rock leaves. Its plastic strain is 1 everywhere at the start. A restore that inverts an element must
stop the run. In 2D also: the walls turn around between two mesh checks, and a run is restarted
there, with the same mesh check interval and with one that puts a mesh check on the restarted step.
"""
import argparse
from pathlib import Path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
from des_test_utils import (  # noqa: E402
    checkpoint_arrays, facet_areas, fields, physical_differences, read_config, run_des, simplex_gradients, simplex_volumes)

LENGTH, WIDTH, DEPTH, SPEED = 40e3, 10e3, 20e3, 1e-9
PLACE = 50.     # m; a marker or a bottom node this close to its exact place is there


def config(name, dim, **changes):
    cfg = read_config(HERE/'box.cfg')
    cfg['sim']['modelname'] = name
    if dim == 3:
        cfg['mesh']['resolution'] = '4e3'
        cfg['sim'].update(max_steps='6000', output_step_interval='3000')
    for key, value in changes.items():
        section, option = key.split('__')
        cfg[section][option] = str(value)
    return cfg


def frame(out, name, number, dim):
    data = checkpoint_arrays(out/f'{name}.save.{number:06d}', (
        'coordinate', 'connectivity', 'coord0', 'velocity averaged', 'strain-rate averaged', 'plastic strain',
        'dhacc', 'markerset.id', 'markerset.elem', 'markerset.genesis', 'markerset.coord'))
    for key in ('coordinate', 'coord0', 'velocity averaged', 'markerset.coord'):
        data[key] = data[key].reshape(-1, dim)
    data['connectivity'] = data['connectivity'].reshape(-1, dim+1)
    data['strain-rate averaged'] = data['strain-rate averaged'].reshape(len(data['connectivity']), -1)
    x = data['coordinate']
    data['bottom'] = np.abs(x[:, -1]+DEPTH) < 1
    data['volume'] = simplex_volumes(x, data['connectivity'])
    return data


def check_flow(exe, out, dim, name, speed):
    run_des(exe, out, name, config(name, dim, bc__vbc_val_x0=-speed, bc__vbc_val_x1=speed))
    cfg = config(name, dim)
    first = frame(out, name, 0, dim)
    last = frame(out, name, int(cfg['sim']['max_steps'])//int(cfg['sim']['output_step_interval']), dim)
    x, bottom = last['coordinate'], last['bottom']
    length = np.ptp(x[:, 0])
    stretch = length/LENGTH
    rate = 2*speed/length

    assert bottom.sum() > dim and np.all(x[bottom, -1] == -DEPTH)
    assert last['dhacc'].any() == False     # the last step is a mesh check
    # The averages hold the flow, and nothing of the restore. After a remesh the box bobs a little on
    # its foundation, so the velocity is that against the top.
    upward = last['velocity averaged'][:, -1]
    flow = upward[bottom]-upward[x[:, -1] > -DEPTH/50].mean()
    assert np.allclose(flow, rate*DEPTH, rtol=.03, atol=0), (flow.min(), flow.max(), rate*DEPTH)
    strain_rate = last['strain-rate averaged'][:, dim-1]
    assert np.allclose(strain_rate, -rate, rtol=.03, atol=0), (strain_rate.min(), strain_rate.max(), -rate)
    # The rock at the bottom came from there. Rock that enters keeps the height it entered with in
    # coord0, so it lacks the strain that the rock below the box would have had.
    height = -DEPTH*(np.log(stretch) if speed > 0 else stretch-1)
    assert np.allclose(last['coord0'][bottom, -1]+DEPTH, height, rtol=0, atol=PLACE), \
        (last['coord0'][bottom, -1]+DEPTH, height)

    # Each marker moves with the rock; those that pass the bottom are gone.
    start = dict(zip(first['markerset.id'], first['markerset.coord'][:, -1]/stretch))
    old = last['markerset.genesis'] == 0
    end = dict(zip(last['markerset.id'][old], last['markerset.coord'][old, -1]))
    moved = max(abs(z-start[i]) for i, z in end.items())
    assert moved < PLACE, moved
    wrong = [z for i, z in start.items() if (i in end) != (z > -DEPTH) and abs(z+DEPTH) > PLACE]
    assert len(wrong) < 1e-3*len(start), wrong      # a remesh in 3D loses a few
    # The rock that entered has the marker density of the element at its facet, and no plastic strain.
    # Genesis 1 is also that of the few markers with which a remesh refills an element.
    height = last['markerset.coord'][last['markerset.genesis'] == 1, -1]
    layer = height[height < -DEPTH/stretch+PLACE]
    conn = first['connectivity']
    cell = np.flatnonzero(first['bottom'][conn].sum(axis=1) == dim)
    area = facet_areas(first['coordinate'][[row[first['bottom'][row]] for row in conn[cell]]])
    density = np.bincount(first['markerset.elem'], minlength=len(conn))[cell]/first['volume'][cell]
    expected = np.average(density, weights=area)*first['volume'].sum()*max(stretch-1, 0)
    assert abs(len(layer)-expected) <= .1*expected and len(height)-len(layer) < 1e-3*len(start), \
        (len(height), len(layer), expected)
    plastic = [(f['plastic strain']*f['volume']).sum() for f in (first, last)]
    assert np.isclose(plastic[1], plastic[0]*min(1, stretch), rtol=.02), plastic
    print(f'{dim}D {name}: length x {stretch:.3f}, markers {len(start)} -> {len(end)} + {len(layer)} '
          f'(exact {sum(z > -DEPTH for z in start.values())} + {expected:.0f}), moved by up to {moved:.0f} m')


def inflow_markers(a, b, dim):
    """The new markers of frame B, and how many the rock that entered since A has at the density of its elements."""
    x, conn = a['coordinate'].reshape(-1, dim), a['connectivity'].reshape(-1, dim+1)
    bottom = b['coordinate'].reshape(-1, dim)[:, -1] == -DEPTH
    rise = DEPTH+x[:, -1]
    facet = [(e, row[bottom[row]]) for e, row in enumerate(conn) if bottom[row].sum() == dim]
    area = facet_areas(x[[nodes for _, nodes in facet]])
    density = np.bincount(a['markerset.elem'], minlength=len(conn))/simplex_volumes(x, conn)
    expected = sum(density[e]*A*max(rise[nodes].mean(), 0) for (e, nodes), A in zip(facet, area))
    return (b['markerset.genesis'] == 1).sum(), expected


def check_one_move(exe, out, dim, name, speed):
    """The restore starts from a bottom that is off its plane: one step, a mesh check, makes the whole move.

    With the walls moving apart, the bottom is insulated and the wall at x0 is cold. With the walls moving
    together, nothing sets the temperature of the bottom, and no heat is conducted.
    """
    steps, cold, enters = 8000 if dim == 2 else 4000, 273., speed > 0
    heat = dict(control__has_thermal_diffusion='yes', bc__tbc_x0='1', bc__tbc_val_x0=cold) if enters else \
        dict(ic__temperature_option='5')
    cfg = config(name, dim, sim__is_outputting_averaged_fields='no', sim__max_steps=steps, sim__output_step_interval=steps,
                 bc__has_winkler_bottom_restore='no', bc__vbc_val_x0=-speed, bc__vbc_val_x1=speed,
                 bc__surface_temperature=cold, mesh__quality_check_step_interval=steps+1, mesh__min_quality='.2',
                 mesh__max_boundary_distortion='1', **heat)
    if dim == 2:
        cfg['markers']['markers_per_element'] = '1000'
    plane_strain = ('stressyy',) if dim == 2 else ()
    if plane_strain:
        cfg['mat']['is_plane_strain'] = 'yes'
    run_des(exe, out, name, cfg)
    cfg['sim'].update(modelname=name+'-on', is_restarting='yes', restarting_from_modelname=name,
                      restarting_from_frame='1', max_steps=str(steps+1), output_step_interval='1')
    cfg['bc']['has_winkler_bottom_restore'] = 'yes'
    run_des(exe, out, name+'-on', cfg)
    names = ('coordinate', 'connectivity', 'coord0', 'stress', 'plastic strain', 'temperature', 'dhacc',
             'markerset.elem', 'markerset.genesis')+plane_strain
    a, b = (checkpoint_arrays(out/f'{n}.save.{k:06d}', names) for n, k in ((name, 1), (name+'-on', 2)))
    conn = b['connectivity'].reshape(-1, dim+1)
    assert np.array_equal(a['connectivity'], b['connectivity']) and not b['dhacc'].any()
    x0, x1, ref0, ref1 = (d[key].reshape(-1, dim) for key in ('coordinate', 'coord0') for d in (a, b))
    stress0, stress1 = (d['stress'].reshape(len(conn), -1) for d in (a, b))
    bottom = x1[:, -1] == -DEPTH
    move = np.where(bottom, x1[:, -1]-x0[:, -1], 0)
    assert bottom.sum() > dim and np.all(move[bottom]*speed < 0) and abs(move[bottom]).min() > 100, move[bottom]

    # The pressure of the rock at the new centroid, by its weight; the deviatoric stress stays.
    lift = 3000*10*move[conn].mean(axis=1)
    change = stress1-stress0
    assert np.allclose(change[:, :dim], lift[:, None], rtol=0, atol=.01*abs(lift).max()), abs(change[:, :dim]-lift[:, None]).max()
    assert np.allclose(change[:, dim:], 0, rtol=0, atol=.01*abs(lift).max())
    if plane_strain:
        assert np.allclose(b['stressyy']-a['stressyy'], lift, rtol=0, atol=.01*abs(lift).max())
    volume = simplex_volumes(x0, conn)
    growth = simplex_volumes(x1, conn)/volume
    assert np.allclose(b['plastic strain'], a['plastic strain']/np.maximum(growth, 1), rtol=1e-3, atol=0)

    # In pure shear the height that the rock came from is linear in its height: that of the rock now
    # at the plane, or that of the node, moved with it. So is the temperature that starts linear.
    def at_plane(values):
        return np.polyval(np.polyfit(x0[:, -1], values, 1), -DEPTH)
    reference = ref0[bottom, -1]+move[bottom] if enters else at_plane(ref0[:, -1])
    assert np.allclose(ref1[bottom, -1], reference, rtol=0, atol=2), abs(ref1[bottom, -1]-reference).max()
    before, after = a['temperature'][bottom], b['temperature'][bottom]
    if enters:
        # The bottom has cooled, and goes back to its highest initial temperature, but for the cold wall.
        initial = checkpoint_arrays(out/f'{name}.save.000000', ('coordinate', 'temperature'))
        basal = initial['temperature'][initial['coordinate'].reshape(-1, dim)[:, -1] == -DEPTH].max()
        wall = x1[bottom, 0] == x1[:, 0].min()
        assert wall.any() and np.all(after[wall] == cold), after[wall]
        assert np.all(before[~wall] < basal) and np.all(after[~wall] == basal), (before, after, basal)
    else:
        rock = at_plane(a['temperature'])
        assert np.all(before-rock > 10) and np.allclose(after, rock, rtol=0, atol=1), (before, after, rock)

    added, expected = inflow_markers(a, b, dim)
    print(f'{dim}D {name}: a move of {move[bottom].mean():.0f} m, pressure by up to {abs(lift).max()/1e6:.2f} MPa, '
          f'growth {growth.min():.3f} to {growth.max():.3f}, {added} new markers (exact {expected:.0f})')
    assert abs(added-expected) <= .03*expected


def check_few_markers(exe, out, dim):
    """The markers that refill an element do not add to the rock that enters.

    One step moves the bottom by about 2 km, and leaves some elements with few markers. The rock that enters
    gets the same markers whatever the minimum of an element is.
    """
    steps = 7000
    cfg = config('few', dim, sim__is_outputting_averaged_fields='no', sim__max_steps=steps, sim__output_step_interval=steps,
                 bc__has_winkler_bottom_restore='no', bc__vbc_val_x0=-4*SPEED, bc__vbc_val_x1=4*SPEED,
                 mesh__quality_check_step_interval=steps+1, mesh__min_quality='.2', mesh__max_boundary_distortion='1.5',
                 markers__markers_per_element='4')
    run_des(exe, out, 'few', cfg)
    cfg['bc']['has_winkler_bottom_restore'] = 'yes'
    names = ('coordinate', 'connectivity', 'markerset.elem', 'markerset.genesis')
    before = checkpoint_arrays(out/'few.save.000001', names)
    entered = {}
    for minimum in (1, 4):
        name = f'few-{minimum}'
        cfg['sim'].update(modelname=name, is_restarting='yes', restarting_from_modelname='few',
                          restarting_from_frame='1', max_steps=str(steps+1), output_step_interval='1')
        cfg['markers']['min_num_markers_in_element'] = str(minimum)
        run_des(exe, out, name, cfg)
        after = checkpoint_arrays(out/f'{name}.save.000002', names)
        entered[minimum], expected = inflow_markers(before, after, dim)
        fewest = np.bincount(after['markerset.elem'], minlength=len(after['connectivity'])//(dim+1)).min()
        refilled = (after['markerset.genesis'] == 3).sum()
        print(f'{dim}D at least {minimum} markers: {entered[minimum]} new markers (about {expected:.0f}), {refilled} to refill')
        assert fewest >= minimum, fewest
    assert refilled > 0 and entered[1] == entered[4], entered


def check_turn(exe, out):
    """In and out again before the mesh check: the elements see both, the markers the net move."""
    steps = 10000
    cfg = config('turn', 2, sim__max_steps=steps, sim__output_step_interval=steps, sim__info_display_step_interval=steps,
                 mesh__quality_check_step_interval=steps, control__fixed_dt=8e7)
    half = steps/2*8e7
    year = 365.2422*86400
    for wall in ('x0', 'x1'):
        cfg['bc'].update({f'num_vbc_period_{wall}': '2', f'vbc_period_{wall}_time_in_yr': f'[{half/year}, {half/year}]',
                          f'vbc_period_{wall}_ratio': '[1, -1]'})
    run_des(exe, out, 'turn', cfg)
    first, last = frame(out, 'turn', 0, 2), frame(out, 'turn', 1, 2)
    x, conn = last['coordinate'], last['connectivity']
    assert np.isclose(np.ptp(x[:, 0]), LENGTH, rtol=1e-3), np.ptp(x[:, 0])
    assert np.all(x[last['bottom'], -1] == -DEPTH)
    rise = DEPTH*np.log(1+2*SPEED*half/LENGTH)
    height = simplex_gradients(x, conn)[:, :, -1]*last['bottom'][conn]      # d(growth)/d(rise)
    expected = np.exp(height.sum(axis=1)*rise)
    print(f'2D turn: {rise:.0f} m of rock in and out, plastic strain {last["plastic strain"].min():.3f} '
          f'(exact {expected.min():.3f}), markers {len(first["markerset.id"])} -> {len(last["markerset.id"])}')
    assert expected.min() < .9 and np.allclose(last['plastic strain'], expected, rtol=0, atol=.02)
    kept = np.isin(first['markerset.id'], last['markerset.id']).sum()
    assert kept > .99*len(first['markerset.id']), kept


def check_restart(exe, out):
    """A restart from a frame between two mesh checks gives the bytes of the run without it."""
    def cfg(name):
        return config(name, 2, sim__is_outputting_averaged_fields='no', sim__max_steps=5000,
                      sim__output_step_interval=1500, mesh__min_quality=.75)
    run_des(exe, out, 'whole', cfg('whole'))
    pending = frame_dhacc(out/'whole.save.000001')
    assert pending < -1, pending
    resumed = cfg('resumed')
    resumed['sim'].update(is_restarting='yes', restarting_from_modelname='whole', restarting_from_frame='1')
    log = run_des(exe, out, 'resumed', resumed).stdout
    for number in (2, 3):
        different = physical_differences(*(fields(out/f'{n}.save.{number:06d}') for n in ('whole', 'resumed')))
        assert not different, different
    print(f'2D restart with {-pending:.1f} m pending: the same bytes, {log.count("Remeshing starts")} remeshes')

    resumed['bc']['has_winkler_bottom_restore'] = 'no'
    run = run_des(exe, out, 'resumed', resumed, check=False)
    assert run.returncode == 22 and 'have not followed the restored bottom' in run.stdout, run.returncode


def check_restart_remesh(exe, out):
    """The restarted step is a mesh check that remeshes: the markers follow the pending moves first.

    Sediment falls on the top meanwhile. Its weight sinks the box by its thickness, about 20 m.
    """
    cfg = config('early', 2, sim__is_outputting_averaged_fields='no', sim__max_steps=3000,
                 sim__output_step_interval=3000, mesh__quality_check_step_interval=5000,
                 control__surface_process_option='102', control__surface_diffusivity='0', control__surf_base_level='1e7',
                 control__hemipelagic_sedimentation_rate='0', control__pelagic_sedimentation_rate='5e-11')
    run_des(exe, out, 'early', cfg)
    pending = -frame_dhacc(out/'early.save.000001')
    assert pending > 2*PLACE, pending
    cfg['sim'].update(modelname='late', is_restarting='yes', restarting_from_modelname='early',
                      restarting_from_frame='1', max_steps='6000')
    cfg['mesh'].update(quality_check_step_interval='3000', min_quality='.99')
    log = run_des(exe, out, 'late', cfg).stdout
    assert 'step 3000,' in log and 'New mesh' in log
    first, last = (checkpoint_arrays(out/f, ('coordinate', 'markerset.id', 'markerset.coord', 'markerset.genesis'))
                   for f in ('early.save.000000', 'late.save.000002'))
    stretch = np.ptp(last['coordinate'].reshape(-1, 2)[:, 0])/LENGTH
    start = dict(zip(first['markerset.id'], first['markerset.coord'].reshape(-1, 2)[:, 1]/stretch))
    height, genesis = last['markerset.coord'].reshape(-1, 2)[:, 1], last['markerset.genesis']
    end = dict(zip(last['markerset.id'][genesis == 0], height[genesis == 0]))
    moved = max(abs(z-start[i]) for i, z in end.items())
    print(f'2D restart at a mesh check with {pending:.0f} m pending: markers moved by up to {moved:.0f} m, '
          f'{len(start)} -> {len(end)} + {(genesis == 1).sum()} + {(genesis == 2).sum()} in sediment')
    assert moved < PLACE and len(end) == len(start), (moved, len(start), len(end))
    assert (genesis == 2).sum() > 5 and height[genesis == 2].min() > -PLACE, height[genesis == 2]


def check_inverted(exe, out, dim):
    """A restart whose first step inverts elements stops there, before a frame holds them.

    The bottom of the frame that it restarts from is more than one element below its plane.
    """
    cfg = config('far', dim, sim__is_outputting_averaged_fields='no', sim__max_steps=3003, sim__output_step_interval=3003,
                 mesh__quality_check_step_interval=100000, bc__has_winkler_bottom_restore='no',
                 bc__vbc_val_x0=20*SPEED, bc__vbc_val_x1=-20*SPEED)
    run_des(exe, out, 'far', cfg)
    cfg['sim'].update(modelname='far-restored', is_restarting='yes', restarting_from_modelname='far',
                      restarting_from_frame='1', max_steps='3004', output_step_interval='1')
    cfg['bc']['has_winkler_bottom_restore'] = 'yes'
    run = run_des(exe, out, 'far-restored', cfg, check=False)
    assert run.returncode == 42 and 'is inverted' in run.stdout, run.returncode
    assert not (out/'far-restored.save.000002.vtkhdf').exists()
    print(f'{dim}D restore of a far bottom: stops in the first step')


def frame_dhacc(path):
    return checkpoint_arrays(path, ('dhacc',))['dhacc'].min()


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument('exe', type=Path)
    parser.add_argument('out', type=Path)
    parser.add_argument('--ndims', type=int, choices=(2, 3), required=True)
    args = parser.parse_args()
    args.out.mkdir(parents=True, exist_ok=False)
    exe, out = args.exe.resolve(), args.out.resolve()
    check_one_move(exe, out, args.ndims, 'move-up', SPEED)
    check_one_move(exe, out, args.ndims, 'move-down', -SPEED)
    check_flow(exe, out, args.ndims, 'apart', SPEED)
    check_flow(exe, out, args.ndims, 'together', -SPEED)
    check_few_markers(exe, out, args.ndims)
    check_inverted(exe, out, args.ndims)
    if args.ndims == 2:
        check_turn(exe, out)
        check_restart(exe, out)
        check_restart_remesh(exe, out)
