#!/usr/bin/env python3
"""Check mesh.is_restoring_bottom_every_step against the exact flow of a box in pure shear.

    check_bottom_restore.py EXE OUT --ndims 2|3

The side walls of the box of box.cfg move apart, so rock enters through the bottom, or together, so
rock leaves, or turn around between two mesh checks. Its plastic strain is 1 everywhere at the start. A
restore that inverts an element must stop the run. In 2D also: a run is restarted between two mesh
checks, with the same mesh check interval and with one that puts a mesh check on the restarted step.
"""
import argparse
import copy
from pathlib import Path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
from des_test_utils import (  # noqa: E402
    checkpoint_arrays, edit_checkpoint, facet_areas, fields, physical_differences, read_config, run_des, simplex_gradients, simplex_volumes)

LENGTH, WIDTH, DEPTH, SPEED = 40e3, 10e3, 20e3, 1e-9
PLACE = 50.     # m; a marker or a bottom node this close to its exact place is there


def config(name, dim, **changes):
    cfg = read_config(HERE/'box.cfg')
    cfg['sim'].update(modelname=name, has_derived_fields='yes', derived_fields='[volume-drift]')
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
        'stress', 'volume drift', 'dhacc', 'bottom inflow', 'markerset.id', 'markerset.elem', 'markerset.genesis',
        'markerset.mattype', 'markerset.coord'))
    for key in ('coordinate', 'coord0', 'velocity averaged', 'markerset.coord'):
        data[key] = data[key].reshape(-1, dim)
    data['connectivity'] = data['connectivity'].reshape(-1, dim+1)
    data['strain-rate averaged'] = data['strain-rate averaged'].reshape(len(data['connectivity']), -1)
    x = data['coordinate']
    data['bottom'] = np.abs(x[:, -1]+DEPTH) < 1
    data['volume'] = simplex_volumes(x, data['connectivity'])
    return data


def check_deviator(data, dim, speed):
    """The deviatoric stress of the pure shear, 2 eta times the strain rate, holds in every element."""
    stress = data['stress'].reshape(len(data['connectivity']), -1)
    deviator = 4*1e20*2*speed/np.ptp(data['coordinate'][:, 0])
    found = stress[:, 0]-stress[:, dim-1]
    assert np.allclose(found, deviator, rtol=.03, atol=0), (found.min(), found.max(), deviator)


def bottom_markers(data, dim):
    """The markers of the whole box at the density of the elements at the bottom."""
    conn = data['connectivity']
    cell = np.flatnonzero(data['bottom'][conn].sum(axis=1) == dim)
    area = facet_areas(data['coordinate'][[row[data['bottom'][row]] for row in conn[cell]]])
    density = np.bincount(data['markerset.elem'], minlength=len(conn))[cell]/data['volume'][cell]
    return np.average(density, weights=area)*data['volume'].sum()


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
    assert not last['dhacc'].any() and not last['bottom inflow'].any()  # the last step is a mesh check
    # The averages hold the flow, and nothing of the restore. After a remesh the box bobs a little on
    # its foundation, so the velocity is that against the top.
    upward = last['velocity averaged'][:, -1]
    flow = upward[bottom]-upward[x[:, -1] > -DEPTH/50].mean()
    assert np.allclose(flow, rate*DEPTH, rtol=.03, atol=0), (flow.min(), flow.max(), rate*DEPTH)
    strain_rate = last['strain-rate averaged'][:, dim-1]
    assert np.allclose(strain_rate, -rate, rtol=.03, atol=0), (strain_rate.min(), strain_rate.max(), -rate)
    check_deviator(last, dim, speed)
    # All elements deform alike, and the move of the bottom is none of the rock.
    assert abs(last['volume drift']).max() < 1e-4, abs(last['volume drift']).max()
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
    expected = bottom_markers(first, dim)*max(stretch-1, 0)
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
                 mesh__is_restoring_bottom_every_step='no', bc__vbc_val_x0=-speed, bc__vbc_val_x1=speed,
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
    cfg['mesh']['is_restoring_bottom_every_step'] = 'yes'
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
                 mesh__is_restoring_bottom_every_step='no', bc__vbc_val_x0=-4*SPEED, bc__vbc_val_x1=4*SPEED,
                 mesh__quality_check_step_interval=steps+1, mesh__min_quality='.2', mesh__max_boundary_distortion='1.5',
                 markers__markers_per_element='4')
    run_des(exe, out, 'few', cfg)
    cfg['mesh']['is_restoring_bottom_every_step'] = 'yes'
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


def check_turn(exe, out, dim, name, first_speed):
    """The walls turn around halfway to the only mesh check: rock enters and leaves again, or leaves and other
    rock enters. The lowest 200 m are of a second material with the same properties."""
    steps, dt = 10000, 8e7
    cfg = config(name, dim, sim__max_steps=steps, sim__output_step_interval=steps, sim__info_display_step_interval=steps,
                 mesh__quality_check_step_interval=steps, control__fixed_dt=dt, ic__mattype_option='1',
                 ic__num_mattype_layers='2', ic__layer_mattypes='[0, 1]', ic__mattype_layer_depths='[0.99]',
                 mat__num_materials='2')
    turn_around(cfg, steps*dt, first_speed)
    run_des(exe, out, name, cfg)
    first, last = frame(out, name, 0, dim), frame(out, name, 1, dim)
    x, conn = last['coordinate'], last['connectivity']
    assert np.isclose(np.ptp(x[:, 0]), LENGTH, rtol=1e-3), np.ptp(x[:, 0])
    assert np.all(x[last['bottom'], -1] == -DEPTH)
    check_deviator(last, dim, -first_speed)
    turn = 1+first_speed*steps*dt/LENGTH    # the stretch halfway
    # Each element saw the rock that entered, first or last.
    height = simplex_gradients(x, conn)[:, :, -1]*last['bottom'][conn]      # d(growth)/d(rise)
    expected = np.exp(height.sum(axis=1)*DEPTH*abs(np.log(turn)))
    assert expected.min() < .9 and np.allclose(last['plastic strain'], expected, rtol=0, atol=.02)
    # The rock that left is gone, and what entered last is new, though the net move is zero.
    plane = -DEPTH*min(turn, 1)
    start = first['markerset.coord'][:, -1]
    kept = np.isin(first['markerset.id'], last['markerset.id'])
    new = last['markerset.genesis'] == 1
    entered = bottom_markers(first, dim)*(1-min(turn, 1))
    second = first['markerset.mattype'] == 1
    print(f'{dim}D {name}: {DEPTH*abs(turn-1):.0f} m of rock, plastic strain {last["plastic strain"].min():.3f} (exact '
          f'{expected.min():.3f}), markers {len(start)} -> {kept.sum()} + {new.sum()} (exact {(start > plane).sum()} + '
          f'{entered:.0f}), {(kept & second).sum()} of {second.sum()} in the lowest layer')
    wrong = kept != (start > plane)
    assert not np.any(wrong & (abs(start-plane) > PLACE)), start[wrong]
    assert abs(new.sum()-entered) <= .05*entered+1e-3*len(start), (new.sum(), entered)
    assert (last['markerset.mattype'] == 1).sum() == (kept & second).sum()


def check_mixed_elements(exe, out, dim):
    """New markers take the main material by volume of the element at their facet.

    A conservative remap leaves elements whose marker counts give another one. The lowest 700 m are of a second
    material with the same properties.
    """
    cfg = config('mixed', dim, sim__is_outputting_averaged_fields='no', sim__has_output_during_remeshing='yes',
                 sim__max_steps=2, sim__output_step_interval=1, mesh__quality_check_step_interval=1, mesh__min_quality='.99',
                 mesh__conservative_material_remap='yes', control__fixed_dt='8e7', markers__markers_per_element='8',
                 ic__mattype_option='1', ic__num_mattype_layers='2', ic__layer_mattypes='[0, 1]',
                 ic__mattype_layer_depths='[0.965]', mat__num_materials='2')
    if dim == 2:
        cfg['mesh']['resolution'] = '1.5e3'
    run_des(exe, out, 'mixed', cfg)
    number = len(list(out.glob('mixed.save.*.vtkhdf')))-1
    cfg['sim'].update(modelname='mixed-on', is_restarting='yes', restarting_from_modelname='mixed',
                      restarting_from_frame=str(number), max_steps='6000', output_step_interval='3000')
    cfg['mesh'].update(quality_check_step_interval='6000', min_quality='.1')
    run_des(exe, out, 'mixed-on', cfg)
    before, after = (checkpoint_arrays(out/f'mixed-on.save.{number+i:06d}', (
        'coordinate', 'connectivity', 'material volume fractions', 'markerset.id', 'markerset.elem', 'markerset.mattype',
        'markerset.genesis', 'markerset.coord')) for i in (1, 2))
    assert np.array_equal(before['connectivity'], after['connectivity'])
    x, conn = after['coordinate'].reshape(-1, dim), after['connectivity'].reshape(-1, dim+1)
    volume = after['material volume fractions'].reshape(len(conn), 2)
    count = np.zeros_like(volume)
    np.add.at(count, (before['markerset.elem'], before['markerset.mattype']), 1)

    new = (after['markerset.genesis'] == 1) & ~np.isin(after['markerset.id'], before['markerset.id'])
    place = np.vstack([after['markerset.coord'].reshape(-1, dim)[new, :-1].T, np.ones(new.sum())])
    owner = np.full(new.sum(), -1)      # the element whose facet a marker is above
    for e, row in enumerate(conn):
        facet = x[row[x[row, -1] == -DEPTH]]
        if len(facet) == dim:
            owner[(np.linalg.solve(np.vstack([facet[:, :-1].T, np.ones(dim)]), place) >= -1e-9).all(axis=0)] = e
    main, by_count = volume[owner].argmax(axis=1), count[owner].argmax(axis=1)
    wrong = after['markerset.mattype'][new] != main
    print(f'{dim}D mixed elements: {new.sum()} new markers, {(main != by_count).sum()} where the marker counts give another '
          f'main material, {wrong.sum()} not of the main material by volume')
    assert owner.min() >= 0 and np.any(main != by_count) and not wrong.any()


def turn_around(cfg, time, speed):
    """Let the walls move apart at SPEED for the first half of TIME, and together for the second."""
    half = time/2/(365.2422*86400)
    for wall, sign in (('x0', -1), ('x1', 1)):
        cfg['bc'].update({f'vbc_val_{wall}': str(sign*speed), f'num_vbc_period_{wall}': '2',
                          f'vbc_period_{wall}_time_in_yr': f'[{half}, {half}]', f'vbc_period_{wall}_ratio': '[1, -1]'})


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


def check_restart_turn(exe, out):
    """The same after rock has left, while other rock enters, up to a mesh check at zero net move.

    The markers follow the thickness of the rock that entered last too: a restart stops where that is lost, or where
    nothing would use it, and a remesh in its first step uses it also where the net move is zero.
    """
    steps, dt = 6000, 8e7
    cfg = config('back', 2, sim__is_outputting_averaged_fields='no', sim__max_steps=steps, sim__output_step_interval=1500,
                 mesh__quality_check_step_interval=steps, control__fixed_dt=dt)
    turn_around(cfg, steps*dt, -SPEED)
    run_des(exe, out, 'back', cfg)
    cfg['sim'].update(modelname='resumed-back', is_restarting='yes', restarting_from_modelname='back',
                      restarting_from_frame='3')
    run_des(exe, out, 'resumed-back', cfg)
    different = physical_differences(*(fields(out/f'{n}.save.000004') for n in ('back', 'resumed-back')))
    assert not different, different
    print('2D restart while other rock enters: the same bytes')

    def stops(restoring):
        cfg['mesh']['is_restoring_bottom_every_step'] = restoring
        run = run_des(exe, out, 'resumed-back', cfg, check=False)
        assert run.returncode == 22 and 'have not followed the restored bottom' in run.stdout, run.returncode

    saved = out/'back.save.000003'
    pending = checkpoint_arrays(saved, ('dhacc', 'bottom inflow'))
    stops('no')
    edit_checkpoint(saved, replace={'dhacc': 0})
    stops('no')
    level = copy.deepcopy(cfg)
    level['sim'].update(modelname='level', max_steps='4501', output_step_interval='1')
    level['mesh'].update(is_restoring_bottom_every_step='yes', quality_check_step_interval='4500', min_quality='.99')
    assert 'New mesh' in run_des(exe, out, 'level', level).stdout
    last = checkpoint_arrays(out/'level.save.000004', ('markerset.coord', 'markerset.genesis'))
    height, old = last['markerset.coord'].reshape(-1, 2)[:, 1]+DEPTH, last['markerset.genesis'] == 0
    layer = pending['bottom inflow'].max()
    print(f'2D remesh with {layer:.0f} m of new rock and no net move: {(~old).sum()} new markers, the old ones from '
          f'{height[old].min():.0f} m above the bottom')
    assert layer > PLACE and (~old & (height < layer)).sum() > 20 and height[old].min() > .9*layer
    edit_checkpoint(saved, replace={'dhacc': pending['dhacc']}, drop=('bottom inflow',))
    stops('yes')


def check_restart_remesh(exe, out, case):
    """The restarted step is a mesh check that remeshes: the markers follow the pending moves first.

    'inflow': rock enters, and sediment falls on the top. Its weight sinks the box by its thickness, about 20 m.
    'outflow': rock leaves, so only the bottom nodes have moved, and no inflow is pending.
    """
    early, late, inflow = case+'-early', case+'-late', case == 'inflow'
    speed = SPEED if inflow else -SPEED
    cfg = config(early, 2, sim__is_outputting_averaged_fields='no', sim__max_steps=3000, sim__output_step_interval=3000,
                 mesh__quality_check_step_interval=5000, bc__vbc_val_x0=-speed, bc__vbc_val_x1=speed)
    if inflow:
        cfg['control'].update(surface_process_option='102', surface_diffusivity='0', surf_base_level='1e7',
                              hemipelagic_sedimentation_rate='0', pelagic_sedimentation_rate='5e-11')
    run_des(exe, out, early, cfg)
    saved = checkpoint_arrays(out/f'{early}.save.000001', ('dhacc', 'bottom inflow'))
    pending = abs(saved['dhacc']).max()
    assert pending > 2*PLACE and saved['bottom inflow'].any() == inflow, pending
    cfg['sim'].update(modelname=late, is_restarting='yes', restarting_from_modelname=early,
                      restarting_from_frame='1', max_steps='6000')
    cfg['mesh'].update(quality_check_step_interval='3000', min_quality='.99')
    log = run_des(exe, out, late, cfg).stdout
    assert 'step 3000,' in log and 'New mesh' in log
    first, last = (checkpoint_arrays(out/f, ('coordinate', 'markerset.id', 'markerset.coord', 'markerset.genesis'))
                   for f in (f'{early}.save.000000', f'{late}.save.000002'))
    stretch = np.ptp(last['coordinate'].reshape(-1, 2)[:, 0])/LENGTH
    start = dict(zip(first['markerset.id'], first['markerset.coord'].reshape(-1, 2)[:, 1]/stretch))
    height, genesis = last['markerset.coord'].reshape(-1, 2)[:, 1], last['markerset.genesis']
    end = dict(zip(last['markerset.id'][genesis == 0], height[genesis == 0]))
    moved = max(abs(z-start[i]) for i, z in end.items())
    print(f'2D {case}: restart at a mesh check with {pending:.0f} m pending: markers moved by up to {moved:.0f} m, '
          f'{len(start)} -> {len(end)} (exact {sum(z > -DEPTH for z in start.values())}) + {(genesis == 1).sum()} + '
          f'{(genesis == 2).sum()} in sediment')
    wrong = [z for i, z in start.items() if (i in end) != (z > -DEPTH) and abs(z+DEPTH) > PLACE]
    assert moved < PLACE and not wrong, (moved, wrong)
    if inflow:
        assert (genesis == 2).sum() > 5 and height[genesis == 2].min() > -PLACE, height[genesis == 2]


def check_inverted(exe, out, dim):
    """A restart whose first step inverts elements stops there, before a frame holds them.

    The bottom of the frame that it restarts from is more than one element below its plane.
    """
    cfg = config('far', dim, sim__is_outputting_averaged_fields='no', sim__max_steps=3003, sim__output_step_interval=3003,
                 mesh__quality_check_step_interval=100000, mesh__is_restoring_bottom_every_step='no',
                 bc__vbc_val_x0=20*SPEED, bc__vbc_val_x1=-20*SPEED)
    run_des(exe, out, 'far', cfg)
    cfg['sim'].update(modelname='far-restored', is_restarting='yes', restarting_from_modelname='far',
                      restarting_from_frame='1', max_steps='3004', output_step_interval='1')
    cfg['mesh']['is_restoring_bottom_every_step'] = 'yes'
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
    check_turn(exe, out, args.ndims, 'in-out', SPEED)
    check_turn(exe, out, args.ndims, 'out-in', -SPEED)
    check_mixed_elements(exe, out, args.ndims)
    check_inverted(exe, out, args.ndims)
    if args.ndims == 2:
        check_restart(exe, out)
        check_restart_turn(exe, out)
        check_restart_remesh(exe, out, 'inflow')
        check_restart_remesh(exe, out, 'outflow')
