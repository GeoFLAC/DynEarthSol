#!/usr/bin/env python3
"""Qualify signed fluid/heat schedules by independent closed-box balances.

The analytical references are integrated fluid volume and sensible heat,
not a fitted spatial point-source profile. Fixed-mesh restart must preserve
every saved/checkpoint physical payload. A lifted column remeshed at every
step checks that point sources and a well screen move with the material, as
monitor points do, and continue exactly on restart.
"""

import argparse
import copy
import csv
import json
from pathlib import Path
import shutil
import struct
import sys

import numpy as np

ROOT=Path(__file__).resolve().parents[3]
sys.path.insert(0,str(ROOT));sys.path.insert(0,str(ROOT/'tests/functional'))
from Dynearthsol import Dynearthsol,scan_frames,YEAR2SEC


from des_case import digest, expect_exit, material_properties, mean_stress_modulus, read_config, reset_boundaries, restart_check, run_des, write_json
from des_test_utils import (checkpoint_arrays, checkpoint_file, edit_checkpoint, fields,
                            lumped_volumes, physical_differences, runtime_key)


FLUID_RATES = (8e-8, -3e-8)
HEAT_RATES = (4000, -1500)


def config(dim):
    cfg = read_config(ROOT / 'tests/functional/pt_hydrostatic_equilibrium.cfg')
    cfg['sim'].update(modelname='fresh',max_steps='4',output_step_interval='1',
        max_time_in_yr=str(100/YEAR2SEC),output_time_interval_in_yr='1')
    cfg['mesh'].update(resolution='.25',largest_size='.25',smallest_size='.25')
    cfg['control'].update(gravity='0',has_PT='false',is_quasi_static='true',inertial_scaling='1e11',
        has_moving_mesh='false',has_thermal_diffusion='false',fixed_dt='1',
        has_poroelastic_pressure_feedback='false',has_darcy_heat_advection='false')
    cfg['ic'].update(temperature_option='4',temperature_background='300',temperature_anomaly_amplitude='0',
                     has_body_force_adjustment='false',pore_pressure_option='2',pore_pressure_value='0')
    reset_boundaries(cfg['bc'], vbc='1', hbc='0', tbc='0')
    cfg['bc'].update(stress_bc_z1='0',stress_val_z1='0')
    cfg['mat'].update(rho0='[2500]',alpha='[0]',heat_capacity='[1000]',therm_cond='[0]',
                     hydraulic_perm='[0]',fluid_heat_capacity='4000',fluid_alpha='0')
    x,y,z='[0.37,0.61]','[0.43,0.57]','[-0.53,-0.41]'
    start,end=json.dumps([.25/YEAR2SEC,.8/YEAR2SEC]),json.dumps([2.75/YEAR2SEC,2.1/YEAR2SEC])
    points=dict(num_points='2',point_x=x,point_z=z,point_start_time_in_yr=start,point_end_time_in_yr=end)
    if dim==3:points['point_y']=y
    cfg['fluid_source']=dict(points,point_rate=json.dumps(FLUID_RATES))
    cfg['heat_source']=dict(points,point_rate=json.dumps(HEAT_RATES))
    return cfg


def amount(t,rate):
    return float(np.dot(rate,np.maximum(0,np.minimum(t,[2.75,2.1])-[.25,.8])))


def check_balance(folder,cfg):
    model=Dynearthsol(str(folder/'fresh'));dim=model.ndims
    x=model.read_field(0,'coordinate');conn=model.read_field(0,'connectivity')
    nodal=lumped_volumes(x,conn)
    mat = material_properties(cfg)
    bulk = mean_stress_modulus(dim, mat['bulk'], mat['shear'])
    phi, biot = mat['porosity'], mat['biot']
    sb = phi/mat['fluid_bulk'] + (biot-phi)/mat['grain_bulk'] + biot**2/bulk
    prop = lambda key: json.loads(cfg['mat'][key])[0]
    capacity = prop('rho0')*prop('heat_capacity')
    if cfg.getboolean('control','has_hydraulic_diffusion'):
        capacity = (1-phi)*capacity + phi*float(cfg['mat']['fluid_rho0'])*float(cfg['mat']['fluid_heat_capacity'])
    p0=model.read_field(0,'pore pressure');t0=model.read_field(0,'temperature')
    report=[]
    for row in scan_frames(str(folder/'fresh')):
        p=model.read_field(row['frame'],'pore pressure');temp=model.read_field(row['frame'],'temperature')
        assert np.isfinite(p).all() and np.isfinite(temp).all()
        fluid=float(np.dot(nodal*sb,p-p0));energy=float(np.dot(nodal*capacity,temp-t0))
        expected_fluid=amount(row['time'],FLUID_RATES) if cfg.getint('fluid_source','num_points') else 0.
        if cfg.getint('fluid_source','num_wells',fallback=0):
            expected_fluid+=sum(json.loads(cfg['fluid_source']['well_rate']))*row['time']
        expected_energy=amount(row['time'],HEAT_RATES) if cfg.getint('heat_source','num_points') else 0.
        np.testing.assert_allclose(fluid,expected_fluid,rtol=3e-12,atol=1e-18)
        np.testing.assert_allclose(energy,expected_energy,rtol=3e-10,atol=1e-6)
        report.append(dict(time_s=row['time'],fluid_m3=fluid,expected_fluid_m3=expected_fluid,
                           heat_J=energy,expected_heat_J=expected_energy))
    return report


def run(exe,folder,cfg,expect=0,message=None):
    folder.mkdir()
    expect_exit(exe,folder,'fresh',cfg,expect,timeout=180,message=message)


def restart(exe,folder,cfg,frame=1):
    cfg['sim'].update(modelname='resumed',is_restarting='true',
        restarting_from_modelname=str(folder/'fresh'),restarting_from_frame=str(frame))
    run_des(exe,folder,'restart',cfg,timeout=180)
    count=0;clock_rounding=[]
    for p in sorted(folder.glob('resumed.save.*.vtkhdf')):
        # The shared payload reader resolves the container from a bare
        # frame name; passing an HDF5 filename selects its native parser.
        frame=p.with_suffix('') if p.suffix=='.vtkhdf' else p
        a,b=fields(folder/frame.name.replace('resumed.','fresh.',1)),fields(frame)
        assert a.keys()==b.keys()
        # The non-PT output scheduler rebases its clock at restart, so
        # reference_frame_time may differ by rounding: it is compared
        # to 4 eps and recorded; every other field must match exactly.
        different=physical_differences(a,b,rtol=dict(reference_frame_time=4*np.finfo(float).eps))
        assert not different,(p,different)
        for key in a:
            if runtime_key(key):continue
            if a[key]!=b[key]:
                before,after=struct.unpack('d',a[key])[0],struct.unpack('d',b[key])[0]
                clock_rounding.append(dict(file=p.name,fresh=before,resumed=after))
                continue
            count+=1
    assert count>0
    return dict(exact_physical_payloads=count,legacy_output_clock_rounding=clock_rounding)


def check_restart_coordinates(exe, folder, dim):
    cfg = config(dim)
    spec = cfg['fluid_source']
    spec.update(num_wells='2', well_x='[0.37,0.61]',
                well_screen_top='[-0.2,-0.2]', well_screen_bottom='[-0.9,-0.9]',
                well_rate='[8e-8,-8e-8]')
    point_keys = ['point_x', 'point_z', 'point_rate', 'point_start_time_in_yr',
                  'point_end_time_in_yr']
    well_keys = ['well_x', 'well_screen_top', 'well_screen_bottom', 'well_rate']
    if dim == 3:
        spec['well_y'] = '[0.43,0.57]'
        point_keys.append('point_y')
        well_keys.append('well_y')
    run(exe, folder, cfg)
    result = restart(exe, folder, cfg)

    for name, section, keys in (('point-source', 'fluid_source', point_keys),
                                ('heat point-source', 'heat_source', point_keys),
                                ('well-screen', 'fluid_source', well_keys)):
        reordered = copy.deepcopy(cfg)
        reordered['sim']['modelname'] = name.replace(' ', '-')
        for key in keys:
            values = json.loads(cfg[section][key])
            reordered[section][key] = json.dumps(values[::-1])
        expect_exit(exe, folder, name.replace(' ', '-'), reordered, 22,
                    message=f'Restart requires the saved {name} input coordinates in the same order')

    # A source-bearing frame has to identify its input locations.
    legacy = folder/'legacy.save.000001.vtkhdf'
    shutil.copyfile(folder/'fresh.save.000001.vtkhdf', legacy)
    edit_checkpoint(legacy.with_suffix(''),
                    rename={'fluid source input coordinates': 'unidentified fluid source'})
    changed = copy.deepcopy(cfg)
    changed['sim'].update(modelname='legacy', restarting_from_modelname='legacy')
    expect_exit(exe, folder, 'legacy', changed, 22,
                message='The checkpoint lacks point-source input coordinates')

    # A rate change can continue the same material-attached geometry.
    changed = copy.deepcopy(cfg)
    changed['sim']['modelname'] = 'rate-changed'
    changed['fluid_source']['well_rate'] = '[1.8e-7,-8e-8]'
    run_des(exe, folder, 'rate-changed', changed)
    model = Dynearthsol(str(folder/'rate-changed'))
    control = Dynearthsol(str(folder/'resumed'))
    final = model.frames[-1]
    assert final == control.frames[-1]
    delta = model.read_field(final, 'fluid balance') - control.read_field(final, 'fluid balance')
    np.testing.assert_allclose(delta[2], -1e-7, rtol=1e-12, atol=0)
    return result


def shifted_schedules(exe, out, dim):
    """Shift only the saved clock and source dates; the substep can be smaller than one clock ulp."""
    base = config(dim)
    base['sim'].update(modelname='seed', max_steps='1', max_time_in_yr='1e20')
    base['mat']['hydraulic_perm'] = '[1e-10]'
    base['fluid_source']['num_points'] = '0'
    base['heat_source']['num_points'] = '0'
    run_des(exe, out, 'seed', base)

    reference, report = {}, {}
    for label, origin in (('early', 1.), ('late', float(2**48))):
        epoch = out/label
        epoch.mkdir()
        existing = checkpoint_file(out/'seed.save.000001')
        new = epoch/'epoch.save.000001.vtkhdf'
        shutil.copyfile(existing, new)
        values = {key: (lambda value: value+(origin-1))
                  for key in ('reference_frame_time', 'last_remesh_time', 'output start time')}
        values.update(time_sec=origin, time_yr=origin/YEAR2SEC)
        edit_checkpoint(new.with_suffix(''), replace=values)

        def years(offsets):
            dates = [(origin+offset)/YEAR2SEC for offset in offsets]
            assert [date*YEAR2SEC-origin for date in dates] == offsets
            return json.dumps(dates)

        for mode in ('point','well-and-flux','prescribed-pressure'):
            cfg = copy.deepcopy(base)
            cfg['sim'].update(modelname='fresh', max_steps='3', is_restarting='yes',
                              restarting_from_modelname=str(epoch/'epoch'),
                              restarting_from_frame='1')
            source = cfg['fluid_source']
            bc = cfg['bc']
            if mode == 'point':
                source.update(num_points='2', point_start_time_in_yr=years([.25,.375]),
                              point_end_time_in_yr=years([.75,1.875]))
            elif mode == 'well-and-flux':
                source.update(num_wells='1', well_x='[.5]', well_y='[.5]',
                              well_screen_bottom='[-.8]', well_screen_top='[-.2]',
                              well_rate='[1e-9]', num_well_period='3',
                              well_period_time_in_yr=years([.375,.375,.875]),
                              well_period_ratio='[0,2,0]')
                bc.update(hbc_z1='3', hbc_val_z1='-8e-9', num_hbc_period_z1='2',
                          hbc_period_z1_time_in_yr=years([.4375,.4375]),
                          hbc_period_z1_ratio='[0,1]')
            else:
                bc.update(hbc_z1='2', hbc_val_z1='1000', num_hbc_period_z1='4',
                          hbc_period_z1_time_in_yr=years([.375,.375,.875,.875]),
                          hbc_period_z1_ratio='[0,1,1,0]')

            folder = epoch/mode
            run_des(exe, folder, 'input', cfg)
            model = Dynearthsol(str(folder/'fresh'))
            assert model.ndims == dim
            rows = scan_frames(model.modelname)
            assert [r['time'] for r in rows] == [origin,origin+1,origin+2]
            pressure = np.array([model.read_field(r['frame'], 'pore pressure') for r in rows[1:]])
            balance = np.array([model.read_field(r['frame'], 'fluid balance') for r in rows[1:]])
            if mode == 'point':
                injected = [FLUID_RATES[0]*.5+FLUID_RATES[1]*.625, FLUID_RATES[1]*.875]
                np.testing.assert_allclose(-balance[:,2], injected, rtol=3e-12, atol=1e-18)
            elif mode == 'well-and-flux':
                np.testing.assert_allclose(-balance[:,2], [5e-10,0], rtol=3e-12, atol=1e-18)
                np.testing.assert_allclose(balance[:,3], [4.5e-9,8e-9], rtol=3e-12, atol=1e-18)
            else:
                assert np.max(pressure) > 0
            if label == 'early':
                reference[mode] = pressure, balance
                continue
            p0, b0 = reference[mode]
            np.testing.assert_allclose(pressure, p0, rtol=3e-12, atol=1e-12)
            np.testing.assert_allclose(balance, b0, rtol=3e-12, atol=1e-18)
            report[mode] = dict(maximum_pressure_difference=float(np.max(abs(pressure-p0))),
                                maximum_balance_difference=float(np.max(abs(balance-b0))))
            if mode == 'point':
                report[mode]['restart'] = restart(exe,folder,cfg,frame=2)
    return report


def material(exe,out,dim):
    """Sources are fixed in the material, as monitor points are. A column lifted
    rigidly and remeshed at every step carries a point source and a well screen;
    the positions their checkpoints give must follow the monitor points that
    start with them, the screen must keep its whole rate, and a restart must
    continue them exactly."""
    lift,dt,steps,point_rate,extraction_rate=1.,.1,4,1e-10,3e-10
    point,bottom,top=[.4,.4,-5],[.6,.6,-6.5],[.6,.6,-3.5]
    cfg=read_config(ROOT/'tests/functional/pt_remesh_restart.cfg')
    cfg['sim']['has_output_during_remeshing']='no'
    cfg['control'].update(fixed_dt=str(dt),has_thermal_diffusion='true',gravity='0',PT_absolute_tolerance='1e-8')
    cfg['bc']['vbc_val_z0']=str(lift)
    x,y,z=(f'[{value}]' for value in point)
    cfg['fluid_source']=dict(num_wells='1',well_x=f'[{bottom[0]}]',well_y=f'[{bottom[1]}]',
        well_screen_bottom=f'[{bottom[2]}]',well_screen_top=f'[{top[2]}]',well_rate=f'[{-extraction_rate}]',
        num_points='1',point_x=x,point_y=y,point_z=z,point_rate=f'[{point_rate}]')
    cfg['heat_source']=dict(num_points='1',point_x=x,point_y=y,point_z=z,point_rate='[100]')
    starts=[point,bottom,top]
    cfg['monitor']=dict(enabled='true',step_interval='1',num_points='3',point_type='particle',
                        points_x=json.dumps([q[0] for q in starts]),points_y=json.dumps([q[1] for q in starts]),
                        points_z=json.dumps([q[2] for q in starts]))
    if dim==2:
        del cfg['monitor']['points_y']
        del cfg['heat_source']['point_y']
        del cfg['fluid_source']['point_y']
        del cfg['fluid_source']['well_y']
    restart_check(exe,cfg,out/'remesh',steps,1,require_remesh=True)
    folder=out/'remesh';model=Dynearthsol(str(folder/'fresh'));nodes=dim+1
    axes=('x','y','z') if dim==3 else ('x','z')
    tracked={}
    for i in range(3):
        with (folder/f'fresh.monitor_point_{i}.csv').open() as stream:
            for row in csv.DictReader(stream):
                if int(row['row'])==0:
                    tracked[i,int(row['step'])]=np.array([float(row['query_'+a]) for a in axes])
    names=['fluid point elements','fluid point weights','heat point elements','heat point weights',
           'well piece elements','well piece starts','well piece ends']
    gap=0.
    for frame in model.frames:
        x=model.read_field(frame,'coordinate');conn=model.read_field(frame,'connectivity')
        a=checkpoint_arrays(folder/f'fresh.save.{frame:06d}',names)
        where=lambda element,weights:weights[:nodes]@x[conn[element]]
        found=[where(a['fluid point elements'][0],a['fluid point weights']),
               where(a['heat point elements'][0],a['heat point weights']),
               where(a['well piece elements'][0],a['well piece starts'][:nodes]),
               where(a['well piece elements'][-1],a['well piece ends'][-nodes:])]
        for source,monitor in zip(found,(0,0,1,2)):
            gap=max(gap,float(np.max(np.abs(source-tracked[monitor,frame]))))
        if frame:
            b=model.read_field(frame,'fluid balance')
            np.testing.assert_allclose(b[2],(extraction_rate-point_rate)*dt,rtol=1e-9,atol=0)
    assert gap<=1e-9,('Sources left the material their monitor points follow',gap)
    start=np.array([point[0],point[2]] if dim==2 else point)
    moved=float(np.max(np.abs(found[0]-start)))
    assert moved>=.5*lift*dt*steps,('The source did not move with the lifted column',moved)
    return dict(actual_mesh_change=True,all_continuation_payloads_exact=True,
                max_source_monitor_gap_m=gap,point_displacement_m=moved)


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('executable',type=Path);parser.add_argument('output',type=Path)
    parser.add_argument('--dimension',type=int,choices=(2,3),required=True)
    args=parser.parse_args();dim=args.dimension
    exe,out=args.executable.resolve(),args.output.resolve();out.mkdir(parents=True,exist_ok=False)
    shutil.copy2(Path(__file__),out/'runner.py')
    result=dict(executable_sha256=digest(exe),checks={},runner_sha256=digest(Path(__file__)))
    modes=['combined','total-amount','half-step','subcycled','heat-only','fluid-only','mixed-capacity',
           'point-and-well','physical-inertia','zero-count']
    for mode in modes:
        cfg=config(dim)
        sources=cfg['fluid_source']
        heat=cfg['heat_source']
        if mode=='total-amount':
            duration=json.dumps([2.5/YEAR2SEC,1.3/YEAR2SEC])
            for section,rates in ((sources,FLUID_RATES),(heat,HEAT_RATES)):
                section['point_rate_model']='total_amount'
                section['point_total_amount']=json.dumps((np.array(rates)*[2.5,1.3]).tolist())
                section['point_duration_in_yr']=duration
                del section['point_end_time_in_yr']
        if mode in ('heat-only','zero-count'):sources['num_points']='0'
        if mode=='half-step':cfg['control']['fixed_dt']='.5';cfg['sim']['max_steps']='8'
        if mode=='subcycled':
            cfg['control']['has_thermal_diffusion']='true'
            cfg['mat'].update(hydraulic_perm='[1e-10]',therm_cond='[1e6]')
        if mode=='heat-only':cfg['control']['has_hydraulic_diffusion']='false'
        if mode=='fluid-only':heat['num_points']='0'
        if mode=='mixed-capacity':cfg['control']['has_darcy_heat_advection']='true'
        if mode=='physical-inertia':cfg['control']['is_quasi_static']='false'
        if mode=='point-and-well':
            sources.update(num_wells='1',well_x='[0.5]',
                well_screen_top='[-0.2]',well_screen_bottom='[-0.8]',well_rate='[-5e-9]')
            if dim==3:sources['well_y']='[0.5]'
        folder=out/mode;run(exe,folder,cfg)
        assert Dynearthsol(str(folder/'fresh')).ndims==dim
        records=check_balance(folder,cfg);payloads=restart(exe,folder,cfg)
        result['checks'][mode]=dict(balance=records,restart=payloads)
        print(f'PASS {dim}D {mode}: balance and exact physical restart; '+
              f'{len(payloads["legacy_output_clock_rounding"])} legacy output-clock roundings',flush=True)
    invalid={
        'negative-count':('fluid_source','num_points','-1'),
        'no-hydraulics':('control','has_hydraulic_diffusion','false'),
        'outside':('fluid_source','point_x','[2,.5]'),
        'retired-fluid-unit':('fluid_source','point_unit','cm'),
        'retired-heat-unit':('heat_source','point_unit','cm'),
        'nan-rate':('fluid_source','point_rate','[nan]'),
        'bad-duration':('fluid_source','point_duration_in_yr','[0]'),
        'nan-time':('fluid_source','point_start_time_in_yr','[nan]'),
        'bad-rate-model':('fluid_source','point_rate_model','unknown'),
        'negative-heat-capacity':('mat','heat_capacity','[-1]'),
        'negative-heat-count':('heat_source','num_points','-1'),
        'retired-heat-enable':('heat_source','enabled','true')}
    messages={
        'retired-fluid-unit':"unrecognised option 'fluid_source.point_unit'",
        'retired-heat-unit':"unrecognised option 'heat_source.point_unit'",
        'negative-heat-capacity':'Saturated heat transport requires nonnegative solid capacity',
        'negative-heat-count':'num_points must be nonnegative',
        'retired-heat-enable':"unrecognised option 'heat_source.enabled'"}
    for name,(section,key,value) in invalid.items():
        cfg=config(dim)
        if name=='bad-duration':del cfg['fluid_source']['point_end_time_in_yr']
        cfg[section][key]=value
        run(exe,out/name,cfg,11,message=messages.get(name));result['checks'][name]=True
    if dim==2:
        cfg=config(dim)
        cfg['heat_source']['point_y']=cfg['heat_source'].pop('point_z')
        run(exe,out/'heat-y-without-z',cfg,11,message='heat_source.point_z')
        result['checks']['heat-y-without-z']=True
    cfg=config(dim)
    cfg['heat_source']['num_points']='0'
    cfg['fluid_source']['point_x']='[0,0]'
    cfg['bc'].update(hbc_x0='2')
    folder=out/'injection-fixed-node'
    run(exe,folder,cfg)
    model=Dynearthsol(str(folder/'fresh'))
    reactions=[]
    previous=0.
    for row in scan_frames(model.modelname):
        time,frame=row['time'],row['frame']
        injected=amount(time,FLUID_RATES)-amount(previous,FLUID_RATES)
        np.testing.assert_array_equal(model.read_field(frame,'pore pressure'),0.)
        balance=model.read_field(frame,'fluid balance')
        np.testing.assert_allclose(balance,[0.,0.,-injected,-injected,0.],rtol=3e-12,atol=1e-18)
        reactions.append(float(balance[3]))
        previous=time
    result['checks']['injection-fixed-node']=dict(reactions=reactions,restart=restart(exe,folder,cfg))
    cfg=config(dim)
    cfg['heat_source']['point_x']='[0,0]'
    cfg['bc'].update(tbc_x0='1',tbc_val_x0='300')
    run(exe,out/'heat-source-fixed-node',cfg,51)
    result['checks']['heat-source-fixed-node']=True
    result['checks']['remesh']=material(exe,out,dim)
    result['checks']['restart-coordinates']=check_restart_coordinates(exe,out/'restart-coordinates',dim)
    result['checks']['shifted-schedules']=shifted_schedules(exe,out/'shifted-schedules',dim)
    assert digest(exe)==result['executable_sha256']
    write_json(out/'summary.json',result)
    print(f'PASS: {len(result["checks"])} point-source cases in {dim}D')


if __name__=='__main__':main()
