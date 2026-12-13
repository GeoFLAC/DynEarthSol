#!/usr/bin/env python3
"""Check the integrated Ogata-Banks problem, mixed capacity and restart.

The steady pressure field fixes q. A deliberately enlarged hydraulic storage
keeps the explicit hydraulic solve cheap without changing q or the thermal
reference. These scaled coefficients isolate transport, not an application.
`--check-convergence` refines the mesh and timestep separately at common saved times.
"""
import argparse
import json
import math
from pathlib import Path
import sys

import numpy as np
from scipy.special import erfc, erfcx

ROOT = Path(__file__).resolve().parents[3]
sys.path.insert(0,str(ROOT))
from Dynearthsol import Dynearthsol, scan_frames, YEAR2SEC

SPATIAL = [(h, 8192) for h in (.025, .0125, .00625)]
TEMPORAL = [(.00625, n) for n in (512, 2048, 8192)]
LIMITS = dict(temperature_error=.07)

from des_case import (assert_accuracy, digest, file_hashes, provenance, read_config,
                      refinement_failures, refinement_report, reset_boundaries, run_des, write_json)

def exact(x,t,v,d):
    if t == 0:
        return np.where(x == 0,1.,0.)
    root = 2*math.sqrt(d*t)
    a,b = (x-v*t)/root,(x+v*t)/root
    return .5*(erfc(a)+np.exp(-a*a)*erfcx(b))


def study(exe,out,spacings,steps,porosity,restart,*,check_convergence=False):
    out.mkdir(parents=True,exist_ok=False)
    (out/'runner.py').write_bytes(Path(__file__).read_bytes())
    result=dict(provenance(exe,__file__,out),cases=[])
    rho_s,cs,rho_f,cf,q,conductivity=2500.,2000.,1000.,4000.,1.,23500.
    capacity=(1-porosity)*rho_s*cs+porosity*rho_f*cf
    velocity=rho_f*cf*q/capacity
    diffusivity=conductivity/capacity
    duration=.4/velocity
    result['reference']=dict(bulk_capacity=capacity,velocity=velocity,diffusivity=diffusivity,
                            duration_s=duration,porosity=porosity,scaled_hydraulic_storage=True)
    paths = dict(spatial=SPATIAL, temporal=TEMPORAL)
    steps_by_spacing = {}
    runs = list(dict.fromkeys(SPATIAL + TEMPORAL)) if check_convergence else [
        (h, n) for h in spacings for n in steps]
    for h, n in runs:
        steps_by_spacing.setdefault(h, []).append(n)
    for h, counts in steps_by_spacing.items():
        for count in counts:
            folder=out/f'h{h:g}-n{count}';folder.mkdir()
            cfg = read_config(ROOT / 'tests/functional/pt_hydrostatic_equilibrium.cfg')
            cfg['sim'].update(modelname='column',max_steps=str(count),output_step_interval=str(count//4),
                output_time_interval_in_yr='1',max_time_in_yr=str(10*duration/YEAR2SEC))
            cfg['mesh'].update(xlength='1',ylength=str(2*h),zlength=str(2*h),resolution=str(h),meshing_elem_shape='1')
            cfg['control'].update(has_PT='false',is_quasi_static='true',inertial_scaling='1e6',
                use_global_velocity_scaling='false',has_moving_mesh='false',gravity='0',damping_option='0',
                fixed_dt=repr(duration/count),has_thermal_diffusion='true',has_darcy_heat_advection='true',
                has_poroelastic_pressure_feedback='false')
            cfg['ic'].update(has_body_force_adjustment='false',temperature_option='4',temperature_background='273.15',
                             temperature_anomaly_amplitude='0',pore_pressure_option='1')
            reset_boundaries(cfg['bc'], vbc='1', hbc='0', tbc='0')
            cfg['bc'].update(hbc_x0='2',hbc_x1='2',hbc_val_x0='2',hbc_val_x1='1',
                tbc_x0='1',tbc_val_x0='274.15',stress_bc_z1='0',stress_val_z1='0')
            cfg['ic']['porosity_by_mattype'] = f'[{porosity}]'
            cfg['mat'].update(rho0=f'[{rho_s}]',alpha='[0]',heat_capacity=f'[{cs}]',therm_cond=f'[{conductivity}]',
                fluid_rho0=f'[{rho_f}]',fluid_heat_capacity=f'[{cf}]',fluid_visc='[1]',hydraulic_perm='[1]',
                biot_coeff='[1]',fluid_bulk_modulus='[1e-6]',
                bulk_modulus='[1e9]',shear_modulus='[1e9]',pore_saturation_option='[0]')
            run_des(exe,folder,'fresh',cfg,timeout=180)
            model=Dynearthsol(str(folder/'column'));rows=scan_frames(str(folder/'column'))
            x=model.read_field(0,'coordinate')[:,0]
            errors=[];prange=[]
            for row in rows:
                t=model.read_field(row['frame'],'temperature')-273.15
                p=model.read_field(row['frame'],'pore pressure')
                assert np.isfinite(t).all()
                assert t.min()>=-1e-10 and t.max()<=1+1e-10
                errors.append(float(np.max(np.abs(t-exact(x,row['time'],velocity,diffusivity)))))
                prange.append(float(np.max(np.abs(p-(2-x)))))
            item=dict(spacing_m=h,steps=count,dimension=int(model.ndims),nodes=len(x),
                elements=len(model.read_field(0,'connectivity')),max_error=errors,
                max_steady_pressure_error=max(prange),input_sha256=digest(folder/'fresh.cfg'))
            assert max(prange)<1e-10,prange
            if check_convergence:
                np.testing.assert_allclose([row['time'] for row in rows], duration*np.arange(5)/4,
                                           rtol=1e-11)
            if restart:
                quarter=rows[1]
                cfg['sim'].update(modelname='continued',is_restarting='true',
                    restarting_from_modelname=str(folder/'column'),restarting_from_frame=str(quarter['frame']))
                run_des(exe,folder,'restart',cfg,timeout=180)
                resumed=Dynearthsol(str(folder/'continued'))
                fresh={r['steps']:r for r in rows}
                for row in scan_frames(str(folder/'continued')):
                    f=fresh[row['steps']];assert row['time']==f['time']
                    for key in ('temperature','pore pressure','velocity','stress','strain','coordinate'):
                        np.testing.assert_array_equal(model.read_field(f['frame'],key),resumed.read_field(row['frame'],key))
                item['physical_restart_exact']=True
            item['outputs_sha256']=file_hashes(p for p in folder.glob('column.*')
                if '.save.' in p.name or p.suffix=='.info')
            result['cases'].append(item)
            write_json(out/'summary.json',result)
            print(json.dumps(item|{'outputs_sha256':'recorded'}),flush=True)
    assert digest(exe)==result['executable_sha256']
    if check_convergence:
        cases = {(case['spacing_m'], case['steps']): {'temperature_error': max(case['max_error'])}
                 for case in result['cases']}
        report = refinement_report(cases, paths, LIMITS)
        result.update(convergence=report, refinement_paths=paths)
        write_json(out/'summary.json',result)
        failures = refinement_failures(report)
        if failures:
            raise SystemExit('Ogata–Banks errors fail refinement: ' + ', '.join(failures))
    return result


def check_accuracy(result):
    finest = min(result['cases'], key=lambda c: (c['spacing_m'], -c['steps']))
    assert_accuracy({'temperature_error': max(finest['max_error'])}, **LIMITS)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('executable',type=Path);p.add_argument('output',type=Path)
    p.add_argument('--spacings',type=float,nargs='+',help='default: .05 .025 .0125')
    p.add_argument('--steps',type=int,nargs='+',help='default: 2048')
    p.add_argument('--porosity',type=float,default=.3);p.add_argument('--restart',action='store_true')
    p.add_argument('--measure', action='store_true', help='report errors for an exploratory run')
    p.add_argument('--check-convergence', action='store_true', help='run the fixed refinement regression')
    a=p.parse_args()
    if a.check_convergence and (a.spacings is not None or a.steps is not None or a.measure):
        p.error('--check-convergence uses the standard spacings and steps, without --measure')
    spacings, steps = a.spacings or [.05,.025,.0125], a.steps or [2048]
    if (not 0<a.porosity<=1 or any(not math.isfinite(h) or h<=0 for h in spacings) or
        any(n<4 or n%4 for n in steps)):p.error('Use finite positive spacings, positive step counts divisible by four and 0<porosity<=1')
    result = study(a.executable.resolve(),a.output.resolve(),spacings,steps,a.porosity,a.restart,
                   check_convergence=a.check_convergence)
    if not (a.measure or a.check_convergence):
        check_accuracy(result)
