#!/usr/bin/env python3
"""Check complete GPU MPI timesteps against CPU outputs and one-GPU outputs.

Use the site's scheduler allocation and compatible MPI launcher on one host. Full
physical HDF5 arrays are checked, including vectors/tensors and checkpoints;
integer data and topology must be exact, floating data finite within the normal
DES 1e-8 relative-field criterion. Timings here are not scaling measurements.
"""
import argparse
import hashlib
import json
import os
from pathlib import Path
import re
import shlex
import sys
import tempfile
import time

from run_mpi import SPHERICAL, configure, configure_spherical, execute, metrics

ROOT = Path(__file__).resolve().parents[3]


def compare_fields(reference, current, frame, kind='save', rtol=1e-8, prefix='result', tolerances=None):
    # tolerances: {dataset name: (rtol, atol)}, an error up to rtol times its largest value plus atol
    import h5py
    import numpy as np
    name = '{}.{}.{:06d}.vtkhdf'.format(prefix,kind,frame)
    # A restart also reads a checkpoint's root datasets, such as volume_old.
    group='/' if kind=='chkpt' else 'VTKHDF'
    def arrays(path):
        found={}
        with h5py.File(str(path),'r') as file:
            def visit(name,obj):
                if isinstance(obj,h5py.Dataset) and name.split('/')[-1]!='walltime_sec':
                    found[name]=obj[()]
            file[group].visititems(visit)
        return found
    old,new=arrays(reference/name),arrays(current/name)
    if not old or old.keys()!=new.keys():raise RuntimeError('Physical dataset sets differ: '+name)
    differences=[]
    for field in old:
        a,b=np.asarray(old[field]),np.asarray(new[field])
        if a.shape!=b.shape or a.dtype!=b.dtype:raise RuntimeError('Shape/dtype differs: '+name+' '+field)
        exact=a.tobytes()==b.tobytes()
        if a.dtype.kind in 'fc':
            if not np.isfinite(a).all() or not np.isfinite(b).all():raise RuntimeError('Nonfinite field: '+field)
            maximum=float(np.max(np.abs(a-b))) if a.size else 0.0
            scale=float(np.max(np.abs(a))) if a.size else 0.0
            relative=maximum/(scale if scale else 1.0)
            r,atol=(tolerances or {}).get(field.split('/')[-1],(rtol,0.0))
            if maximum>r*(scale if scale else 1.0)+atol:
                raise RuntimeError('{} {} error {} > {} x {} + {}'.format(name,field,maximum,r,scale,atol))
            if not exact:differences.append(dict(field=field,relative_max=relative,absolute_max=maximum))
        elif not exact:raise RuntimeError('Integer/topology field differs: '+name+' '+field)
    return dict(kind=kind,frame=frame,datasets=len(old),bit_exact=not differences,
                floating_differences=differences,rtol=rtol)


# A kernel launch record of the OpenACC launch log: the marker and its fields, so that two records,
# or a record and other output, written into one line are told apart. A source path may hold
# spaces: it runs to the next field, function= or line=, within its record.
TRACE=re.compile(r'launch CUDA kernel(?:\s+file=(?P<file>(?:(?!launch CUDA kernel).)+?)(?=\s+(?:function|line)=))?'
                 r'(?P<fields>(?:\s+(?:function=\S+|(?:line|device|threadid|queue|num_gangs|num_workers|'
                 r'vector_length)=\d+|(?:grid|block)=[\dx]+|shared memory=\d+))+)')


class Launches:
    """The OpenACC launch log (NV_ACC_NOTIFY), a record per kernel launch, runs to gigabytes on a
    PT case: its records are counted and left out of the run's log but for each device's first
    force update, other output on their lines kept, and a line at the log's end records the
    count and those devices."""
    def __init__(self):self.count=0;self.force=set()
    def __call__(self,line):
        if 'launch CUDA kernel' not in line:return line
        kept,other,end=[],[],0
        for m in TRACE.finditer(line):
            other.append(line[end:m.start()]);end=m.end();self.count+=1
            # its fields after the path, which may hold spaces or 'device=' too
            fields=dict(token.split('=',1) for token in m.group('fields').split() if '=' in token)
            device=fields.get('device','')
            if 'update_force' in fields.get('function','') and device.isdigit() and int(device) not in self.force:
                self.force.add(int(device));kept.append(m.group(0)+'\n')
        other.append(line[end:])
        rest=''.join(other).strip()
        return ''.join(kept)+(rest+'\n' if rest else '')
    def summary(self):
        return '[trace] launch CUDA kernel lines={} update_force devices={}\n'.format(
            self.count,','.join(str(d) for d in sorted(self.force)))


def execute_traced(command,folder,env,timeout):
    """execute with the launch trace left out of run.log (Launches) and its summary at the log's
    end, also when the command fails or runs out of time."""
    trace=Launches()
    try:log,wall=execute(command,folder,env,timeout=timeout,sift=trace)
    finally:
        with (folder/'run.log').open('a') as stream:stream.write(trace.summary())
    return log+trace.summary(),wall


def check_log_filter(folder,env):
    """The trace filter keeps each record's own device and the output beside it, a failed run's
    log its exit and summary; the time limit holds for a command that closes its output and runs
    on, or leaves a detached process holding it, and leaves nothing of the command running; the
    wait keeps no core busy and reaps the command for a process waiting on that; an error in the
    filter fails the run."""
    t=Launches()
    kept=(t('launch CUDA kernel function=update_force_x device=0 launch CUDA kernel function=other device=1\n')+
          t('launch CUDA kernel function=other device=0 Error: mesh quality\n')+
          t('launch CUDA kernel  file=/device=1/a.cxx function=_Z12update_force line=1 device=0 threadid=1 queue=0 num_gangs=2 '
            'num_workers=1 vector_length=128 grid=2 block=128 shared memory=2048\n')+
          t('launch CUDA kernel  file=/a b/device=0 c.cxx function=_Z12update_force line=1 device=2 threadid=1 num_gangs=2 '
            'num_workers=1 vector_length=128 grid=2 block=128\n'))
    if (t.count!=5 or t.force!={0,2} or
        kept!='launch CUDA kernel function=update_force_x device=0\nError: mesh quality\n'
              'launch CUDA kernel  file=/a b/device=0 c.cxx function=_Z12update_force line=1 device=2 threadid=1 '
              'num_gangs=2 num_workers=1 vector_length=128 grid=2 block=128\n'):
        raise RuntimeError('Launch trace filter: {} records, devices {}, kept {!r}'.format(t.count,sorted(t.force),kept))
    folder=folder.resolve();folder.mkdir();failed=folder/'failed';failed.mkdir()
    child=("print('launch CUDA kernel file=/a.cxx function=_Z12update_force line=1 device=0',flush=True);"
           "print('launch CUDA kernel file=/a.cxx function=other line=2 device=0',flush=True);"
           "print('[DES exit 42] mesh quality',flush=True);raise SystemExit(42)")
    try:execute_traced([sys.executable,'-c',child],failed,env,timeout=60)
    except RuntimeError:
        text=(failed/'run.log').read_text()
        if '[DES exit 42]' not in text or 'lines=2 update_force devices=0' not in text:
            raise RuntimeError('A failed run\'s log lacks its exit or trace summary: '+text[-300:])
    else:raise RuntimeError('A command exiting 42 passed')
    for code in ('import os,time;os.close(1);os.close(2);time.sleep(30)',
                 'import subprocess,sys;subprocess.Popen([sys.executable,"-c","import time;time.sleep(20)"],'
                 'start_new_session=True)'):
        start=time.perf_counter()
        try:execute([sys.executable,'-c',code],folder,env,timeout=1,sift=Launches())
        except RuntimeError as error:
            if 'Timed out' in str(error) and time.perf_counter()-start<10:continue
            raise
        raise RuntimeError('A command ran past its time limit: '+code)
    # after a time-out nothing of the command runs on, a rank that ignores SIGTERM included: it
    # would leave its mark after the SIGKILL that follows the time-out by 5 s
    (folder/'ignore.py').write_text('import signal,sys,time\nsignal.signal(signal.SIGTERM,signal.SIG_IGN)\n'
                                    'time.sleep(8)\nopen(sys.argv[1],"w").close()\n')
    (folder/'launch.py').write_text('import subprocess,sys,time\nsubprocess.Popen([sys.executable]+sys.argv[1:])\n'
                                    'time.sleep(60)\n')
    mark=folder/'ran-on';start=time.perf_counter()
    try:execute([sys.executable,str(folder/'launch.py'),str(folder/'ignore.py'),str(mark)],folder,env,timeout=1,sift=Launches())
    except RuntimeError as error:
        if 'Timed out' not in str(error):raise
    else:raise RuntimeError('A command ran past its time limit')
    time.sleep(max(0.0,9-(time.perf_counter()-start)))
    if mark.exists():raise RuntimeError('A rank ignoring SIGTERM ran on after the time-out')
    # waiting for a command that closed its output keeps no core busy
    cpu=time.process_time()
    execute([sys.executable,'-c','import os,time;os.close(1);os.close(2);time.sleep(1)'],folder,env,timeout=5,sift=Launches())
    if time.process_time()-cpu>0.5:raise RuntimeError('Waiting for a command that closed its output kept a core busy')
    # a process the command started may wait for the command to be reaped before it ends
    (folder/'after.py').write_text('import os,sys,time\np=int(sys.argv[1])\nwhile True:\n'
                                   '    try:os.kill(p,0)\n    except ProcessLookupError:break\n'
                                   '    except PermissionError:pass\n    time.sleep(0.01)\n'
                                   'print("launcher reaped",flush=True)\n')
    log,_=execute([sys.executable,'-c','import os,subprocess,sys;subprocess.Popen([sys.executable,sys.argv[1],str(os.getpid())])',
                   str(folder/'after.py')],folder,env,timeout=10,sift=Launches())
    if 'launcher reaped' not in log:raise RuntimeError('The command\'s own process was not reaped in time')
    # an error in the filter fails the run
    def broken(line):raise ValueError('filter failed')
    try:execute([sys.executable,'-c','print("diagnostic")'],folder,env,timeout=60,sift=broken)
    except RuntimeError as error:
        if 'Filtering the output failed' not in str(error):raise
    else:raise RuntimeError('A failing log filter passed')


def launches(log):
    """The kernel launches a run's log records (Launches.summary): their count, and the devices
    that ran the force update."""
    m=re.search(r'\[trace\] launch CUDA kernel lines=(\d+) update_force devices=([\d,]*)',log)
    if not m:return 0,set()
    return int(m.group(1)),{int(d) for d in m.group(2).split(',') if d}


def device_records(log,ranks):
    rows=[dict(re.findall(r'(\w+)=(\S+)',line)) for line in
          re.findall(r'\[mpi\]\[device\] (.*)',log)]
    if len(rows)!=ranks or {int(row['rank']) for row in rows}!=set(range(ranks)):
        raise RuntimeError('Missing/duplicate GPU rank identities')
    # The OpenACC launch log (NV_ACC_NOTIFY) names a kernel's device but not its rank or
    # host. On one host every rank selects its own device, so the device names the rank.
    if len({row['host'] for row in rows})!=1:
        raise RuntimeError('Run every GPU rank on one host: the kernel launch log names no host')
    if len({row['uuid'] for row in rows})!=len(rows):raise RuntimeError('GPU UUID is shared by local ranks')
    if any(not re.fullmatch('[0-9a-f]{32}',row['uuid']) or
           row.get('halo_transport')!='host_staged' for row in rows):
        raise RuntimeError('Missing physical GPU or unexpected transport')
    # A dynamic-relaxation step runs the Stress op, a PT step the PhysicalPT op.
    if 'kernel=GPU' not in log or not ('[mpi][kernel] name=Stress' in log or
                                       '[mpi][kernel] name=PhysicalPT' in log):
        raise RuntimeError('The complete compact GPU MPI timestep backend was not exercised')
    # Every rank's GPU must run the force update, or that rank fell back to the host.
    launched=launches(log)[1]
    idle=sorted({int(row['device']) for row in rows}-launched)
    if idle:raise RuntimeError('No GPU force update on device(s) {}'.format(idle))
    return rows


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--cpu',type=Path,required=True)
    p.add_argument('--gpu',type=Path,required=True)
    p.add_argument('--cpu3d',type=Path)
    p.add_argument('--gpu3d',type=Path)
    p.add_argument('--launcher',default='mpiexec --bind-to none')
    p.add_argument('--ranks',type=int,nargs='+',default=[1],help='GPU ranks; every rank sees the same GPUs, at least one per rank')
    p.add_argument('--cases',nargs='+',choices=['fixed','remesh','hydraulic','averaged','spherical'],
                   default=['fixed','remesh','hydraulic','averaged','spherical'])
    p.add_argument('--steps',type=int,default=76)
    p.add_argument('--output-interval',type=int,default=19)
    p.add_argument('--rtol',type=float,default=1e-8)
    p.add_argument('--restart',action='store_true',help='Resume remeshed GPU checkpoints and compare equivalent CPU restarts')
    p.add_argument('--workdir',type=Path,required=True)
    a=p.parse_args()
    if bool(a.cpu3d)!=bool(a.gpu3d):p.error('Provide both 3D executables')
    if min(a.ranks)<1 or len(set(a.ranks))!=len(a.ranks) or 1 not in a.ranks:p.error('Use distinct positive ranks including one GPU')
    if a.steps<1 or a.output_interval<1 or a.steps%a.output_interval:p.error('Steps must be a positive multiple of output interval')
    if a.restart and a.steps//a.output_interval<4:p.error('Restart checks require at least four output intervals')
    if not 0<a.rtol<=1e-8:p.error('rtol must be positive and no larger than 1e-8')
    a.workdir.mkdir(parents=True,exist_ok=True)
    work=Path(tempfile.mkdtemp(prefix='gpu-mpi-',dir=str(a.workdir))).resolve()
    print('Artifacts:',work,flush=True)
    executables={key:str(getattr(a,key).resolve()) for key in ('cpu','gpu','cpu3d','gpu3d') if getattr(a,key)}
    report=dict(completed=False,all_passed=False,scope='Full GPU MPI timesteps',checks=[],executables=executables,
                executable_sha256={key:hashlib.sha256(Path(path).read_bytes()).hexdigest() for key,path in executables.items()},
                environment={name:os.environ[name] for name in ('JOB_ID','NSLOTS','PE_HOSTFILE','LD_LIBRARY_PATH','PATH','CUDA_VISIBLE_DEVICES') if name in os.environ})
    target=work/'results.json'
    def save():target.write_text(json.dumps(report,indent=2)+'\n')
    save()
    env=dict(os.environ,OMP_NUM_THREADS='1',OMP_DYNAMIC='FALSE',OPENBLAS_NUM_THREADS='1')
    env['PYTHONPATH']=str(ROOT)+os.pathsep+env.get('PYTHONPATH','')
    check_log_filter(work/'log-filter',env);print('launch trace filter and time limit PASS',flush=True)
    def run(name,cfg,executable,ranks=None):
        folder=work/name;folder.mkdir()
        with (folder/'model.cfg').open('w') as stream:cfg.write(stream)
        command=[executable,'model.cfg'];settings=dict(env)
        if ranks:command=shlex.split(a.launcher)+['-n',str(ranks)]+command
        if ranks:settings.update(NV_ACC_NOTIFY='1',NVCOMPILER_ACC_NOTIFY='1')
        (folder/'command.json').write_text(json.dumps(command,indent=2)+'\n')
        # A PT step on a small mesh is a few thousand short iterations, each launching kernels
        # that the launch log records: on GPUs it takes minutes, not seconds.
        log,wall=(execute_traced if ranks else execute)(command,folder,settings,timeout=900 if ranks else 180)
        if 'Ending simulation.' not in log:raise RuntimeError('Run did not finish: '+name)
        return folder,log,metrics(log,wall)
    try:
        for dim in ((2,3) if a.cpu3d else (2,)):
            suffix='' if dim==2 else '3d'
            for case in a.cases:
                if case=='spherical':continue
                moving=case in ('remesh','averaged')
                cfg=configure(dim,moving,1000,steps=a.steps,output_interval=a.output_interval)
                if case=='hydraulic':
                    cfg['control']['has_hydraulic_diffusion']='yes'
                    cfg['mat'].update(porosity='[0.01]',hydraulic_perm='[1e-20]')
                if case=='averaged':
                    cfg['sim']['is_outputting_averaged_fields']='yes'
                    cfg['mesh']['quality_check_step_interval']=str(a.output_interval)
                label='{}-{}d'.format(case,dim)
                reference,_,baseline=run(label+'-cpu',cfg,executables['cpu'+suffix])
                if moving and not baseline['remeshes']:raise RuntimeError('Remesh case did not remesh: '+label)
                restart_reference=None
                restart_frame=a.steps//a.output_interval//2
                continuation=range(restart_frame+1,a.steps//a.output_interval+1)
                # Averaged output restarts reset the parent's averaging window;
                # use non-averaged MMG checkpoints for trajectory restart checks.
                if a.restart and case=='remesh':
                    cfg['sim'].update(is_restarting='yes',restarting_from_modelname=str(reference/'result'),
                                      restarting_from_frame=str(restart_frame))
                    restart_reference,_,_=run(label+'-cpu-restart',cfg,executables['cpu'+suffix])
                    for frame in continuation:
                        compare_fields(reference,restart_reference,frame,rtol=a.rtol)
                    cfg['sim']['is_restarting']='no'
                single=None
                for ranks in sorted(a.ranks):
                    current,log,timing=run(label+'-gpu'+str(ranks),cfg,executables['gpu'+suffix],ranks)
                    devices=device_records(log,ranks);checks=[]
                    for kind in ('save','chkpt'):
                        for frame in range(a.steps//a.output_interval+1):
                            checks.append(compare_fields(reference,current,frame,kind,a.rtol))
                            if single:compare_fields(single,current,frame,kind,a.rtol)
                    if timing['remeshes']!=baseline['remeshes']:raise RuntimeError('Remesh count differs: '+label)
                    if ranks==1:single=current
                    report['checks'].append(dict(case=label,ranks=ranks,devices=devices,timing=timing,comparisons=checks,
                                                 kernel_trace_lines=launches(log)[0]))
                    save();print(label,'ranks',ranks,'full physical outputs/checkpoints PASS',flush=True)
                    if restart_reference:
                        cfg['sim'].update(is_restarting='yes',restarting_from_modelname=str(current/'result'),
                                          restarting_from_frame=str(restart_frame))
                        resumed,resume_log,resume_timing=run(label+'-gpu'+str(ranks)+'-restart',cfg,
                                                             executables['gpu'+suffix],ranks)
                        resume_checks=[compare_fields(restart_reference,resumed,frame,kind,a.rtol)
                                       for kind in ('save','chkpt') for frame in continuation]
                        for frame in continuation:compare_fields(current,resumed,frame,rtol=a.rtol)
                        report['checks'].append(dict(case=label+'-restart',ranks=ranks,
                                                     devices=device_records(resume_log,ranks),timing=resume_timing,
                                                     comparisons=resume_checks,checkpoint_source=str(current)))
                        cfg['sim']['is_restarting']='no'
                        save();print(label,'ranks',ranks,'own checkpoint restart PASS',flush=True)
        # mesh.geometry_option 1 (run_mpi.configure_spherical). Two builds can mesh the curved
        # walls differently at the start (option 13 refines them with MMG), so the CPU and the
        # GPU runs both continue from the CPU run's first checkpoint, and every later output
        # and checkpoint is compared.
        if 'spherical' in a.cases:
            for name in SPHERICAL:
                dim,cfg=configure_spherical(name)
                if dim==3 and not a.cpu3d:continue
                suffix='' if dim==2 else '3d';label='spherical-'+name
                start,_,baseline=run(label+'-cpu-start',cfg,executables['cpu'+suffix])
                if not baseline['remeshes']:raise RuntimeError('Spherical case did not remesh: '+label)
                def restart_from(source,frame):
                    cfg['sim'].update(is_restarting='yes',restarting_from_modelname=str(source/'result'),
                                      restarting_from_frame=str(frame))
                restart_from(start,0)
                reference,reference_log,baseline=run(label+'-cpu',cfg,executables['cpu'+suffix])
                # A wall's top rise (|x| - R) and a displacement (x - coord0) are differences of
                # radius-sized values: both may differ by 1e-12 of R. Each remesh remaps coord0 with
                # barycentric weights that round to ~1e-13, so a displacement may differ by that
                # once per remesh before the frame (the chunk: 2.2, 6.9 and 9.8 um after 1, 2 and
                # 3 remeshes, its coordinates 4 nm apart). The surface
                # dh and its volume come from elevations that each carry R's rounding, 1e-9 m on
                # the Earth: a relative 1e-6 of them is a relief of a millimetre. The PT residual
                # force is what the iteration leaves below its threshold, which the order of the
                # device's sums changes: it is compared to a tenth of its largest value.
                far=1e-12*float(cfg['mesh']['outer_radius'])
                def tolerances(frame):
                    end=reference_log.find('Output # {},'.format(frame))
                    remeshed=reference_log[:end].count('Remeshing starts') if end>=0 else baseline['remeshes']
                    return {'side_prof_top_rise':(a.rtol,far),'displacement':(a.rtol,far*max(1,remeshed)),
                            'surface dh':(1e-6,0.0),'dv surface acc':(1e-6,0.0),
                            'PT residual force':(0.1,0.0)}
                # option 13 keeps each wall's side profile in the checkpoint: each GPU run resumes
                # from its own frame 2, against the CPU run's frame 2 resumed on the CPU
                restart_reference=None
                if a.restart and name not in ('annulus','shell'):
                    restart_from(reference,2)
                    restart_reference,_,_=run(label+'-cpu-restart',cfg,executables['cpu'+suffix])
                    for frame in (3,4):compare_fields(reference,restart_reference,frame,rtol=a.rtol)
                    restart_from(start,0)
                single=None
                for ranks in sorted(a.ranks):
                    current,log,timing=run(label+'-gpu'+str(ranks),cfg,executables['gpu'+suffix],ranks)
                    checks=[compare_fields(reference,current,frame,kind,a.rtol,tolerances=tolerances(frame))
                            for kind in ('save','chkpt') for frame in range(1,5)]
                    if single:
                        for kind in ('save','chkpt'):
                            for frame in range(1,5):
                                compare_fields(single,current,frame,kind,a.rtol,tolerances=tolerances(frame))
                    if timing['remeshes']!=baseline['remeshes']:raise RuntimeError('Remesh count differs: '+label)
                    if ranks==1:single=current
                    report['checks'].append(dict(case=label,ranks=ranks,devices=device_records(log,ranks),
                                                 timing=timing,comparisons=checks,
                                                 kernel_trace_lines=launches(log)[0]))
                    save();print(label,'ranks',ranks,'full physical outputs/checkpoints PASS',flush=True)
                    if restart_reference:
                        restart_from(current,2)
                        resumed,resume_log,resume_timing=run(label+'-gpu'+str(ranks)+'-restart',cfg,
                                                             executables['gpu'+suffix],ranks)
                        resume_checks=[compare_fields(restart_reference,resumed,frame,kind,a.rtol,
                                                      tolerances=tolerances(frame))
                                       for kind in ('save','chkpt') for frame in (3,4)]
                        for frame in (3,4):compare_fields(current,resumed,frame,rtol=a.rtol,tolerances=tolerances(frame))
                        report['checks'].append(dict(case=label+'-restart',ranks=ranks,
                                                     devices=device_records(resume_log,ranks),timing=resume_timing,
                                                     comparisons=resume_checks,checkpoint_source=str(current)))
                        restart_from(start,0)
                        save();print(label,'ranks',ranks,'own checkpoint restart PASS',flush=True)
    except Exception as error:
        report['failure']=str(error);save();raise
    report.update(completed=True,all_passed=True);save()
    print('Passed. Results:',target,flush=True)
    return 0


if __name__=='__main__':raise SystemExit(main())
