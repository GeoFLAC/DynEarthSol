#!/usr/bin/env python3
"""Check runs that sim.max_walltime or a signal stops before their end.

Usage: check_early_stop.py EXECUTABLE OUTPUT_DIRECTORY

1. SIGTERM, SIGINT and SIGUSR1 end the time loop after a step: a frame of the last step, exit 70
   and the reason in [runtime.end]. A restart from that frame writes the later frames byte for byte
   as a run that never stopped, with explicit steps, global velocity scaling, averaged output and PT.
   Each signal comes twice at once, as from GNU timeout.
2. sim.max_walltime ends a run before the limit, in the same way.
3. A stop after which no restart is possible exits with 71: without the markers in the frames, and
   with a walltime that ends in the isostasy adjustment. A signal there ends the process as if it
   had not been caught. Both write no frame.
4. A run that reaches its own end is not stopped early.
"""
import argparse
from concurrent.futures import ThreadPoolExecutor
import os
from pathlib import Path
import signal
import subprocess
import sys
import time

sys.path.insert(0, str(Path(__file__).resolve().parent))
from check_run_files import ISOSTASY, records, stages, write_case
from des_test_utils import read_config, run_des, runtime_key, write_config
from restart_every_frame import fields
from run_end_frames import frames

HERE = Path(__file__).resolve().parent
STOPPED, STOPPED_NO_RESTART = 70, 71
EVERY = 500      # steps between regular frames, and between mesh checks


def signal_run(exe, folder, name, signum, ready):
    """Starts folder/name.cfg, sends signum soon after ready() is true, waits: the exit status."""
    with (folder / f'{name}.log').open('w') as log:
        process = subprocess.Popen([str(exe), f'{name}.cfg'], cwd=folder, stdout=log, stderr=subprocess.STDOUT,
                                   env=dict(os.environ, OMP_NUM_THREADS='1'))
        try:
            for _ in range(2400):
                if ready():
                    break
                assert process.poll() is None, (folder / f'{name}.log').read_text()[-2000:]
                time.sleep(0.05)
            assert ready(), folder
            time.sleep(0.1)
            process.send_signal(signum)
            time.sleep(0.001)
            process.send_signal(signum)
            return process.wait(timeout=60)
        finally:
            process.kill()


def model(source, name, max_steps, every=EVERY, **changes):
    cfg = read_config(HERE / source)
    for key in ('max_time_in_yr', 'output_time_interval_in_yr'):
        cfg['sim'].pop(key, None)
    cfg['sim'].update(modelname=name, max_steps=str(max_steps), output_step_interval=str(every),
                      is_outputting_averaged_fields='no', has_marker_output='yes')
    cfg['mesh']['quality_check_step_interval'] = str(every)
    for key, value in changes.items():
        section, option = key.split('__')
        cfg[section][option] = str(value)
    return cfg


def check_continuation(exe, out, label, signum, source, every=EVERY, **changes):
    folder = out / label
    folder.mkdir(parents=True, exist_ok=True)
    write_config(folder / 'stopped.cfg', model(source, 'stopped', 10**8, every, **changes))
    # The second regular frame comes after the mesh check, and so the remesh, of the first.
    code = signal_run(exe, folder, 'stopped', signum, (folder / 'stopped.save.000002.vtkhdf').is_file)
    log = (folder / 'stopped.log').read_text()
    assert code == STOPPED and '[DES exit 70] stopped early' in log, (label, code, log[-2000:])
    [record] = records(folder, 'stopped')
    end = record['runtime.end']
    assert stages(record)['time_loop'] == 'passed', record
    assert (end['stopped_by'], end['exit_code']) == (f'signal {signum.name}', '70') and 'message' not in end, end
    assert f"Restart from frame {end['restart_frame']} to go on." in log, (label, log[-500:])
    written = frames(folder, 'stopped')
    last = int(end['restart_frame'])
    assert last == max(written), (label, last, written)
    step = written[last][0]
    assert step == int(end['last_step']) > 0, (label, step, end)
    assert int(end['remeshings']) > 0 or 'remesh' not in label, (label, end)

    # Two regular frames after the stop, from the restart and from a run that never stopped.
    until = (step // every + 2) * every
    # A run that waits for a full window holds its first frame after the restart back.
    compared = (until,) if 'sim__is_waiting_for_full_window' in changes else (until - every, until)
    run_des(exe, folder, 'whole', model(source, 'whole', until, every, **changes), timeout=300)
    run_des(exe, folder, 'resumed', model(source, 'resumed', until, every, sim__is_restarting='yes',
                                          sim__restarting_from_modelname='stopped',
                                          sim__restarting_from_frame=last, **changes), timeout=300)
    by_step = {name: {s: f for f, (s, _) in frames(folder, name).items()} for name in ('whole', 'resumed')}
    for s in compared:
        a, b = (fields(folder, name, by_step[name][s], False) for name in ('whole', 'resumed'))
        # The first frame lacks the averages of the window that the stop cut, dt_sec being one.
        cut = ('averaged', 'dt_sec') if 'averaged' in label and s < until else ()
        diff = sorted(k for k in a.keys() | b.keys()
                      if not runtime_key(k) and not any(c in k for c in cut) and a.get(k) != b.get(k))
        assert not diff, (label, step, s, diff[:8])
    return f'{label}: stopped at step {step}, equal at step {" and ".join(map(str, compared))}'


def check_walltime(exe, out):
    folder = out / 'walltime'
    limit = 3
    result = run_des(exe, folder, 'run', model('2d-ep-irregular.cfg', 'run', 10**8, sim__max_walltime='00:00:03'),
                     check=False)
    end = records(folder)[0]['runtime.end']
    assert (result.returncode, end['stopped_by']) == (STOPPED, 'walltime'), (result.returncode, end)
    # Loose: on a loaded machine a step can take longer than the reserve.
    assert limit / 3 < float(end['wall_time_sec']) < 2 * limit, end
    assert frames(folder, 'run')[max(frames(folder, 'run'))][0] == int(end['last_step']), end
    return f"walltime: ended after {end['wall_time_sec']} of {limit} s"


def check_no_restart(exe, out):
    folder = out / 'no-markers'
    result = run_des(exe, folder, 'run', model('2d-ep-irregular.cfg', 'run', 10**8, sim__max_walltime='00:00:01',
                                               sim__has_marker_output='no'), check=False)
    end = records(folder)[0]['runtime.end']
    assert result.returncode == STOPPED_NO_RESTART and 'has_marker_output' in end['message'], (result.returncode, end)
    assert 'restart_frame' not in end, end

    folder = out / 'adjustment-walltime'
    write_case(folder, {**ISOSTASY, 'sim__max_walltime': '0-00:00:01'})
    result = run_des(exe, folder, 'run', None, check=False)
    [record] = records(folder)
    assert result.returncode == STOPPED_NO_RESTART, (result.returncode, result.stdout[-2000:])
    assert stages(record) == {'input': 'passed', 'setup': 'passed', 'adjust': 'failed'}, record
    assert record['runtime.end']['stopped_by'] == 'walltime' and record['runtime.end']['exit_code'] == '71', record
    assert not list(folder.glob('*.vtkhdf*')), folder

    for signum in (signal.SIGTERM, signal.SIGUSR1):
        folder = out / f'adjustment-{signum.name}'
        write_case(folder, ISOSTASY)
        manifest = folder / 'run.manifest'
        code = signal_run(exe, folder, 'run', signum,
                          lambda: manifest.is_file() and 'setup = passed' in manifest.read_text())
        [record] = records(folder)
        assert code == -signum, (code, signum)
        assert stages(record) == {'input': 'passed', 'setup': 'passed', 'adjust': 'failed'}, record
        assert record['runtime.end']['stopped_by'] == f'signal {signum.name}', record
        assert 'exit_code' not in record['runtime.end'] and not list(folder.glob('*.vtkhdf*')), record
    return 'stops without a restart passed'


def check_own_end(exe, out):
    folder = out / 'own-end'
    run_des(exe, folder, 'run', model('2d-ep-irregular.cfg', 'run', EVERY, sim__max_walltime='10-00:00:00'))
    assert records(folder)[0]['runtime.end']['stopped_by'] == 'max_steps'
    return 'a run with a far limit ends at max_steps'


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument('executable', type=Path)
    parser.add_argument('output', type=Path)
    parser.add_argument('--jobs', type=int, default=2)
    args = parser.parse_args()
    # A shell script makes its background jobs ignore SIGINT, and DES keeps that: undo it for the runs.
    signal.signal(signal.SIGINT, signal.default_int_handler)
    exe, out = args.executable.resolve(), args.output.resolve()
    ep = '2d-ep-irregular.cfg'
    checks = [
        (check_continuation, 'explicit', signal.SIGTERM, ep, {}),
        (check_continuation, 'velocity-scaling', signal.SIGINT, ep, dict(control__use_global_velocity_scaling='yes')),
        (check_continuation, 'averaged', signal.SIGUSR1, ep, dict(sim__is_outputting_averaged_fields='yes')),
        (check_continuation, 'averaged-full-window', signal.SIGUSR1, ep,
         dict(sim__is_outputting_averaged_fields='yes', sim__is_waiting_for_full_window='yes')),
        # MMG sets the handlers of SIGTERM and SIGINT itself. In the last case most of the time is
        # spent in it, so the signal comes there.
        (check_continuation, 'remeshed-TERM', signal.SIGTERM, ep, dict(mesh__min_quality='0.99')),
        (check_continuation, 'remeshed-INT', signal.SIGINT, ep, dict(mesh__min_quality='0.99')),
        (check_continuation, 'in-remesh', signal.SIGTERM, ep, dict(every=5, mesh__min_quality='0.99')),
        (check_continuation, 'PT', signal.SIGTERM, 'pt_dynamic_restart.cfg', dict(every=20)),
        (check_walltime,), (check_no_restart,), (check_own_end,),
    ]
    with ThreadPoolExecutor(args.jobs) as pool:
        runs = [pool.submit(c[0], exe, out, *c[1:4], **(c[4] if len(c) > 4 else {})) for c in checks]
        for r in runs:
            print(r.result(), flush=True)


if __name__ == '__main__':
    main()
