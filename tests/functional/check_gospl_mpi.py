#!/usr/bin/env python3
"""Check a coupled run of an MPI build of DES against the serial build, and its exact restart.

    check_gospl_mpi.py EXE_MPI OUT [--serial EXE] [--mpiexec 'mpirun --oversubscribe']

Activate the gospl environment first. EXE_MPI needs a build with usempi=1 usegospl=1, EXE one
with usegospl=1 (3D). The case is that of check_gospl.py, with a remesh in step 100. It must have

- the same frames for one GoSPL rank on any number of DES ranks as in the serial build;
- the same frames for two GoSPL ranks on any number of DES ranks. GoSPL's own result depends on its number
  of ranks, so the surface must only stay close to that of one rank;
- the same frames after a restart, before the first coupling, between two couplings and after a
  remesh, also on another number of DES ranks. It must not warn that it does not restore GoSPL;
- the same frames after a stop by SIGUSR1, with exit 70, and a restart.

A restart must stop with exit 22 on another number of GoSPL ranks, with a damaged state of GoSPL or
without it, unless control.gospl_allow_inexact_restart allows GoSPL to start again. DES must stop
with exit 53 when GoSPL's processes die, and with an error without run_coupled.py.
"""
import argparse
import os
from pathlib import Path
import re
import shlex
import shutil
import signal
import subprocess
import sys
import time

import numpy as np

from check_gospl import EXAMPLE, FRAME, MESH_WARNING, WARNING, configuration
from des_test_utils import checkpoint_arrays, fields, physical_differences, run_des, write_config

LAUNCHER = Path(__file__).resolve().parents[2]/'gospl_driver/run_coupled.py'
YAML = 'gospl_config_gaussian_weakzone_3D.yml'
LAST = 300//FRAME       # frame
STATE = 'gospl state'   # the serial build does not save GoSPL's state


def prepare(folder, name, **sim):
    """Writes the case with the changes to its sim section into a new folder."""
    folder.mkdir()
    gospl = (EXAMPLE/YAML).read_text()
    assert gospl.count('hillslopeKa: 1.0e-2') == 1
    (folder/YAML).write_text(gospl.replace('hillslopeKa: 1.0e-2', 'hillslopeKa: 1.0e+4'))
    cfg = configuration()
    cfg['mesh']['min_quality'] = '.6'       # remeshes in step 100
    allow = sim.pop('allow', False)
    cfg['sim'].update(modelname=name, **sim)
    if allow:
        cfg['control']['gospl_allow_inexact_restart'] = 'yes'
    return cfg


class Runs:
    def __init__(self, args):
        self.exe, self.out, self.mpiexec = args.exe.resolve(), args.out.resolve(), shlex.split(args.mpiexec)

    def coupled(self, name, des, gospl, before=None, stop_after=None, **sim):
        """Runs the case on des and gospl ranks. before is Python code for GoSPL's processes. After the
        frame stop_after, the launcher gets SIGUSR1."""
        folder = self.out/name
        write_config(folder/'run.cfg', prepare(folder, 'run', **sim))
        command = [sys.executable, str(LAUNCHER), '-n', str(gospl), '--gospl-mpiexec',
                   shlex.join([str(Path(sys.executable).parent/'mpiexec'), '--oversubscribe', '--bind-to', 'none'])]
        if before:
            (folder/'sitecustomize.py').write_text(before)
            command += ['--gospl-env', f'PYTHONPATH={os.environ.get("GOSPL_EXT_DIR", Path.home()/"opt/gospl_extensions")}'
                        f'/cpp_interface:{folder}']
        command += ['--', *self.mpiexec, '-n', str(des), str(self.exe), 'run.cfg']
        with (folder/'run.log').open('w') as log:
            process = subprocess.Popen(command, cwd=folder, stdout=log, stderr=log,
                                       env=dict(os.environ, OMP_NUM_THREADS='1'))
            try:
                if stop_after is not None:
                    while process.poll() is None and not (folder/f'run.save.{stop_after:06d}.vtkhdf').is_file():
                        time.sleep(.05)
                    process.send_signal(signal.SIGUSR1)
                result = subprocess.CompletedProcess(command, process.wait(timeout=300))
            finally:
                process.terminate()
        result.stdout = (folder/'run.log').read_text()
        return result

    def completed(self, *args, **kwargs):
        result = self.coupled(*args, **kwargs)
        assert result.returncode == 0, (args, result.stdout[-1500:])
        return result.stdout

    def same(self, a, b, frames, state=True):
        for frame in frames:
            one, other = (fields(self.out/name/f'run.save.{frame:06d}') for name in (a, b))
            if not state:
                one, other = ({k: v for k, v in values.items() if STATE not in k} for values in (one, other))
            different = physical_differences(one, other)
            assert not different, (a, b, frame, different)
        print(f'{a} = {b}: {len(frames)} equal frames', flush=True)

    def surface(self, name, frame):
        name = self.out/name/f'run.save.{frame:06d}'
        return checkpoint_arrays(name, ('gospl coupling surface',))['gospl coupling surface'].reshape(-1, 3)[:, 2]


def check_ranks(runs, serial):
    frames = range(LAST + 1)
    log = runs.completed('des1-gospl1', 1, 1)
    assert log.count('Remeshing starts') == 1
    runs.completed('des3-gospl1', 3, 1)
    runs.same('des1-gospl1', 'des3-gospl1', frames)
    if serial:
        os.environ['PYTHONPATH'] = os.pathsep.join(filter(None, (
            str(Path(os.environ.get('GOSPL_EXT_DIR', Path.home()/'opt/gospl_extensions'))/'cpp_interface'),
            os.environ.get('PYTHONPATH'))))
        run_des(serial, runs.out/'serial', 'run', prepare(runs.out/'serial', 'run'))
        runs.same('serial', 'des3-gospl1', frames, state=False)
    runs.completed('des2-gospl2', 2, 2)
    runs.completed('des3-gospl2', 3, 2)
    runs.same('des2-gospl2', 'des3-gospl2', frames)
    # Before the remesh, which may make another mesh
    one, two = runs.surface('des1-gospl1', 3), runs.surface('des2-gospl2', 3)
    error, height = np.abs(one - two).max(), np.ptp(one)
    print(f'two GoSPL ranks for one: {error:.2g} m of {height:.3g} m of relief')
    assert error < 1e-3*height      # 7e-5 with GoSPL 2026.7.14


def restart(runs, name, des, gospl, frame, source='des2-gospl2', **sim):
    return runs.coupled(name, des, gospl, is_restarting='yes', restarting_from_modelname=str(runs.out/source/'run'),
                        restarting_from_frame=str(frame), **sim)


def check_restart(runs):
    for frame, des in ((1, 2), (3, 1), (5, 3)):     # steps 25, 75 and 125
        name = f'restart{frame}-des{des}'
        result = restart(runs, name, des, 2, frame)
        assert result.returncode == 0, result.stdout[-1500:]
        assert not WARNING.search(result.stdout) and not MESH_WARNING.search(result.stdout), 'warns of lost state'
        runs.same('des2-gospl2', name, range(frame + 1, LAST + 1))


def check_early_stop(runs):
    frame = 3       # of step 75, so that the stop comes after the coupling in step 50
    result = runs.coupled('stopped', 2, 2, stop_after=frame)
    assert result.returncode == 70, (result.returncode, result.stdout[-1500:])
    manifest = (runs.out/'stopped/run.manifest').read_text()
    last = int(re.search(r'^restart_frame = (\d+)$', manifest, re.M)[1])
    step = int(re.search(r'^last_step = (\d+)$', manifest, re.M)[1])
    result = restart(runs, 'resumed', 3, 2, last, source='stopped')
    assert result.returncode == 0, result.stdout[-1500:]
    # The frame of a stop between two regular frames is one more, so the later ones have a number that is one
    # higher. The stop can also come in step 100, which has a regular frame.
    extra = 1 if step%FRAME else 0
    later = range(last + 1 - extra, LAST + 1)
    for n in later:
        different = physical_differences(fields(runs.out/f'des2-gospl2/run.save.{n:06d}'),
                                         fields(runs.out/f'resumed/run.save.{n + extra:06d}'))
        assert not different, (step, n, different)
    print(f'stopped at step {step} and resumed: {len(later)} equal frames', flush=True)


def check_refusals(runs):
    end = str(3*FRAME + 1)
    result = restart(runs, 'other-ranks', 1, 1, 3, max_steps=end)
    assert result.returncode == 22 and 'is of 2 GoSPL ranks' in result.stdout, result.stdout[-1500:]
    result = restart(runs, 'other-ranks-allowed', 1, 1, 3, max_steps=end, allow=True)
    assert result.returncode == 0 and WARNING.search(result.stdout), result.stdout[-1500:]

    copy = runs.out/'copy'
    copy.mkdir()
    shutil.copyfile(runs.out/'des2-gospl2/run.save.000003.vtkhdf', copy/'run.save.000003.vtkhdf')
    result = restart(runs, 'no-state', 1, 2, 3, source='copy', max_steps=end)
    assert result.returncode == 22 and 'gospl_allow_inexact_restart' in result.stdout, result.stdout[-1500:]
    state = copy/'run.save.000003.gospl'
    shutil.copytree(runs.out/'des2-gospl2/run.save.000003.gospl', state)
    with (state/'rank-0001.pkl').open('ab') as stream:
        stream.write(b'x')
    result = restart(runs, 'damaged', 1, 2, 3, source='copy', max_steps=end)
    assert result.returncode == 22 and 'is damaged' in result.stdout, result.stdout[-1500:]
    print("restarts without GoSPL's state: stop, or warn if allowed")


def check_failures(runs):
    # One GoSPL rank ends in the run.
    dies = ("import os, threading\nif os.environ.get('OMPI_COMM_WORLD_RANK', os.environ.get('PMI_RANK')) == '1':\n"
            "    threading.Timer(6, lambda: os._exit(1)).start()\n")
    result = runs.coupled('gospl-dies', 2, 2, before=dies)
    assert result.returncode == 53, (result.returncode, result.stdout[-1500:])
    folder = runs.out/'no-launcher'
    write_config(folder/'run.cfg', prepare(folder, 'run'))
    result = subprocess.run([*runs.mpiexec, '-n', '2', str(runs.exe), 'run.cfg'], cwd=folder, timeout=60,
                            stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)
    assert result.returncode and 'run_coupled.py' in result.stdout, result.stdout[-1500:]
    print('GoSPL dies, or was not started: DES stops')


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument('exe', type=Path)
    parser.add_argument('out', type=Path)
    parser.add_argument('--serial', type=Path)
    parser.add_argument('--mpiexec', default='mpirun --oversubscribe --bind-to none', help='starts DES (default: %(default)s)')
    arguments = parser.parse_args()
    arguments.out.mkdir(parents=True, exist_ok=False)
    all_runs = Runs(arguments)
    check_ranks(all_runs, arguments.serial and arguments.serial.resolve())
    check_restart(all_runs)
    check_early_stop(all_runs)
    check_refusals(all_runs)
    check_failures(all_runs)
