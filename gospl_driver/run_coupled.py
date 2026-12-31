#!/usr/bin/env python3
"""Run an MPI build of DES (usempi=1 usegospl=1) with GoSPL on MPI ranks of its own.

    run_coupled.py [options] -- mpirun -n 3 dynearthsol3d.mpi model.cfg

Everything after -- starts DES. Run this with the Python of the gospl environment, in the folder of the
model, on the host of DES's rank 0. DES and GoSPL take turns, but each needs a slot for each of its
ranks. GoSPL writes to gospl-worker.log. The exit code is that of the DES command. SIGUSR1 goes on to
that command, and through Open MPI's mpirun to DES, which then stops with a frame (exit code 70).
"""
import argparse
import os
from pathlib import Path
import shlex
import signal
import subprocess
import sys
import tempfile
import time

HERE = Path(__file__).resolve().parent
EXTENSIONS = os.environ.get('GOSPL_EXT_DIR', '~/opt/gospl_extensions')
GRACE = 10      # s, for the processes to end by themselves


def arguments():
    # Not resolved: a link in the bin folder of an environment tells Python which one it is.
    python = Path(sys.executable)
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument('-n', '--gospl-ranks', type=int, default=1, help='MPI ranks of GoSPL (default: 1)')
    parser.add_argument('--gospl-mpiexec', default=f'{shlex.quote(str(python.parent/"mpiexec"))} --bind-to none',
                        help="the MPI launcher of GoSPL's environment and its options, without -n (default: %(default)s)")
    parser.add_argument('--gospl-python', default=str(python), help='default: the Python that runs this script')
    parser.add_argument('--gospl-extensions', type=Path, default=Path(EXTENSIONS).expanduser(),
                        help='the gospl_extensions checkout (default: GOSPL_EXT_DIR or %(default)s)')
    parser.add_argument('--gospl-env', action='append', default=[], metavar='NAME=VALUE',
                        help='set an environment variable for GoSPL only; can be repeated')
    parser.add_argument('--log', type=Path, default=Path('gospl-worker.log'), help='default: %(default)s')
    parser.add_argument('des', nargs='+', help='the command that starts DES')
    args = parser.parse_args()
    if args.gospl_ranks < 1:
        parser.error('--gospl-ranks must be at least 1')
    if not all('=' in setting for setting in args.gospl_env):
        parser.error('--gospl-env needs NAME=VALUE')
    args.interface = args.gospl_extensions/'cpp_interface'
    if not (args.interface/'gospl_python_interface.py').is_file():
        parser.error(f'no gospl_extensions in {args.gospl_extensions}; set --gospl-extensions')
    return args


def start_gospl(args, socket, log):
    env = dict(os.environ, DES_GOSPL_SOCKET=socket, PYTHONUNBUFFERED='1')
    env.setdefault('OPENBLAS_NUM_THREADS', '1')
    env['PYTHONPATH'] = os.pathsep.join(filter(None, (str(args.interface), env.get('PYTHONPATH'))))
    env.update(setting.split('=', 1) for setting in args.gospl_env)
    command = [*shlex.split(args.gospl_mpiexec), '-n', str(args.gospl_ranks), args.gospl_python,
               str(HERE/'gospl_worker.py')]
    return subprocess.Popen(command, env=env, stdin=subprocess.DEVNULL, stdout=log, stderr=log,
                            start_new_session=True)


def stop(process):
    """Ends a process and those that it started."""
    if process is None or process.poll() is not None:
        return
    for kill in (signal.SIGTERM, signal.SIGKILL):
        os.killpg(process.pid, kill)
        try:
            process.wait(GRACE)
            return
        except subprocess.TimeoutExpired:
            pass


def run(args, socket, log):
    gospl = des = None
    try:
        gospl = start_gospl(args, socket, log)
        while not os.path.exists(socket):
            if gospl.poll() is not None:
                print(f"GoSPL's processes did not start; see {args.log}", file=sys.stderr)
                return 53       # EXIT_RUNTIME_GOSPL
            time.sleep(.05)
        des = subprocess.Popen(args.des, env=dict(os.environ, DES_GOSPL_SOCKET=socket), start_new_session=True)
        signal.signal(signal.SIGUSR1, lambda number, frame: des.send_signal(number))
        code = des.wait()
        # The socket is closed now, or never opened if DES stopped before it reached GoSPL.
        try:
            left = gospl.wait(GRACE)
        except subprocess.TimeoutExpired:
            left = 0
        if code == 0 and left:
            print(f"GoSPL's processes failed after the run; see {args.log}", file=sys.stderr)
            return 53
        return code if code >= 0 else 128 - code
    finally:
        stop(des)
        stop(gospl)


def main():
    args = arguments()
    # Ctrl-C and a scheduler's SIGTERM must end both.
    signal.signal(signal.SIGTERM, lambda number, frame: sys.exit(128 + number))
    # The folder is of this user alone, and its path is short: a socket allows about 100 characters.
    with tempfile.TemporaryDirectory(prefix='des-gospl-', dir='/tmp') as folder, args.log.open('w') as log:
        try:
            return run(args, os.path.join(folder, 'socket'), log)
        except KeyboardInterrupt:
            return 128 + signal.SIGINT


if __name__ == '__main__':
    sys.exit(main())
