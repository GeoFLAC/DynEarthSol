"""Check that the stress kernel reports rejected elements, including on GPUs."""
import sys
from pathlib import Path

from des_test_utils import run_des
from mpi.run_mpi import rejected_return_config


if __name__ == '__main__':
    exe, folder = sys.argv[1:]
    run = run_des(exe, Path(folder), 'model', rejected_return_config(), check=False)
    if (run.returncode != 54 or run.stdout.count('no admissible Mohr-Coulomb return') != 1
            or 'in 2 elements at step 7.' not in run.stdout or 'First element 7:' not in run.stdout):
        raise RuntimeError(run.stdout[-1000:])
    print('PASS rejected plastic return')
