#!/usr/bin/env python3
"""Check that DES accepts the cfg files of the examples and the benchmarks.

    check_example_cfgs.py EXE

Runs EXE --validate, which writes no file, on each cfg of its dimension that git tracks. A cfg that
needs GWB or GoSPL stops with exit 31 in a build without it: it is listed as not checked.
"""
from pathlib import Path
import re
import subprocess
import sys

ROOT = Path(__file__).resolve().parents[2]
FOLDERS = ('examples', 'benchmarks', 'benchmarks-cores', 'gospl_driver/examples')
IN_3D = ('okada_base.cfg', 'kenner_and_segall.cfg')     # 3D, without 3d in the path
NOT_DES = ('benchmarks/prescribed_slip_okada/maxwell/plane-strain.cfg',)    # of PyLith
UNSUPPORTED = 31


def main():
    exe = Path(sys.argv[1]).resolve()
    ndims = 3 if '3d' in exe.name else 2
    # CI's container runs git as another user than the owner of the files.
    tracked = subprocess.run(['git', '-c', f'safe.directory={ROOT}', 'ls-files', '--', *(f'{f}/*.cfg' for f in FOLDERS)],
                             cwd=ROOT, text=True, stdout=subprocess.PIPE, check=True).stdout.split()
    accepted, failed = 0, 0
    for name in tracked:
        path = ROOT/name
        in_3d = '3d' in name or path.name in IN_3D
        # A script fills the __KEYS__ of a template.
        if in_3d != (ndims == 3) or name in NOT_DES or re.search(r'__[A-Z_]+__', path.read_text()):
            continue
        result = subprocess.run([str(exe), path.name, '--validate'], cwd=path.parent, text=True,
                                stdout=subprocess.PIPE, stderr=subprocess.STDOUT, timeout=60)
        if result.returncode == UNSUPPORTED:
            print(f'not checked, needs another build: {name}')
        elif result.returncode:
            failed += 1
            print(f'FAIL, exit code {result.returncode}: {name}\n{result.stdout[-1000:]}')
        else:
            accepted += 1
    assert accepted, f'no {ndims}D cfg was checked'
    print(f'{accepted} cfg files are valid in {ndims}D, {failed} are not')
    return 1 if failed else 0


if __name__ == '__main__':
    raise SystemExit(main())
