#!/usr/bin/env python3
"""Check that benchmarks-cores/compare.py refuses NaN and Inf, also the same ones in both runs.

Usage: check_compare_nan.py EXECUTABLE OUTPUT_DIRECTORY
"""
from pathlib import Path
import shutil
import subprocess
import sys

import h5py

from des_test_utils import read_config, run_des

HERE = Path(__file__).resolve().parent
COMPARE = HERE.parents[1] / 'benchmarks-cores' / 'compare.py'


def with_stress(run, name, value):
    """A copy of the folder run in which the last frame has value in its stress."""
    folder = shutil.copytree(run, run.parent / name)
    with h5py.File(sorted(folder.glob('run.save.*.vtkhdf'))[-1], 'r+') as f:
        paths = []
        f.visit(lambda path: paths.append(path) if path.endswith('/stress') else None)
        assert len(paths) == 1, paths
        f[paths[0]][0, 0] = value
    return folder


def main(exe, out):
    cfg = read_config(HERE / 'plane_strain_elastic' / 'plane_strain_elastic.cfg')
    cfg['sim'].update(modelname='run', has_marker_output='yes')
    clean = Path(out).resolve() / 'clean'
    run_des(exe, clean, 'run', cfg)
    corrupt = {value: with_stress(clean, value, float(value)) for value in ('nan', 'inf')}
    for what in '--all', '1':
        for old, new, expect in ((clean, clean, 0), (clean, corrupt['nan'], 1),
                                 (corrupt['nan'], corrupt['nan'], 1), (corrupt['inf'], corrupt['inf'], 1)):
            done = subprocess.run([sys.executable, str(COMPARE), str(old / 'run'), str(new / 'run'), what],
                                  text=True, stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
            assert done.returncode == expect and ('NaN/Inf' in done.stdout) == bool(expect), \
                f'{old.name} against {new.name}, {what}: exit {done.returncode}, not {expect}\n{done.stdout}'


if __name__ == '__main__':
    main(*sys.argv[1:])
