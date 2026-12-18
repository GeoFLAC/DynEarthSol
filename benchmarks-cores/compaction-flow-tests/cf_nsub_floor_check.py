"""Subcycle cost floor check (cf-t0 item 37, benchmarks-cores/compaction-flow-tests/test-cf-phi-trigger-tiny.cfg).

mesh.mmg_compaction_nsub_target caps the melt refinement where the element's pf diffusion would need more than about
n_t substeps. Its diffusivity must be taken before remesh() frees var.mat (a null dereference at the first remesh
otherwise). This runs phi-trigger-tiny with the floor at DES_NSUB_TARGET (1: strong enough to bind on this case)
and mesh.meshing_verbosity = 0, and compares it with the floor-off run that cf-t0 made just before
(benchmarks-cores/cf-phi-trigger-test). Checks:
    the run completes, through the remesh at step 0 and the melt-change remeshes
    every remesh prints an [nsub-floor] line, and at least one holds elements (measured 23, 18, 20 of 46-74)
    the last frame has fewer elements than the floor-off run (measured 3173 against 3249)

Run from the DynEarthSol/ root with a python carrying h5py, after the floor-off phi-trigger-tiny run:
    DES_EXE=dynearthsol2d python benchmarks-cores/compaction-flow-tests/cf_nsub_floor_check.py
The run goes to benchmarks-cores/cf-nsub-floor-check/. DES_JSON=1 writes
benchmarks-cores/cf_nsub_floor_check_cf-phi-trigger-test.json and exits 0/1.
"""
import glob
import json
import os
import re
import subprocess
import sys

import h5py

EXE = os.path.abspath(os.environ.get('DES_EXE', 'dynearthsol2d'))
JSON_MODE = os.environ.get('DES_JSON', '') == '1'
N_T = float(os.environ.get('DES_NSUB_TARGET', '1'))
REF = 'benchmarks-cores/cf-phi-trigger-test'
CFG = 'benchmarks-cores/compaction-flow-tests/test-cf-phi-trigger-tiny.cfg'
RUN_DIR = 'benchmarks-cores/cf-nsub-floor-check'
RUN = 'cf-nsub-floor-test'


def floor_cfg(text):
    assert re.search(r'^modelname = cf-phi-trigger-test\s*$', text, re.M), 'phi-trigger-tiny: modelname changed'
    assert re.search(r'^mmg_metric_refine_phi = yes\s*$', text, re.M), 'phi-trigger-tiny: no melt refinement'
    assert not re.search(r'^\s*(mmg_compaction_nsub_target|meshing_verbosity)\s*=', text, re.M), 'phi-trigger-tiny sets them'
    assert text.count('[mesh]\n') == 1, 'phi-trigger-tiny: [mesh] not found once'
    text = text.replace('modelname = cf-phi-trigger-test', f'modelname = {RUN}')
    return text.replace('[mesh]\n', f'[mesh]\nmmg_compaction_nsub_target = {N_T:g}\nmeshing_verbosity = 0\n')


def last_nelem(prefix):
    frames = sorted(glob.glob(f'{prefix}.save.*.vtkhdf'))
    assert frames, f'no frames {prefix}.save.*.vtkhdf'
    with h5py.File(frames[-1], 'r') as h:
        return int(h['VTKHDF/grid/NumberOfCells'][0])


def main():
    os.makedirs(RUN_DIR, exist_ok=True)
    for f in glob.glob(f'{RUN_DIR}/{RUN}.*'):
        os.remove(f)
    with open(CFG) as f:
        cfg = floor_cfg(f.read())
    with open(f'{RUN_DIR}/{RUN}.cfg', 'w') as f:
        f.write(cfg)
    with open(f'{RUN_DIR}/{RUN}.runlog', 'w') as log:
        rc = subprocess.run([EXE, f'{RUN}.cfg'], cwd=RUN_DIR, stdout=log, stderr=subprocess.STDOUT).returncode
    with open(f'{RUN_DIR}/{RUN}.runlog') as f:
        text = f.read()
    n_remesh = len(re.findall(r'Remeshing starts', text))
    held = [int(h) for h in re.findall(r'\[nsub-floor\] (\d+) of \d+ melt-refined', text)]
    m = {'rc': rc, 'remeshes': n_remesh, 'held': held}
    m['nelem_floor'] = last_nelem(f'{RUN_DIR}/{RUN}') if rc == 0 else -1
    m['nelem_ref'] = last_nelem(REF)
    ok = {'completes': rc == 0,
          'line_per_remesh': n_remesh > 0 and len(held) == n_remesh,
          'binds': max(held, default=0) > 0,
          'coarser': 0 < m['nelem_floor'] < m['nelem_ref']}
    print(f'nsub floor check: mmg_compaction_nsub_target = {N_T:g} on phi-trigger-tiny')
    print(f'  exit code                 = {rc}  {"ok" if ok["completes"] else "FAIL"}')
    print(f'  remeshes / [nsub-floor]   = {n_remesh} / {len(held)}  {"ok" if ok["line_per_remesh"] else "FAIL"}')
    print(f'  held per remesh           = {held}  {"ok" if ok["binds"] else "FAIL"}')
    print(f'  elements floor / off      = {m["nelem_floor"]} / {m["nelem_ref"]}  {"ok" if ok["coarser"] else "FAIL"}')
    passed = all(ok.values())
    print('PASS' if passed else 'FAIL')
    if JSON_MODE:
        out = 'benchmarks-cores/cf_nsub_floor_check_cf-phi-trigger-test.json'
        with open(out, 'w') as f:
            json.dump({'pass': passed, 'checks': ok, 'metrics': m}, f, indent=1)
        print(f'verdict -> {out}')
    return 0 if passed else 1


if __name__ == '__main__':
    sys.exit(main())
