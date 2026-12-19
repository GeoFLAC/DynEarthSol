"""Water-loading invariance check (cf-t0 item 36, benchmarks-cores/compaction-flow-tests/test-cf-kitchen-tiny.cfg).

A uniform water layer on a flat surface adds the same pressure p_w = rho_w g h_w to the solid stress and to the
pore fluid, so the effective stress, and with it the flow, does not change (Terzaghi). This runs kitchen-tiny under
DES_WATER_DEPTH m of water (bc.has_water_loading = yes, control.surf_base_level = depth) and compares its last frame
with the dry kitchen-tiny run that cf-t0 made just before (benchmarks-cores/cf-kitchen-tiny-test). Checks:
    same step count and mesh (the wet run must not remesh where the dry one does not)
    pf elem: wet - dry = p_w everywhere, max |wet - dry - p_w| / p_w <= DES_PF_TOL (1e-4; measured 1.7e-6)
    compaction pressure, velocity solid, darcy flux: max |wet - dry| / max |dry| <= DES_FLOW_TOL (1e-4; measured
    6e-7, 1.4e-6, 8e-6)
A fluid datum without the water head gives O(1) misfits in all three and 128 steps against 46.

Run from the DynEarthSol/ root with a python carrying h5py+numpy, after the dry kitchen-tiny run:
    DES_EXE=dynearthsol2d python benchmarks-cores/compaction-flow-tests/cf_water_check.py
The wet run goes to benchmarks-cores/cf-water-check/. DES_JSON=1 writes
benchmarks-cores/cf_water_check_cf-kitchen-tiny-test.json and exits 0/1.
"""
import glob
import json
import os
import re
import subprocess
import sys

import h5py
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..'))
from Dynearthsol import record_name  # either name of a renamed record (old pins)
import numpy as np

EXE = os.path.abspath(os.environ.get('DES_EXE', 'dynearthsol2d'))
JSON_MODE = os.environ.get('DES_JSON', '') == '1'
DEPTH = float(os.environ.get('DES_WATER_DEPTH', '1000'))
PF_TOL = float(os.environ.get('DES_PF_TOL', '1e-4'))
FLOW_TOL = float(os.environ.get('DES_FLOW_TOL', '1e-4'))
DRY = 'benchmarks-cores/cf-kitchen-tiny-test'
CFG = 'benchmarks-cores/compaction-flow-tests/test-cf-kitchen-tiny.cfg'
WET_DIR = 'benchmarks-cores/cf-water-check'
WET = 'cf-kitchen-wet-test'
RHO_W, G = 1030.0, 9.81    # bc.sea_water_density default; the cfg's gravity (asserted below)


def wet_cfg(text):
    assert re.search(r'^gravity = 9\.81\s*$', text, re.M), 'kitchen-tiny: gravity is no longer 9.81'
    assert re.search(r'^modelname = cf-kitchen-tiny-test\s*$', text, re.M), 'kitchen-tiny: modelname changed'
    assert text.count('has_water_loading = no') == 1, 'kitchen-tiny: has_water_loading = no not found once'
    assert not re.search(r'^\s*(surf_base_level|sea_water_density)\s*=', text, re.M), 'kitchen-tiny sets the sea'
    text = text.replace('modelname = cf-kitchen-tiny-test', f'modelname = {WET}')
    text = text.replace('has_water_loading = no', 'has_water_loading = yes')
    head = re.search(r'^\[control\][^\n]*\n', text, re.M)
    assert head, 'kitchen-tiny: no [control] section'
    return text[:head.end()] + f'surf_base_level = {DEPTH}\n' + text[head.end():]


def last_frame(prefix):
    frames = sorted(glob.glob(f'{prefix}.save.*.vtkhdf'))
    assert frames, f'no frames {prefix}.save.*.vtkhdf'
    return frames[-1]


def read(path):
    with h5py.File(path, 'r') as h:
        g = h['VTKHDF/grid']
        out = {n: g[s][n][()].astype(float) for s in ('CellData', 'PointData') for n in g[s]
               if n in ('fluid pressure', 'compaction pressure', 'velocity solid', 'darcy flux')}
        out['steps'] = int(g['FieldData/steps'][0])
    return out


def main():
    os.makedirs(WET_DIR, exist_ok=True)
    for f in glob.glob(f'{WET_DIR}/{WET}.*'):
        os.remove(f)
    with open(CFG) as f:
        cfg = wet_cfg(f.read())
    with open(f'{WET_DIR}/{WET}.cfg', 'w') as f:
        f.write(cfg)
    with open(f'{WET_DIR}/{WET}.runlog', 'w') as log:
        rc = subprocess.run([EXE, f'{WET}.cfg'], cwd=WET_DIR, stdout=log, stderr=subprocess.STDOUT).returncode
    assert rc == 0, f'the wet run failed (exit {rc}); see {WET_DIR}/{WET}.runlog'

    dry_f, wet_f = last_frame(DRY), last_frame(f'{WET_DIR}/{WET}')
    assert os.path.basename(dry_f).split('.')[-2] == os.path.basename(wet_f).split('.')[-2], (dry_f, wet_f)
    dry, wet = read(dry_f), read(wet_f)
    p_w = RHO_W * G * DEPTH
    m = {'steps_dry': dry['steps'], 'steps_wet': wet['steps'],
         'nelem_dry': len(dry[record_name(dry, 'fluid pressure')]), 'nelem_wet': len(wet[record_name(wet, 'fluid pressure')])}
    same_mesh = m['nelem_dry'] == m['nelem_wet'] and dry['velocity solid'].shape == wet['velocity solid'].shape
    inf = float('inf')   # a different mesh fails every field check
    m['pf_shift_rel'] = float(np.abs(wet[record_name(wet, 'fluid pressure')] - dry[record_name(dry, 'fluid pressure')] - p_w).max() / p_w) if same_mesh else inf
    for n in ('compaction pressure', 'velocity solid', 'darcy flux'):
        m[n.replace(' ', '_') + '_rel'] = (float(np.abs(wet[n] - dry[n]).max() / np.abs(dry[n]).max())
                                           if same_mesh else inf)
    ok = {'steps': m['steps_dry'] == m['steps_wet'], 'mesh': same_mesh, 'pf_shift': m['pf_shift_rel'] <= PF_TOL}
    for k in ('compaction_pressure_rel', 'velocity_solid_rel', 'darcy_flux_rel'):
        ok[k[:-4]] = m[k] <= FLOW_TOL
    print(f'water check: {DEPTH:g} m of water (p_w = {p_w:.6g} Pa), frame {os.path.basename(dry_f)}')
    print(f'  steps dry / wet           = {m["steps_dry"]} / {m["steps_wet"]}  {"ok" if ok["steps"] else "FAIL"}')
    print(f'  elements dry / wet        = {m["nelem_dry"]} / {m["nelem_wet"]}  {"ok" if ok["mesh"] else "FAIL"}')
    print(f'  max|pf shift - p_w| / p_w = {m["pf_shift_rel"]:.3e}  (tol {PF_TOL:g})  '
          f'{"ok" if ok["pf_shift"] else "FAIL"}')
    for k in ('compaction_pressure', 'velocity_solid', 'darcy_flux'):
        print(f'  {k + " rel":25s} = {m[k + "_rel"]:.3e}  (tol {FLOW_TOL:g})  {"ok" if ok[k] else "FAIL"}')
    passed = all(ok.values())
    print('PASS' if passed else 'FAIL')
    if JSON_MODE:
        out = 'benchmarks-cores/cf_water_check_cf-kitchen-tiny-test.json'
        with open(out, 'w') as f:
            json.dump({'pass': passed, 'checks': ok, 'metrics': m}, f, indent=1)
        print(f'verdict -> {out}')
    return 0 if passed else 1


if __name__ == '__main__':
    sys.exit(main())
