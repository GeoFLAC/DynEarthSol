"""Plastic-damage permeability check (T0 regression, test-cf-damage-tiny.cfg).

The healing damage field D (mat.damage_strain_scale) lowers the percolation threshold to
phi_ce = phi_c - (phi_c - phi_cd) D. At the last frame:

    D is a fraction:        0 <= D <= 1;
    D obeys its growth law:  D <= 1 - exp(-plstrain/eps_D) off the surface (each step multiplies
        1 - D by exp(-dpls/eps_D), healing only lowers D, and remap averaging stays below the
        concave bound; surface_plstrain_diffusion decays top-element plstrain but not D),
        and D = 0 wherever plstrain = 0;
    healing acts:           >= DES_MIN_HEALED damaged elements sit below half that bound
        (measured 37 of 215);
    damage opens elements:  >= DES_MIN_OPEN elements with phi <= phi_c percolate (phi > phi_ce;
        measured 34);
    the KERNEL used D:      >= DES_MIN_FLUX_SUB nodes whose whole support has phi <= phi_c carry
        Darcy flux, which the intact threshold makes exactly 0 (measured 30 of 41, 0 of 41 off);
    the base inflow follows D: |d led_pinned_base| <= DES_PIN_RATIO * |d led_outflux_raw| (default 6;
        measured 2.64 -- 0.81 before led_pinned_base also booked the remesh base re-seat, ~2.3x the pin's
        own inflow here -- and 21.6 when the inflow kept the intact threshold);
    the case remeshed:      the frame-1 and last-frame connectivities differ;
    the routed clip stays conservative: |d led_clip| <= DES_CLIP_TOL * led_total (default 1e-12,
        the route-clip check's; measured 5e-22).
With DES_KA_REF = the model path of the same case at mat.damage_permeability_factor = 1
(test-cf-damage-ka-tiny.cfg against test-cf-damage-tiny.cfg):
    the enhancement k_a^D acts: the summed |darcy flux| over the all-sub-threshold nodes is
        >= DES_MIN_KA_GAIN times the reference's (default 5; measured 22 at k_a = 100, where
        k_a^D is 24 at the mean damage and 75 at the largest; 1 with the factor off). A raw
        nodal sum on two different meshes: a switch, not a measure of the gain.
Ledger closure is NOT checked: each of the 29 forced remeshes moves +-5..174 m^2 through the
nearest-neighbour remap of phi, netting +2.3e-4 of led_total (9.9e-4 before the base re-seat,
~77 % of that net, was booked in led_pinned_base).

Run from the DynEarthSol/ root with a python carrying h5py+numpy:
    DES_MODEL_PATH=benchmarks-cores/cf-damage-tiny-test python benchmarks-cores/compaction-flow-tests/cf_damage_check.py
DES_JSON=1 writes benchmarks-cores/cf_damage_check_<modelname>.json and exits 0/1.
"""
import glob
import json
import os
import sys

import h5py
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..'))
from Dynearthsol import record_name  # either name of a renamed record (old pins)
import numpy as np

MODEL = os.environ.get('DES_MODEL_PATH', 'benchmarks-cores/cf-damage-tiny-test')
JSON_MODE = os.environ.get('DES_JSON', '') == '1'
PHI_C = float(os.environ.get('DES_PHI_C', '0.02'))
PHI_CD = float(os.environ.get('DES_PHI_CD', '1e-3'))
EPS_D = float(os.environ.get('DES_EPS_D', '2e-4'))
MIN_OPEN = int(os.environ.get('DES_MIN_OPEN', '3'))
MIN_HEALED = int(os.environ.get('DES_MIN_HEALED', '3'))
MIN_FLUX_SUB = int(os.environ.get('DES_MIN_FLUX_SUB', '3'))
PIN_RATIO = float(os.environ.get('DES_PIN_RATIO', '6'))
TOP = 32      # BOUNDZ1 bit of bcflag (constants.hpp)
CLIP_TOL = float(os.environ.get('DES_CLIP_TOL', '1e-12'))
KA_REF = os.environ.get('DES_KA_REF', '')
MIN_KA_GAIN = float(os.environ.get('DES_MIN_KA_GAIN', '5'))
BOUND_TOL = 1e-12


def read_compaction(path):
    with open(path) as f:
        lines = [l for l in f if l.strip()]
    names = [n.split('[')[0].strip() for n in lines[0].lstrip('#').split('\t')]
    rows = np.array([np.array(l.split(), dtype=float) for l in lines if not l.lstrip().startswith('#')])
    assert rows.shape[1] == len(names), (rows.shape, len(names))
    return {n: rows[:, i] for i, n in enumerate(names)}


def sub_threshold_flux(path):
    """(nodes whose whole support has phi <= phi_c, their |darcy flux|) at one frame"""
    with h5py.File(path, 'r') as f:
        phi, c3, q = f[record_name(f, 'liquid porosity')][:], f['connectivity'][:].reshape(-1, 3), f['darcy flux'][:]
    n_all = np.zeros(len(q), int)
    n_sub = np.zeros(len(q), int)
    np.add.at(n_all, c3.ravel(), 1)
    np.add.at(n_sub, c3.ravel(), np.repeat((phi <= PHI_C).astype(int), 3))
    whole = (n_all > 0) & (n_sub == n_all)
    return whole, np.abs(q).sum(1)


frames = sorted(glob.glob(MODEL + '.save.*.vtkhdf'))
assert len(frames) >= 3, frames
with h5py.File(frames[1], 'r') as f:
    conn1 = f['connectivity'][:]
with h5py.File(frames[-1], 'r') as f:
    assert record_name(f, 'damage') in f, "no 'damage' field in the last frame"
    D = f[record_name(f, 'damage')][:]
    pls = f['plastic strain'][:]
    phi = f[record_name(f, 'liquid porosity')][:]
    conn = f['connectivity'][:]
    bcflag = f['bcflag'][:].astype(int)
bound = 1.0 - np.exp(-pls / EPS_D)
c3 = conn.reshape(-1, 3)
interior = ~((bcflag[c3] & TOP) != 0).any(1)          # no node on the top surface
whole_sub, q_abs = sub_threshold_flux(frames[-1])
phi_ce = PHI_C - (PHI_C - PHI_CD) * D
damaged = D > 1e-6
d = read_compaction(MODEL + '.compaction')
res = {
    'model': MODEL, 'last_frame': frames[-1],
    'D_min': float(D.min()), 'D_max': float(D.max()),
    'bound_excess_max': float((D - bound)[interior].max()),
    'n_damaged_without_plstrain': int(((pls == 0) & (D != 0)).sum()),
    'n_healed': int((damaged & (D < 0.5 * bound)).sum()), 'min_healed': MIN_HEALED,
    'n_open': int(((phi <= PHI_C) & (phi > phi_ce)).sum()), 'min_open': MIN_OPEN,
    'n_flux_sub': int((whole_sub & (q_abs > 0)).sum()), 'n_sub_nodes': int(whole_sub.sum()),
    'min_flux_sub': MIN_FLUX_SUB,
    'pin_ratio': float(abs(d['led_pinned_base'][-1] - d['led_pinned_base'][0])
                       / abs(d['led_outflux_raw'][-1] - d['led_outflux_raw'][0])),
    'max_pin_ratio': PIN_RATIO,
    'remeshed': bool(conn.shape != conn1.shape or np.any(conn != conn1)),
    'melt_clip_change_rel': float(abs(d['led_clip'][-1] - d['led_clip'][0]) / d['led_total'][0]),
    'clip_tol': CLIP_TOL,
}
if KA_REF:
    ref_sub, ref_q = sub_threshold_flux(sorted(glob.glob(KA_REF + '.save.*.vtkhdf'))[-1])
    res['ka_flux_gain'] = float(q_abs[whole_sub].sum() / ref_q[ref_sub].sum())
    res['min_ka_gain'] = MIN_KA_GAIN
res['pass'] = bool(res['D_min'] >= 0.0 and res['D_max'] <= 1.0
                   and res['bound_excess_max'] <= BOUND_TOL
                   and res['n_damaged_without_plstrain'] == 0
                   and res['n_healed'] >= MIN_HEALED and res['n_open'] >= MIN_OPEN
                   and res['n_flux_sub'] >= MIN_FLUX_SUB and res['pin_ratio'] <= PIN_RATIO
                   and res['remeshed'] and res['melt_clip_change_rel'] <= CLIP_TOL
                   and (not KA_REF or res['ka_flux_gain'] >= MIN_KA_GAIN))
print(f"D in [{res['D_min']:.3e}, {res['D_max']:.6f}] (need [0, 1])")
print(f"max D - (1 - exp(-plstrain/eps_D)) off the surface = {res['bound_excess_max']:.3e} (need <= {BOUND_TOL:.0e}); "
      f"damaged elements without plastic strain: {res['n_damaged_without_plstrain']} (need 0)")
print(f"healed below half the bound: {res['n_healed']} (need >= {MIN_HEALED})")
print(f"sub-threshold elements opened by damage: {res['n_open']} (need >= {MIN_OPEN})")
print(f"nodes with an all-sub-threshold support carrying flux: {res['n_flux_sub']} of "
      f"{res['n_sub_nodes']} (need >= {MIN_FLUX_SUB})")
print(f"|d led_pinned_base| / |d led_outflux_raw| = {res['pin_ratio']:.2f} (need <= {PIN_RATIO:g})")
print(f"remeshed between frame 1 and the last frame: {res['remeshed']}")
print(f"|d led_clip| / led_total = {res['melt_clip_change_rel']:.3e} (tol {CLIP_TOL:.0e})")
if KA_REF:
    print(f"sub-threshold flux against {KA_REF}: {res['ka_flux_gain']:.2f} x (need >= {MIN_KA_GAIN:g})")
print('PASS' if res['pass'] else 'FAIL')
if JSON_MODE:
    out = os.path.join('benchmarks-cores', f"cf_damage_check_{os.path.basename(MODEL)}.json")
    with open(out, 'w') as f:
        json.dump(res, f, indent=2)
    sys.exit(0 if res['pass'] else 1)
