"""Pair solitary-wave SPEED gate vs the YPC15 finite-phi0 law (cf-t1, analytic, ~30 s).

Scores the cf-magmon-pair case (A = 3 pair magmon, weakening off) against the law the
seeder plants and the banner prints: the YPC15 exact finite-porosity dispersion
(Yarushina, Podladchikov & Connolly 2015, JGR 120:4843, Eqs. 17-18; constant zeta),
    omega_bary = [(A-1) - (1-phi0)^2*I2] / I1,
    I1 = int_1^A (x-1) x^-n (1-phi0 x)^-2 dx,  I2 = int_1^A x^-n (1-phi0 x)^-2 dx,
lab frame (far-field solid at rest) adds phi0*(1-phi0). Derivation + validation:
doc/dev/compaction-flow-yp-pair.md (section 8). At A = 3,
phi0 = 0.03: 6.174*w0 = 88.2% of 2A+1 -- scoring against 2A+1 here is a -13% error
this gate exists to prevent.

Measurement: x-averaged phi(z) per frame on a fixed 5-m grid; sub-cell parabolic-refined
xcorr lag of each frame against the first fitted frame; linear fit over t >= DES_TMIN_YR.
The window MUST be the validated [4, 12] kyr: shorter windows are biased 10-22% low with
rms up to 0.46 w0 by an early-time lag wobble (window study, 2026-08-21 -- identical on
the gate case and cure-l1-ypc-a3); [4, 12] measures 98.8% of the law at rms 0.11 w0.

PASS: |measured/target - 1| <= DES_SPEED_TOL (default 0.07). Provenance of the band:
measured baseline spread at this point is 98.7-101.2% of the law (McKenzie- vs
YPC15-seeded arms, cure-l1-alpha0 / cure-l1-ypc-a3) plus <~2% short-window instrument
noise; 7% passes that comfortably while failing the 13% wrong-law class and any
coupling regression of similar size.

Run from the DynEarthSol/ root with a python carrying h5py+numpy:
    DES_MODEL_PATH=benchmarks-cores/cf-magmon-pair \
        python benchmarks-cores/compaction-flow-tests/cf_magmon_speed_check.py
DES_JSON=1 writes benchmarks-cores/cf_magmon_speed_check_<modelname>.json and exits 0/1.
Param overrides (defaults = test-cf-magmon-pair.cfg values): DES_PHI0, DES_AMP,
DES_NPERM, DES_PERM0, DES_ETAF, DES_DRHO_EFF, DES_G, DES_TMIN_YR, DES_SPEED_TOL.
"""
import glob
import json
import os
import sys

import h5py
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..'))
from Dynearthsol import record_name  # either name of a renamed record (old pins)
import numpy as np

BASE = '/VTKHDF/Assembly/grid/grid/'

MODEL = os.environ.get('DES_MODEL_PATH', 'benchmarks-cores/cf-magmon-pair')
JSON_MODE = os.environ.get('DES_JSON', '') == '1'

PHI0 = float(os.environ.get('DES_PHI0', '0.03'))
AMP = float(os.environ.get('DES_AMP', '0.06'))          # porosity_blob_amplitude -> A = 3
NPERM = float(os.environ.get('DES_NPERM', '3.0'))
PERM0 = float(os.environ.get('DES_PERM0', '1e-9'))
ETAF = float(os.environ.get('DES_ETAF', '1e1'))
# ref_pressure_option 3, isothermal 1573 K: rho_s*(1 - 3e-5*1300) - fluid_rho0 (banner value)
DRHO_EFF = float(os.environ.get('DES_DRHO_EFF', '471.3'))
G = float(os.environ.get('DES_G', '9.81'))
TMIN_YR = float(os.environ.get('DES_TMIN_YR', '4000.0'))
SPEED_TOL = float(os.environ.get('DES_SPEED_TOL', '0.07'))

YR = 365.25 * 24 * 3600.0
W0 = PERM0 * PHI0 ** (NPERM - 1.0) * DRHO_EFF * G / ETAF   # background segregation speed


def ypc15_lab_speed(A, phi0, n):
    """Lab-frame YPC15 eigenvalue, composite-Simpson (mirrors cf_magmon_speed_pair,
    compaction_flow.hpp; cross-validated against the C++ banner to 5 digits)."""
    NQ = 2000
    x = 1.0 + (A - 1.0) * np.arange(NQ + 1) / NQ
    w = np.full(NQ + 1, 2.0); w[1::2] = 4.0; w[0] = w[-1] = 1.0
    u2 = (1.0 - phi0 * x) ** -2
    xn = x ** -n
    Ia = np.sum(w)                       # zt = 1 (weakening off, m = 0)
    Ib = np.sum(w * xn * u2)
    I1 = np.sum(w * (x - 1.0) * xn * u2)
    om = 1.0 - phi0
    return (Ia - om * om * Ib) / I1 + phi0 * om


def profile(path, zg):
    with h5py.File(path, 'r') as h:
        phi = h[record_name(h, 'liquid porosity')][:]
        pts = h[BASE + 'Points'][:]
        conn_flat = h[BASE + 'Connectivity'][:]
        t_yr = float(h[BASE + 'FieldData/time_yr'][0])
    is2d = bool(np.allclose(pts[:, 2], 0.0))
    zcol = 1 if is2d else 2
    conn = conn_flat.reshape(-1, 3 if is2d else 4)
    zc = pts[conn, zcol].mean(axis=1)
    dz = zg[1] - zg[0]
    idx = np.clip(((zc - zg[0]) / dz).astype(int), 0, len(zg) - 1)
    s = np.bincount(idx, weights=phi, minlength=len(zg))
    n = np.bincount(idx, minlength=len(zg))
    p = np.where(n > 0, s / np.maximum(n, 1), np.nan)
    m = np.isnan(p)
    p[m] = np.interp(zg[m], zg[~m], p[~m])
    return t_yr, p - np.nanmean(p)


def xlag(a, b, dz):
    corr = np.correlate(b, a, mode='full')
    k = np.argmax(corr)
    if 0 < k < len(corr) - 1:
        c0, c1, c2 = corr[k - 1], corr[k], corr[k + 1]
        k = k + 0.5 * (c0 - c2) / (c0 - 2 * c1 + c2)
    return (k - (len(a) - 1)) * dz


def main():
    files = sorted(glob.glob(MODEL + '.save.*.vtkhdf'))
    if not files:
        sys.exit(f'no {MODEL}.save.*.vtkhdf frames found')
    with h5py.File(files[0], 'r') as h:
        pts = h[BASE + 'Points'][:]
    zcol = 1 if bool(np.allclose(pts[:, 2], 0.0)) else 2
    zg = np.arange(pts[:, zcol].min(), pts[:, zcol].max() + 5.0, 5.0)
    dz = zg[1] - zg[0]

    frames = [profile(f, zg) for f in files]
    fit = [(t, p) for t, p in frames if t >= TMIN_YR]
    if len(fit) < 4:
        sys.exit(f'only {len(fit)} frames at t >= {TMIN_YR} yr -- not enough for a speed fit')
    t0, p0 = fit[0]
    tt = np.array([t for t, _ in fit]) * YR
    lags = np.array([xlag(p0, p, dz) for _, p in fit])
    c_fit, b = np.polyfit(tt, lags, 1)
    rms = np.sqrt(np.mean((lags - (c_fit * tt + b)) ** 2)) / (tt[-1] - tt[0])

    A = 1.0 + AMP / PHI0
    target = ypc15_lab_speed(A, PHI0, NPERM) * W0
    ratio = c_fit / target
    ok = abs(ratio - 1.0) <= SPEED_TOL

    result = {
        'model': MODEL,
        'A': A, 'phi0': PHI0,
        'target_law': 'YPC15 finite-phi0 (lab frame)',
        'target_m_per_s': target,
        'target_w0': target / W0,
        'measured_m_per_s': c_fit,
        'measured_w0': c_fit / W0,
        'rms_w0': rms / W0,
        'ratio': ratio,
        'tol': SPEED_TOL,
        'n_fit_frames': len(fit),
        'verdict': 'PASS' if ok else 'FAIL',
    }
    print(f"pair magmon speed: measured {c_fit / W0:.3f} w0 (rms {rms / W0:.3f}) vs "
          f"YPC15 law {target / W0:.3f} w0 -> ratio {ratio:.3f} "
          f"(tol +/-{SPEED_TOL:.2f}): {result['verdict']}")
    if JSON_MODE:
        name = os.path.basename(MODEL)
        out = os.path.join(os.path.dirname(__file__), f'cf_magmon_speed_check_{name}.json')
        with open(out, 'w') as f:
            json.dump(result, f, indent=1)
        print(f'verdict -> {out}')
    sys.exit(0 if ok else 1)


if __name__ == '__main__':
    main()
