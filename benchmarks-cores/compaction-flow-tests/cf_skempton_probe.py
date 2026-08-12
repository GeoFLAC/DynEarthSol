"""Tier-1 review Stage 0, T-A: Skempton undrained-response test (F2).

benchmarks-cores/benchmark-tier1-review/cf-skem-{pair,legacy}.cfg: weightless SEALED box
(perm0 = 1e-20), uniform phi = 0.20, rigid-lid uniform compression, viscous drain parked
at tau_b = 25 kyr >> the 2-kyr run (elastic = undrained window). The per-step probe
(.probe, with the appended P_t column) samples the domain center; Skempton's coefficient
is the fitted slope

    B = d(pf) / d(P_t)      over the probe series.

Predictions at phi = 0.20, beta_f = 5e-11 1/Pa, K = 1e10 Pa:
    alpha = 1 Biot (Y&P 2015 eq. B2):  B = M/(K + M), M = 1/(phi*beta_f) = 1e11
                                       -> B = 0.909
    coded pair (review F2):            fluid row carries NO elastic loading term
                                       -> B ~ 0 (+ viscous leak ~ t/tau_b)
    legacy:                            pf only moves through the pf_target relaxation
                                       (tau = S_f*zeta = 28 kyr >> run) -> B ~ 0
Stage-2 acceptance: the pair arm's B reaches the alpha = 1 value within a few %.

Run from the DynEarthSol/ root with the conda python after both arms complete:
    DES_RUN_DIR=run-tier1-stage0/skem \
        python benchmarks-cores/compaction-flow-tests/cf_skempton_probe.py
DES_JSON=1 writes benchmarks-cores/cf_skempton_probe.json.
"""
import json
import os
import sys

import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

YEAR = 365.25 * 24 * 3600

RUN_DIR = os.environ.get('DES_RUN_DIR', 'run-tier1-stage0/skem')
JSON_MODE = os.environ.get('DES_JSON', '') == '1'
OUT = 'benchmarks-cores/cf_skempton_probe.png'

PHI, BETAF, K = 0.20, 5e-11, 1e10
M_ALPHA1 = 1.0 / (PHI * BETAF)
B_ALPHA1 = M_ALPHA1 / (K + M_ALPHA1)

# .probe columns (write_cf_probe): step time dt elem x z phi pf pf_target P_c zeta bulkm
# edvoldt P_s_ref [mstress -- appended Tier-1 Stage 0; the RAW stored NDIMS mean stress]
COL_TIME, COL_PHI, COL_PF, COL_MS = 1, 6, 7, 14


def load(tag):
    p = f'{RUN_DIR}/cf-skem-{tag}.probe'
    d = np.loadtxt(p, ndmin=2)
    if d.shape[1] <= COL_MS:
        sys.exit(f'{p}: no mstress column -- rebuild with the Stage-0 probe (15 columns)')
    # Intrinsic-solid convention (Stage 1): mstress = P_s; the Skempton numerator/denominator
    # are TOTAL-pressure level, P_t = (1-phi)*P_s + phi*pf. (On pre-Stage-1 probes mstress
    # stored P_t directly; rerun the arms rather than mixing generations.)
    phi = d[:, COL_PHI]
    pf = d[:, COL_PF]
    pt = (1.0 - phi) * d[:, COL_MS] + phi * pf
    return d[:, COL_TIME] / YEAR, pf, pt


def fit_B(t, pf, pt):
    # slope of pf against P_t over the loading window (skip the first few steps while the
    # pseudo-inertial transient settles)
    m = t > 0.05 * t[-1]
    A = np.vstack([pt[m], np.ones(m.sum())]).T
    (b, _), *_ = np.linalg.lstsq(A, pf[m], rcond=None)
    return float(b)


def main():
    res = {}
    fig, axes = plt.subplots(1, 2, figsize=(12, 5.5))
    for tag, marker in (('pair', 's'), ('legacy', 'o')):
        t, pf, pt = load(tag)
        B = fit_B(t, pf, pt)
        res[tag] = B
        axes[0].plot(t, (pt - pt[0]) / 1e3, marker + '-', ms=2, lw=0.8,
                     label=f'{tag}: $P_t - P_t(0)$')
        axes[0].plot(t, (pf - pf[0]) / 1e3, marker + '--', ms=2, lw=0.8,
                     label=f'{tag}: $p_f - p_f(0)$')
        axes[1].plot((pt - pt[0]) / 1e3, (pf - pf[0]) / 1e3, marker, ms=2.5,
                     label=f'{tag}: fitted B = {B:.3f}')
    x = np.linspace(0, axes[1].get_xlim()[1], 10)
    axes[1].plot(x, B_ALPHA1 * x, 'k--', lw=1, label=fr'$\alpha=1$: B = {B_ALPHA1:.3f}')
    axes[1].plot(x, 0 * x, 'k:', lw=1, label='coded pair (F2): B = 0')

    axes[0].set_xlabel('time [yr]')
    axes[0].set_ylabel('pressure change [kPa]')
    axes[0].set_title('probe pressures under sealed compression')
    axes[0].legend(fontsize=8)
    axes[0].grid(alpha=0.3)
    axes[1].set_xlabel(r'$P_t - P_t(0)$ [kPa]')
    axes[1].set_ylabel(r'$p_f - p_f(0)$ [kPa]')
    axes[1].set_title('Skempton response')
    axes[1].legend(fontsize=8)
    axes[1].grid(alpha=0.3)
    fig.suptitle('T-A: Skempton undrained test (F2)\n'
                 f'pair B = {res["pair"]:.3f}, legacy B = {res["legacy"]:.3f}; '
                 f'alpha=1 Gassmann target {B_ALPHA1:.3f} '
                 '(red state: B ~ 0; green: pair on the dashed line)')
    fig.tight_layout()
    fig.savefig(OUT, dpi=140)
    print(f'saved {OUT}')

    for tag, B in res.items():
        print(f'{tag:7s}: B = {B:.4f}')
    print(f'alpha=1 target: B = {B_ALPHA1:.4f}')
    # Verdict on the PAIR arm (the one carrying the Y&P poroelastic response); the legacy
    # arm has no undrained response BY DESIGN (its pf only moves through the pf_target
    # relaxation) and stays ~0 in both the red and green states.
    ok = abs(res['pair'] - B_ALPHA1) <= 0.05 * B_ALPHA1
    print('T-A verdict: ' + ('GREEN (pair B within 5% of the alpha=1 Gassmann value)' if ok
                             else 'RED (pair undrained response missing/wrong -- F1+F2)'))
    red = not ok

    if JSON_MODE:
        jpath = 'benchmarks-cores/cf_skempton_probe.json'
        out = {'metric': 'skempton_B', 'value': res, 'alpha1_target': B_ALPHA1,
               'verdict': 'red' if red else 'green'}
        with open(jpath, 'w') as f:
            json.dump(out, f, indent=1)
        print(f'verdict -> {jpath}')

    # Gate mode (Tier-2 plan section 2b: the Skempton box is the ONLY thing that would fail
    # if the conjugate exchange were removed again -- B reads 0 without it, 0.526 with the
    # old storage, 0.909 correct): exit nonzero on RED so `make cf-skem` can gate on it.
    if red and os.environ.get('DES_GATE', '') == '1':
        sys.exit(1)


if __name__ == '__main__':
    main()
