#!/usr/bin/env python
"""Gate the Anderson work columns of the .compaction (sol_aa_solves_fcount, sol_aa_iters_mean, sol_aa_fb_substeps_fcount; T0 item 27).
Stdlib only -- any python works.

test-cf-aa-fb-tiny runs control.compaction_aa_maxit = 1, so every Anderson solve stops after ONE map evaluation and
is redone by the Picard path. On every row after the first, that fixes the columns exactly:

    sol_aa_solves_fcount      >= the window's mechanical steps (one solve per substep, >= 1 substep per step);
    sol_aa_iters_mean  == 1;
    sol_aa_fallback_fcount  == sol_aa_solves_fcount (every solve redone -- the frame counter and the running totals agree);
    sol_aa_fb_substeps_fcount >= sol_aa_fallback_fcount (each redo runs >= 1 Picard sub-substep).

test-cf-aa-tiny (the fresh run, default maxit) covers the CONVERGED path, which maxit = 1 cannot tell
from counting solves instead of iterations: sol_aa_solves_fcount >= steps, 1 <= sol_aa_iters_mean <= sol_sweeps_fmax (the
frame's longest solve), sol_aa_fallback_fcount <= sol_aa_solves_fcount, sol_aa_fb_substeps_fcount >= sol_aa_fallback_fcount, and
sol_aa_iters_mean > 1 on some row.
Usage:  cf_aa_counters_check.py <cf-aa-fb-tiny-test.compaction> <fresh cf-aa-tiny-test.compaction>
"""
import sys


def read(path):
    rows = [l.split() for l in open(path) if l.strip()]
    if not rows[0][0].startswith('#'):
        sys.exit('FAIL: %s has no header' % path)
    head = [h for h in (h.lstrip('#').strip() for h in rows[0]) if h]
    if 'sol_aa_solves_fcount' not in head:
        sys.exit('FAIL: %s has no aa_* columns' % path)
    return [dict(zip(head, map(float, r))) for r in rows[1:] if not r[0].startswith('#')]


def windows(path):
    """(steps in the window, row) for every row that closes a window with steps in it."""
    rows = read(path)
    out = [(r['step'] - p['step'], r) for p, r in zip(rows, rows[1:]) if r['step'] > p['step']]
    if not out:
        sys.exit('FAIL: %s has no row with steps to check' % path)
    return out


def main():
    bad = []
    fb = windows(sys.argv[1])
    for nsteps, r in fb:
        for name, ok in [('sol_aa_solves_fcount >= steps', r['sol_aa_solves_fcount'] >= nsteps),
                         ('sol_aa_iters_mean == 1', r['sol_aa_iters_mean'] == 1.0),
                         ('sol_aa_fallback_fcount == sol_aa_solves_fcount', r['sol_aa_fallback_fcount'] == r['sol_aa_solves_fcount']),
                         ('sol_aa_fb_substeps_fcount >= sol_aa_fallback_fcount', r['sol_aa_fb_substeps_fcount'] >= r['sol_aa_fallback_fcount'])]:
            if not ok:
                bad.append('aa-fb frame %d: %s' % (r['frame'], name))
    aa = windows(sys.argv[2])
    for nsteps, r in aa:
        for name, ok in [('sol_aa_solves_fcount >= steps', r['sol_aa_solves_fcount'] >= nsteps),
                         ('1 <= sol_aa_iters_mean <= sol_sweeps_fmax', 1.0 <= r['sol_aa_iters_mean'] <= r['sol_sweeps_fmax']),
                         ('sol_aa_fallback_fcount <= sol_aa_solves_fcount', r['sol_aa_fallback_fcount'] <= r['sol_aa_solves_fcount']),
                         ('sol_aa_fb_substeps_fcount >= sol_aa_fallback_fcount', r['sol_aa_fb_substeps_fcount'] >= r['sol_aa_fallback_fcount'])]:
            if not ok:
                bad.append('aa frame %d: %s (sol_aa_solves_fcount %d, sol_aa_iters_mean %g, sol_sweeps_fmax %d)'
                           % (r['frame'], name, r['sol_aa_solves_fcount'], r['sol_aa_iters_mean'], r['sol_sweeps_fmax']))
    if not any(r['sol_aa_iters_mean'] > 1.0 for _, r in aa):
        bad.append('aa: sol_aa_iters_mean is 1 on every row -- solves counted, not iterations?')
    for b in bad:
        print('  FAIL ' + b)
    print('cf_aa_counters_check: %s (aa-fb %d rows, aa %d rows; sol_aa_iters_mean %s)'
          % ('FAIL' if bad else 'PASS', len(fb), len(aa), ' '.join('%.2f' % r['sol_aa_iters_mean'] for _, r in aa)))
    sys.exit(1 if bad else 0)


if __name__ == '__main__':
    main()
