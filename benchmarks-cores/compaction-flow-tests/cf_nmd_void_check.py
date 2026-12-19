#!/usr/bin/env python
"""Gate that the tension cutoff and control.compaction_cavitation_nmd_exclude (N2) are exercised (T0 item 8;
doc/dev/compaction-flow-cavitation.md).

test-cf-cavit-n2-tiny masks voided elements out of the NMD stress averaging. Its pin guards the N2 path; this check
guards against that pin testing nothing (it caught one: cavit-tiny never reaches the cutoff, so N2 changed no bit):

    voids open:    the N2 run has >= MIN_VOIDED elements with vapour porosity > 0 at FRAME;
    cutoff fires:  >= MIN_TENSILE elements with deformation type 3 (a tensile return) at FRAME, >= MIN_TOUCH of
                   them in or beside a voided element (sharing a node);
    N2 acted:      its stress at FRAME differs from the switch-off twin's by more than REL_MIN of max |stress|.

The twin is the case with the switch sed'ed off, run by this gate, so the two differ by the switch alone. NMD spreads
only trace-changing plastic returns (dilation 0: the tension cutoff). FRAME 2 is the frame restart-cmp checks.

--dry guards the pin of test-cf-cavit-n2-dry-tiny, whose dry rule has no switch to sed off:

    dry cutoff:    >= MIN_DRY void-free elements with deformation type 3 and melt fraction below PHI_MIN at FRAME
                   (only the dry rule takes them out of NMD).

Usage (any python with h5py + numpy):
    cf_nmd_void_check.py <switch-off twin model path> <cavit-n2-tiny model path> <frame>
    cf_nmd_void_check.py --dry <cavit-n2-dry-tiny model path> <frame>
"""
import os
import sys

import h5py
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..'))
from Dynearthsol import record_name  # either name of a renamed record (old pins)
import numpy as np

MIN_VOIDED = 10     # ~20 voided elements at frame 2 (82 at frame 1); 10 only rules out a run whose voids never opened
MIN_TENSILE = 10    # only rules out a cutoff that never fires (15 at frame 1, 66 at frame 2)
MIN_TOUCH = 5       # only rules out a cutoff away from every void (26 at frame 2, 6 of them voided)
REL_MIN = 1e-8      # compare.py's threshold for a serious difference
MIN_DRY = 10        # only rules out a dry rule with nothing to act on (66 at frames 1 and 2)
PHI_MIN = 0.005     # mat.porosity_min of test-cf-cavit-n2-dry-tiny


def load(model, frame):
    with h5py.File('%s.save.%06d.vtkhdf' % (model, frame), 'r') as f:
        return {k: f[k][:] for k in ('stress', 'vapour porosity', 'deformation type', 'connectivity', 'coordinate')}


def main_dry(model, frame):
    with h5py.File('%s.save.%06d.vtkhdf' % (model, frame), 'r') as f:
        dt, phi, vap = f['deformation type'][:], f[record_name(f, 'liquid porosity')][:], f['vapour porosity'][:]
    dry = (dt == 3) & (phi < PHI_MIN)
    n = int((dry & (vap <= 0.0)).sum())
    ok = n >= MIN_DRY
    print('cf_nmd_void_check --dry: %s (frame %d: %d dry tensile returns, %d of them void-free)'
          % ('PASS' if ok else 'FAIL', frame, dry.sum(), n))
    sys.exit(0 if ok else 1)


def main():
    if sys.argv[1] == '--dry':
        main_dry(sys.argv[2], int(sys.argv[3]))
    plain, n2, frame = sys.argv[1], sys.argv[2], int(sys.argv[3])
    a, b = load(plain, frame), load(n2, frame)
    c, voided, tensile = b['connectivity'], b['vapour porosity'] > 0.0, b['deformation type'] == 3
    void_node = np.zeros(len(b['coordinate']), bool)
    void_node[c[voided].ravel()] = True
    touch = int((tensile & void_node[c].any(axis=1)).sum())
    s0, s1 = a['stress'], b['stress']
    rel = np.abs(s1 - s0).max() / np.abs(s0).max() if s0.shape == s1.shape else np.inf
    ok = voided.sum() >= MIN_VOIDED and tensile.sum() >= MIN_TENSILE and touch >= MIN_TOUCH and rel > REL_MIN
    print('cf_nmd_void_check: %s (frame %d: %d voided, %d tensile returns, %d of them in or beside a void, %d shear; '
          'max |stress difference| vs the switch-off twin %.3e of max |stress|)'
          % ('PASS' if ok else 'FAIL', frame, voided.sum(), tensile.sum(), touch, (b['deformation type'] == 2).sum(), rel))
    sys.exit(0 if ok else 1)


if __name__ == '__main__':
    main()
