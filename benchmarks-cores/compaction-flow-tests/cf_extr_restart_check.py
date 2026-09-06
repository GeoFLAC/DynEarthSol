#!/usr/bin/env python
"""Gate the extrusion ledger SCALARS across a restart. Stdlib only -- any python works.

compare.py compares frame FIELDS, so fresh-restart-cmp on its own cannot see the checkpointed
scalars compaction_fluid_extruded / compaction_deposit_extruded / compaction_heat_extruded: they are pure accumulators with
no feedback into any field, so dropping their has_array-guarded reads in dynearthsol.cxx would
leave every field bit-exact and only the .compaction ledger wrong. Two assertions close that:

  1. the restarted run RESUMES the accumulators -- its first row is already nonzero, where a lost
     checkpoint read would start it at 0;
  2. its final row agrees with the uninterrupted run's, which is what 1 buys you.

The three ledger columns are addressed POSITIONALLY (offsets -5, -4, -3 since heat_melt_debit and
heat_melt_bnd were appended) because a fresh run writes a '#'-commented name header and a restart does not, so a name
lookup would work on one file and not the other. NCOL is asserted so that appending another column
fails loudly here instead of silently shifting the comparison onto the wrong ones. heat_melt_debit and
heat_melt_bnd are NOT gated: both are derived at write time from already-checkpointed budget slots
and compaction_fluid_extruded, so they carry no restart state of their own.

Usage:  cf_extr_restart_check.py <fresh .compaction> <restarted .compaction>
"""
import sys

NCOL = 46                                  # .compaction width; heat_melt_debit + heat_melt_bnd 2026-09-07
NAMES = ("led_extruded", "led_deposit", "heat_extruded")   # at offsets -5, -4, -3
OFF = (-5, -4, -3)          # heat_melt_debit and heat_melt_bnd are DERIVED at write time from
                            # already-checkpointed slots, so they carry no restart state to gate
RTOL = 1e-8                                # the .compaction prints 9 significant figures


def read(path):
    with open(path) as f:
        rows = [[float(v) for v in l.split()] for l in (x.strip() for x in f)
                if l and not l.startswith("#")]
    if not rows:
        sys.exit(f"FAIL: {path} has no data rows")
    w = len(rows[0])
    if w != NCOL:
        sys.exit(f"FAIL: {path} has {w} columns, expected {NCOL}. If a column was appended to the "
                 f".compaction, update NCOL and OFF so {NAMES} still land on the right columns.")
    if any(len(r) != w for r in rows):
        sys.exit(f"FAIL: {path} has ragged rows (a restart on a differently-built binary?)")
    return [[r[OFF[i]] for r in rows] for i in range(3)]


fresh, restarted = read(sys.argv[1]), read(sys.argv[2])
fail = []

for i, name in enumerate(NAMES):
    first = restarted[i][0]
    if first <= 0.0:
        fail.append(f"{name}: the restarted run's first row is {first:.6e}, so the accumulator was "
                    f"NOT resumed from the checkpoint")
    a, b = fresh[i][-1], restarted[i][-1]
    denom = max(abs(a), abs(b), 1e-300)
    rel = abs(a - b) / denom
    if rel >= RTOL:
        fail.append(f"{name}: final {b:.9e} (restarted) vs {a:.9e} (uninterrupted), "
                    f"rel {rel:.3e} >= {RTOL:g}")
    else:
        print(f"  {name:15s} resumed at {first:.6e}, final {b:.9e} == {a:.9e}")

if fail:
    print("compaction-flow extrusion-ledger restart check: FAIL")
    for f in fail:
        print("   " + f)
    sys.exit(1)
print("compaction-flow extrusion-ledger restart check: PASS "
      "(accumulators resumed and the final ledger matches the uninterrupted run)")
