#!/usr/bin/env python
"""Gate the extrusion ledger SCALARS across a restart. Stdlib only -- any python works.

compare.py compares frame FIELDS, so fresh-restart-cmp on its own cannot see the checkpointed
scalars compaction_fluid_extruded / compaction_deposit_extruded / compaction_heat_extruded: they are pure accumulators with
no feedback into any field, so dropping their has_array-guarded reads in dynearthsol.cxx would
leave every field bit-exact and only the .compaction ledger wrong. Two assertions close that:

  1. the restarted run RESUMES the accumulators -- its first row is already nonzero, where a lost
     checkpoint read would start it at 0;
  2. its final row agrees with the uninterrupted run's, which is what 1 buys you.

The three ledger columns are addressed POSITIONALLY (see OFF below) because a name lookup would
have to trust the header, and a restart can leave one that does not describe the rows beneath it
(the writer now discards a header it did not write, but older logs on disk predate that). NCOL is
asserted so that appending -- or removing -- a column fails loudly here instead of silently
shifting the comparison onto the wrong ones. heat_melt_debit and
heat_melt_bnd are NOT gated: both are derived at write time from already-checkpointed budget slots
and compaction_fluid_extruded, so they carry no restart state of their own.

Usage:  cf_extr_restart_check.py <fresh .compaction> <restarted .compaction>
"""
import sys

# Budget-slot column indices, positional for the same reason NAMES is (no header on a restart).
# Order is the analysis reader CF_COLS: clamped 6, pinned 7, outflux 8, plastic 9, voladv 10,
# source 26, clip 28, outflux_raw 29, melt_extruded 39, pinned_top 46 (LAST).
I_CLAMPED, I_PINNED = 6, 7
I_PLASTIC, I_VOLADV, I_SOURCE = 9, 10, 26
I_CLIP, I_OUTFLUX_RAW, I_MELT_EXTR = 28, 29, 39
I_PINNED_TOP = 46
I_ROCK = 49                   # melt_rock (control.has_rock_melting), appended after n_hg; in the
                              # created-melt identity only when heat_rock (index 50) is 0, i.e.
                              # the run was athermal -- otherwise it pays its own latent heat
I_HEAT_ROCK = 50
NCOL = 59                     # .compaction width (aa_solves, aa_iters_mean, aa_fb_substeps appended after
                              # n_aa_fallback; indices above unchanged). CAUTION: this
                              # assert is BLIND to a simultaneous
                              # remove+append (melt_bandrelax out, melt_pinned_top in, 2026-09-09)
                              # -- the width is unchanged and only the NAMES moved. Check the
                              # index table above against the writer, not just this number.
                              # 47 -> 49: sig_hg_max and n_hg (the NMD held-stress diagnostic)
                              # were APPENDED, so every index above is unchanged.
                              # 49 -> 50 -> 51 -> 52: melt_rock, heat_rock, n_solid_marker
                              # APPENDED; indices unchanged.
# heat_adv joins the list because its checkpoint chain is new and a
# write-scope narrower than the read-scope resumes it silently at 0 -- the exact mistake this
# check exists to catch. It is fed by update_temperature, not the eruption, so it is the
# first entry here that accumulates on a compaction-flow run with the extrusion off.
NAMES = ("led_extruded", "led_deposit", "heat_extruded", "heat_adv")
# POSITIVE indices on purpose. These were -5/-4/-3 and shifted the moment two columns were
# appended -- silently, because a negative offset still lands on a real number. Counting from the
# start cannot drift, and the NCOL assert below catches the append that would need new numbers.
OFF = (39, 40, 41, 44, 45)
assert len(NAMES) == len(OFF), "NAMES and OFF must stay in step"
I_DEBIT, I_BND = 42, 43      # derived at write time from already-checkpointed slots, so they
                             # carry no restart state to gate -- only the identity check reads them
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
    return [[r[OFF[i]] for r in rows] for i in range(len(OFF))]


def rows_of(path):
    with open(path) as f:
        return [[float(v) for v in l.split()]
                for l in (x.strip() for x in f) if l and not l.startswith("#")]


def check_derived(path):
    """heat_melt_debit and heat_melt_bnd are DERIVED at write time, so no baseline can gate them:
    compare.py reads frame fields, not the .compaction. But both are the SAME constant (fluid_rho0 * L)
    times a combination of other columns in the same row, so recovering that constant from one
    and predicting the other is an exact, cfg-free identity. It catches a sign flip, a wrong
    budget slot, and the [2]-vs-[7] routing mistake -- none of which any other check can see.
    """
    bad = []
    for r in rows_of(path):
        created = -(r[I_CLAMPED] + r[I_PLASTIC] + r[I_VOLADV]
                    + r[I_SOURCE] + r[I_CLIP] + r[I_PINNED_TOP]
                    + (r[I_ROCK] if r[I_HEAT_ROCK] == 0.0 else 0.0))
        bnd_vol = r[I_PINNED] + r[I_OUTFLUX_RAW] - r[I_MELT_EXTR]
        debit, bnd = r[I_DEBIT], r[I_BND]
        if abs(created) < 1e-30 or abs(debit) < 1e-30:
            continue                     # L = 0 or nothing created yet: no teeth, skip
        k = debit / created              # = fluid_rho0 * extrusion_latent_heat
        pred = k * bnd_vol
        # bnd_vol is a difference of two nearly equal large columns (on a case whose whole
        # outflux erupts, outflux_raw ~ led_extruded to 8 figures), so its precision through the
        # .compaction's 9 significant figures is set by CANCELLATION, not by the result's own size. Budget
        # the tolerance from the input magnitudes or this fires on correct data.
        # RTOL, not a hardcoded 1e-9: the columns are written '%14.8e' = 9 significant
        # figures, so the last printed digit sits at RELATIVE 1e-8. The 1e-9 that used to be
        # here was 10x too tight and made the budget a function of how complete the
        # cancellation happened to be -- it passed only while outflux_raw and led_extruded
        # still differed in the 8th figure. When the coefficient smoother was removed they
        # came to agree to the 9th, bnd_vol fell to 2.0e-3 = 20 print quanta, and the check
        # fired on a discrepancy of 8.45e-5 -- LESS THAN ONE quantum of the difference.
        eps_vol = RTOL * (abs(r[I_PINNED]) + abs(r[I_OUTFLUX_RAW])
                          + abs(r[I_MELT_EXTR]))
        tol = abs(k) * eps_vol * 4.0 + RTOL * abs(pred)
        if abs(pred - bnd) > tol:
            bad.append(f"frame {int(r[0])}: heat_melt_bnd {bnd:.9e} but the constant recovered "
                       f"from heat_melt_debit predicts {pred:.9e} "
                       f"(off by {abs(pred-bnd):.3e}, print-precision budget {tol:.3e})")
    return bad


fresh, restarted = read(sys.argv[1]), read(sys.argv[2])
fail = []
for path in sys.argv[1:3]:
    d = check_derived(path)
    if d:
        fail += [f"derived-column identity, {path}: " + x for x in d]
    else:
        print(f"  derived columns  heat_melt_debit / heat_melt_bnd consistent in {path}")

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
