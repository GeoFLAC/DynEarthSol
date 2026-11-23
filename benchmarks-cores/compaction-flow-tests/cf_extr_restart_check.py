#!/usr/bin/env python
"""Gate the extrusion ledger SCALARS across a restart. Stdlib only -- any python works.

compare.py compares frame FIELDS, so fresh-restart-cmp on its own cannot see the checkpointed
scalars compaction_fluid_extruded / compaction_deposit_extruded / compaction_heat_extruded: they are pure accumulators with
no feedback into any field, so dropping their has_array-guarded reads in dynearthsol.cxx would
leave every field bit-exact and only the .compaction ledger wrong. Two assertions close that:

  1. the restarted run RESUMES the accumulators -- its first row is already nonzero, where a lost
     checkpoint read would start it at 0;
  2. its final row agrees with the uninterrupted run's, which is what 1 buys you.

The columns are read by the names of the header. heat_melt_debit and
heat_melt_bnd are NOT gated: both are derived at write time from already-checkpointed budget slots
and compaction_fluid_extruded, so they carry no restart state of their own.

Usage:  cf_extr_restart_check.py <fresh .compaction> <restarted .compaction>
"""
import sys

# heat_adv joins the list because its checkpoint chain is new and a
# write-scope narrower than the read-scope resumes it silently at 0 -- the exact mistake this
# check exists to catch. It is fed by update_temperature, not the eruption, so it is the
# first entry here that accumulates on a compaction-flow run with the extrusion off.
NAMES = ("led_extruded", "led_deposit", "heat_extruded", "heat_adv")
RTOL = 1e-8                                # the .compaction prints 9 significant figures


def read(path):
    """The .compaction as a list of rows, each a dict {column name without its [unit]: value}."""
    with open(path) as f:
        lines = [l for l in f if l.strip()]
    assert lines[0].startswith("#"), f"{path} has no header"
    names = [n.split("[")[0] for n in lines[0].lstrip("#").split()]
    rows = [dict(zip(names, map(float, l.split()))) for l in lines[1:]]
    if not rows:
        sys.exit(f"FAIL: {path} has no data rows")
    assert all(len(l.split()) == len(names) for l in lines[1:]), f"{path}: a row and the header differ in width"
    return rows


def check_derived(path):
    """heat_melt_debit and heat_melt_bnd are DERIVED at write time, so no baseline can gate them:
    compare.py reads frame fields, not the .compaction. But both are the SAME constant (fluid_rho0 * L)
    times a combination of other columns in the same row, so recovering that constant from one
    and predicting the other is an exact, cfg-free identity. It catches a sign flip, a wrong
    budget slot, and the [2]-vs-[7] routing mistake -- none of which any other check can see.
    """
    bad = []
    for r in read(path):
        created = -(r["led_clamped"] + r["led_voladv"]
                    + r["led_source"] + r["led_clip"] + r["led_pinned_top"]
                    + (r["led_rock"] if r["heat_rock"] == 0.0 else 0.0))
        bnd_vol = r["led_pinned_base"] + r["led_outflux_raw"] - r["led_extruded"]
        debit, bnd = r["heat_melt_debit"], r["heat_melt_bnd"]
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
        eps_vol = RTOL * (abs(r["led_pinned_base"]) + abs(r["led_outflux_raw"])
                          + abs(r["led_extruded"]))
        tol = abs(k) * eps_vol * 4.0 + RTOL * abs(pred)
        if abs(pred - bnd) > tol:
            bad.append(f"frame {int(r['frame'])}: heat_melt_bnd {bnd:.9e} but the constant recovered "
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

for name in NAMES:
    first = restarted[0][name]
    if first <= 0.0:
        fail.append(f"{name}: the restarted run's first row is {first:.6e}, so the accumulator was "
                    f"NOT resumed from the checkpoint")
    a, b = fresh[-1][name], restarted[-1][name]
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
