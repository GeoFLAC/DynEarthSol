#!/usr/bin/env python3
"""Check that every per-mesh field is distributed by the MPI backend or listed here.

Compute ranks hold only the fields that mpi_local_fields.hpp lists; any other field
stays unallocated there, so a kernel that reads it under MPI silently does nothing or
reads stale data. This check reads the sources (no build needed): every field that a
.cxx file allocates on a Variables with `new` must be in mpi_local_fields.hpp, or in
OUTSIDE below with the reason it never needs to reach the compute ranks.
"""
import argparse
from pathlib import Path
import re
import sys

ROOT = Path(__file__).resolve().parents[3]

# Fields that stay off the compute ranks' field list, and why.
OUTSIDE = {
    # Each rank builds its own copy of the mesh topology when the mesh is partitioned.
    "connectivity": "per-rank topology", "bcflag": "per-rank topology",
    "bnormals": "per-rank topology", "neighbor": "per-rank topology",
    "top_elems": "per-rank topology",
    # Rank zero's mesh management: generation, remeshing and output.
    "connectivity_surface": "rank zero", "segment": "rank zero", "segflag": "rank zero",
    "regattr": "rank zero",
    # Rank zero's initial stress reads it.
    "ref_pressure_e": "rank zero",
    # Markers stay on rank zero; compute ranks receive the material counts.
    "elemmarkers": "markers on rank zero", "markers_in_elem": "markers on rank zero",
    # Scratch arrays that each mesh allocates for itself.
    "ntmp": "scratch", "ctmp": "scratch", "etmp": "scratch", "etmp_int": "scratch",
    "tmp_result": "scratch", "old_temperature": "physical-step baseline from local temperature",
    # Lookup tables, identical everywhere.
    "log_table": "table", "sin_table": "table", "tan_table": "table",
    # Read on rank zero only, and by the compaction-flow kernels.
    "is_top_elem": "rank zero",
    # Accepted-step sums travel in the metadata and are reduced on all ranks.
    "fluid_balance": "reduced over the ranks",
    "energy_balance": "reduced over the ranks",
    "vel_highpass_mean": "high-pass damping refused under MPI",
    # Compaction flow, thermal stress and the datum reset have no MPI kernels;
    # check_mpi_support (input.cxx) rejects them, so their fields stay on rank zero.
    "compaction": "compaction flow", "darcy_flux": "compaction flow", "divq": "compaction flow",
    "divq_avg": "compaction flow", "fluid_pressure": "compaction flow", "pf_n": "compaction flow",
    "pf_target": "compaction flow", "phi_excess_remesh": "compaction flow",
    "phi_n": "compaction flow", "rock_melt_depl": "compaction flow",
    "rock_melt_phi_eq": "compaction flow", "rock_melt_rate": "compaction flow",
    "rock_melt_rate_nmd": "compaction flow", "rock_solid_acc": "compaction flow",
    "cf_aa_hist": "compaction flow", "cf_aa_pc0": "compaction flow",
    "cf_aa_phin0": "compaction flow", "cf_aa_x": "compaction flow",
    "cf_adv_heat_rate": "compaction flow", "cf_damage": "compaction flow",
    "cf_divq_clip": "compaction flow", "cf_divq_phi": "compaction flow",
    "cf_divq_raw": "compaction flow", "cf_dphi_pl_eff": "compaction flow",
    "cf_dphi_pl_rate": "compaction flow", "cf_ev_deps": "compaction flow",
    "cf_ev_flag": "compaction flow", "cf_face_loc": "compaction flow",
    "cf_face_nb": "compaction flow", "cf_facet_F": "compaction flow",
    "cf_gate_e": "compaction flow", "cf_msrc_e": "compaction flow",
    "cf_pf_prev": "compaction flow", "cf_pf_start": "compaction flow",
    "cf_phi_vap": "compaction flow", "cf_phi_vap_start": "compaction flow",
    "cf_pj_it": "compaction flow", "cf_ps_old": "compaction flow", "cf_ps_prev": "compaction flow",
    "cf_psi_e": "compaction flow", "cf_psi_n": "compaction flow",
    "cf_psi_ref_n": "compaction flow", "cf_q_e": "compaction flow", "cf_shpd": "compaction flow",
    "cf_solid_row": "compaction flow", "cf_stress_start": "compaction flow",
    "cf_ten_max": "compaction flow", "vel_d": "compaction flow", "vel_s": "compaction flow",
    "zeta": "compaction flow",
    "temperature_old": "thermal stress",
    "datum_base_node": "datum reset",
}

ALLOCATION = re.compile(r"\b(?:var|master)\s*(?:\.|->)\s*(\w+)\s*=\s*(?:[^;]*[?:]\s*)?new\s+"
                        r"(?:double_vec|double_vec2D|array_t|tensor_t|int_vec|uint_vec|int_vec2D|conn_t|"
                        r"segment_t|segflag_t|regattr_t|elem_cache)\b")


def without_comments(text):
    text = re.sub(r"/\*.*?\*/", "", text, flags=re.S)
    return re.sub(r"//[^\n]*", "", text)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--root", type=Path, default=ROOT, help="repository root")
    root = parser.parse_args().root.resolve()

    listed = set(re.findall(r"\bF\((\w+)\)", (root / "mpi_local_fields.hpp").read_text()))
    allocated = {}
    for source in sorted(root.glob("*.cxx")):
        for name in ALLOCATION.findall(without_comments(source.read_text())):
            allocated.setdefault(name, source.name)

    missing = sorted(set(allocated) - listed - set(OUTSIDE))
    stale = sorted(set(OUTSIDE) - set(allocated))
    for name in missing:
        print(f"{allocated[name]}: '{name}' is neither in mpi_local_fields.hpp nor in OUTSIDE "
              f"of {Path(__file__).name}")
    for name in stale:
        print(f"'{name}' is in OUTSIDE but no longer allocated; remove it there")
    if missing or stale:
        print("Add a field the kernels read to mpi_local_fields.hpp (doc/mpi.md, "
              "\"Adding a distributed kernel\"); list one that never leaves rank zero in OUTSIDE.")
        return 1
    print(f"{len(allocated)} allocated per-mesh fields: "
          f"{len(set(allocated) & listed)} distributed, {len(set(allocated) & set(OUTSIDE))} outside")
    return 0


if __name__ == "__main__":
    sys.exit(main())
