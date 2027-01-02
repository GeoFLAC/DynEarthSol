#!/usr/bin/env python3
"""Check that bad config files are rejected, and with the right exit code.

Each case edits a valid 2-D config (../plane_strain_elastic/plane_strain_elastic.cfg)
into something the parser must refuse, runs the executable on it, and checks the
exit code and a piece of the message. A rejection for some other reason does not
count. The exit codes are those of utils.hpp: 10 is a config error that is not a
bad value (missing key, missing file, malformed line), 11 is a bad value or an
unknown or repeated key.

A few cases must be accepted. They guard against the parser getting stricter
than the old one did: a string value is taken whole, with its commas, spaces and
quotes, and a decimal integer may carry leading zeros.

Usage: check_bad_input.py [--exe PATH] [--exe3d PATH] [--only-3d]

--only-3d runs the 3D cases alone, with no 2D executable.
"""

from __future__ import annotations

import argparse
import os
import subprocess
import sys
import tempfile
from pathlib import Path

sys.dont_write_bytecode = True

HERE = Path(__file__).resolve().parent
REPO_ROOT = HERE.parents[2]
BASE_CFG = HERE.parent / "plane_strain_elastic" / "plane_strain_elastic.cfg"

EXIT_CONFIG = 10
EXIT_CONFIG_VALUE = 11
EXIT_CONFIG_DATA = 12
EXIT_MESH_QUALITY = 42

# Part of the message for a key or section name that is not letters, digits and _
NAME_RULE = "letters, digits and _"


def replace(old: str, new: str):
    """An edit that swaps one line; it fails loudly if the base cfg changed."""
    def edit(text: str) -> str:
        if old not in text:
            raise AssertionError(f"base cfg has no {old!r}; update the test")
        return text.replace(old, new, 1)
    return edit


def delete(old: str):
    return replace(old + "\n", "")


def prepend(extra: str):
    return lambda text: extra + "\n" + text


def append(extra: str):
    return lambda text: text + "\n" + extra + "\n"


# (name, edit, expected exit code, text the message must contain)
REJECTED = [
    ("unknown key",
     replace("[mesh]\n", "[mesh]\nbogus_key = 1\n"), EXIT_CONFIG_VALUE, "misspelled or retired"),
    ("unknown section",
     append("[nosuch]\nfoo = 1"), EXIT_CONFIG_VALUE, "misspelled or retired"),
    ("repeated scalar key",
     replace("resolution = 0.25", "resolution = 0.25\nresolution = 0.5"),
     EXIT_CONFIG_VALUE, "more than once"),
    ("repeated list key",
     replace("rho0 = [1]", "rho0 = [1]\nrho0 = [2]"), EXIT_CONFIG_VALUE, "more than once"),
    ("repeated key, once at the top of the file with its section",
     prepend("mat.rho0 = [5]"), EXIT_CONFIG_VALUE, "more than once"),
    ("same key in two blocks of the same section",
     append("[sim]\nmax_steps = 3"), EXIT_CONFIG_VALUE, "more than once"),
    ("same list key in two blocks of the same section",
     append("[mat]\nrho0 = [2]"), EXIT_CONFIG_VALUE, "more than once"),
    ("key written with its section, inside a section",
     append("[sim]\nsim.max_steps = 3"), EXIT_CONFIG_VALUE, NAME_RULE),
    ("key in double quotes",
     replace("modelname = plane-strain-elastic", '"modelname" = plane-strain-elastic'),
     EXIT_CONFIG_VALUE, NAME_RULE),
    ("key in single quotes",
     replace("modelname = plane-strain-elastic", "'modelname' = plane-strain-elastic"),
     EXIT_CONFIG_VALUE, NAME_RULE),
    ("section name in quotes",
     replace("[sim]", '["sim"]'), EXIT_CONFIG_VALUE, NAME_RULE),
    ("quoted key that repeats a list key",
     replace("rho0 = [1]", 'rho0 = [1]\n"rho0" = [2]'), EXIT_CONFIG_VALUE, NAME_RULE),
    ("key in backticks",
     replace("modelname = plane-strain-elastic", "`modelname` = plane-strain-elastic"),
     EXIT_CONFIG_VALUE, NAME_RULE),
    ("quoted key that repeats a list key, in backticks",
     replace("rho0 = [1]", "rho0 = [1]\n`rho0` = [2]"), EXIT_CONFIG_VALUE, NAME_RULE),
    ("section header in double brackets",
     replace("[sim]", "[[sim]]"), EXIT_CONFIG_VALUE, NAME_RULE),
    ("section named default",
     replace("[sim]", "[default]"), EXIT_CONFIG_VALUE, "misspelled or retired"),
    ("section name that starts with a digit",
     replace("[sim]", "[1sim]"), EXIT_CONFIG_VALUE, NAME_RULE),
    ("key that starts with a digit",
     replace("[sim]\n", "[sim]\n1steps = 5\n"), EXIT_CONFIG_VALUE, NAME_RULE),
    ("key with a hyphen",
     replace("max_steps = 2", "max-steps = 2"), EXIT_CONFIG_VALUE, NAME_RULE),
    ("key with a blank in it",
     replace("max_steps = 2", "max steps = 2"), EXIT_CONFIG_VALUE, NAME_RULE),
    ("key with a dot inside a section",
     replace("[bc]\n", "[bc]\nvbc.x0 = 1\n"), EXIT_CONFIG_VALUE, NAME_RULE),
    ("line that starts with a semicolon",
     replace("[bc]\n", "[bc]\n; vbc_x0 = 1\n"), EXIT_CONFIG_VALUE, NAME_RULE),
    ("unknown key whose value looks like a list",
     replace("[mesh]\n", "[mesh]\nbogus_key = [3]\n"), EXIT_CONFIG_VALUE, "misspelled or retired"),
    ("unknown key whose value opens with three quotes",
     replace("[mesh]\n", '[mesh]\nbogus_key = """x\n'), EXIT_CONFIG_VALUE, "misspelled or retired"),
    *((f"wall time limit '{text}'",
       replace("max_steps = 2", f"max_steps = 2\nmax_walltime = {text}"), EXIT_CONFIG_VALUE, "[D-]HH:MM:SS")
      for text in ("90", "12:30", "1-12", "00:75:00", "00:00:75", "-1", "00:00:00", "1-24:00:00", "1:2:3",
                   "00:30:00:", "00:30:00 h", "1e2:00:00")),
    ("text for a number",
     replace("resolution = 0.25", "resolution = abc"), EXIT_CONFIG_VALUE, "decimal number"),
    ("empty number",
     replace("resolution = 0.25", "resolution ="), EXIT_CONFIG_VALUE, "decimal number"),
    ("hexadecimal integer",
     replace("max_steps = 2", "max_steps = 0x10"), EXIT_CONFIG_VALUE, "decimal integer"),
    ("hexadecimal float",
     replace("xlength = 1", "xlength = 0x10"), EXIT_CONFIG_VALUE, "decimal number"),
    ("integer written as a float",
     replace("max_steps = 2", "max_steps = 1e3"), EXIT_CONFIG_VALUE, "decimal integer"),
    ("compression level below its range",
     replace("max_steps = 2", "max_steps = 2\nhdf5_compression_level = -1"), EXIT_CONFIG_VALUE, "between 0 and 9"),
    ("compression level above its range",
     replace("max_steps = 2", "max_steps = 2\nhdf5_compression_level = 10"), EXIT_CONFIG_VALUE, "between 0 and 9"),
    ("bool that is not a bool",
     replace("has_PT = no", "has_PT = maybe"), EXIT_CONFIG_VALUE, "true/false"),
    ("bool abbreviation",
     replace("has_PT = no", "has_PT = t"), EXIT_CONFIG_VALUE, "true/false"),
    ("missing required key",
     delete("xlength = 1"), EXIT_CONFIG, "required but missing"),
    ("list without brackets",
     replace("rho0 = [1]", "rho0 = 1"), EXIT_CONFIG_VALUE, "must be a list"),
    ("empty list value",
     replace("rho0 = [1]", "rho0 ="), EXIT_CONFIG_VALUE, "must be a list"),
    ("list not closed",
     replace("rho0 = [1]", "rho0 = [1"), EXIT_CONFIG_VALUE, "must be a list"),
    ("list continued on the next line",
     replace("rho0 = [1]", "rho0 = [1,\n        2]"), EXIT_CONFIG, "invalid line"),
    ("list continued after a comment",
     replace("rho0 = [1]", "rho0 = [1,  # crust\n 2]\nalpha = [2e-5]"),
     EXIT_CONFIG, "invalid line"),
    ("list of the wrong length",
     replace("rho0 = [1]", "rho0 = [1, 2]"), EXIT_CONFIG_VALUE, "must list 1 number"),
    ("text in a list",
     replace("rho0 = [1]", "rho0 = [abc]"), EXIT_CONFIG_VALUE, "must list 1 number"),
    ("list inside a list",
     replace("rho0 = [1]", "rho0 = [[1]]"), EXIT_CONFIG_VALUE, "must be a list"),
    ("quoted list element",
     replace("rho0 = [1]", 'rho0 = ["1"]'), EXIT_CONFIG_VALUE, "must be a list"),
    ("empty list element",
     replace("rho0 = [1]", "rho0 = [1,,]"), EXIT_CONFIG_VALUE, "must be a list"),
    ("list element with a blank in it",
     replace("rho0 = [1]", "rho0 = [1 2]"), EXIT_CONFIG_VALUE, "must be a list"),
    ("unknown derived-field name",
     append("[sim]\nderived_fields = [invariants, heatflux]"), EXIT_CONFIG_VALUE,
     "sim.derived_fields lists 'heatflux'"),
    ("derived-field name with an underscore",
     append("[sim]\nderived_fields = [heat_flux]"), EXIT_CONFIG_VALUE, "must be a list"),
    ("list of only a comma",
     replace("rho0 = [1]", "rho0 = [,]"), EXIT_CONFIG_VALUE, "must be a list"),
    ("empty bool",
     replace("has_PT = no", "has_PT ="), EXIT_CONFIG_VALUE, "true/false"),
    ("string value opening with three double quotes",
     replace("modelname = plane-strain-elastic", 'modelname = """abc'),
     EXIT_CONFIG_VALUE, "three quotes"),
    ("string value opening with three single quotes",
     replace("modelname = plane-strain-elastic", "modelname = '''abc"),
     EXIT_CONFIG_VALUE, "three quotes"),
    ("string value opening with [",
     replace("modelname = plane-strain-elastic", "modelname = [abc"),
     EXIT_CONFIG_VALUE, "not a list"),
    ("line without an equals sign",
     replace("[bc]\n", "[bc]\nvbc_x0\n"), EXIT_CONFIG, "invalid line"),
    ("section header not closed",
     replace("[bc]", "[bc"), EXIT_CONFIG, "invalid line"),
    ("key with no name",
     replace("[bc]\n", "[bc]\n= 1\n"), EXIT_CONFIG_VALUE, "unrecognised option"),
    ("surface process option that does not exist (2 was never implemented)",
     replace("surface_process_option = 0", "surface_process_option = 2"),
     EXIT_CONFIG_VALUE, "surface_process_option = 2 is not one of"),
    ("negative surface diffusivity",
     replace("surface_process_option = 0", "surface_process_option = 1\nsurface_diffusivity = -1"),
     EXIT_CONFIG_VALUE, "control.surface_diffusivity must be finite and nonnegative"),
    ("non-finite surface diffusivity",
     replace("surface_process_option = 0", "surface_process_option = 1\nsurface_diffusivity = nan"),
     EXIT_CONFIG_VALUE, "control.surface_diffusivity must be finite and nonnegative"),
    ("negative terrigenous diffusivity ratio",
     replace("surface_process_option = 0", "surface_process_option = 1\nsurf_diff_ratio_terrig = -1"),
     EXIT_CONFIG_VALUE, "control.surf_diff_ratio_terrig must be finite and nonnegative"),
    ("non-finite marine diffusivity ratio",
     replace("surface_process_option = 0", "surface_process_option = 1\nsurf_diff_ratio_marine = inf"),
     EXIT_CONFIG_VALUE, "control.surf_diff_ratio_marine must be finite and nonnegative"),
    ("overflow in scaled surface diffusivity",
     replace("surface_process_option = 0", "surface_process_option = 1\nsurface_diffusivity = 1e308\n"
             "surf_diff_ratio_terrig = 2"),
     EXIT_CONFIG_VALUE, "the largest diffusion ratio must be finite"),
    ("high-pass damping rate = -1",
     replace("damping_factor = 1", "damping_factor = 1\nhighpass_damping_rate = -1"),
     EXIT_CONFIG_VALUE, "control.highpass_damping_rate must be finite and nonnegative"),
    ("high-pass damping rate = nan",
     replace("damping_factor = 1", "damping_factor = 1\nhighpass_damping_rate = nan"),
     EXIT_CONFIG_VALUE, "control.highpass_damping_rate must be finite and nonnegative"),
    ("high-pass damping rate = inf",
     replace("damping_factor = 1", "damping_factor = 1\nhighpass_damping_rate = inf"),
     EXIT_CONFIG_VALUE, "control.highpass_damping_rate must be finite and nonnegative"),
    ("high-pass damping on without an averaging time",
     replace("damping_factor = 1", "damping_factor = 1\nhas_highpass_damping = yes"),
     EXIT_CONFIG_VALUE, "needs control.highpass_averaging_time > 0"),
    ("high-pass damping with global velocity scaling",
     replace("use_global_velocity_scaling = no", "use_global_velocity_scaling = yes\n"
             "has_highpass_damping = yes\nhighpass_averaging_time = 1e9"),
     EXIT_CONFIG_VALUE, "not supported with control.use_global_velocity_scaling"),
    ("high-pass averaging time = -1",
     replace("damping_factor = 1", "damping_factor = 1\nhighpass_averaging_time = -1"),
     EXIT_CONFIG_VALUE, "control.highpass_averaging_time must be finite and nonnegative"),
    ("high-pass averaging time = nan",
     replace("damping_factor = 1", "damping_factor = 1\nhighpass_averaging_time = nan"),
     EXIT_CONFIG_VALUE, "control.highpass_averaging_time must be finite and nonnegative"),
    ("high-pass averaging time = inf",
     replace("damping_factor = 1", "damping_factor = 1\nhighpass_averaging_time = inf"),
     EXIT_CONFIG_VALUE, "control.highpass_averaging_time must be finite and nonnegative"),
    ("negative hydraulic multiplier",
     replace("[control]\n", "[control]\nhydraulic_dt_multiplier = -1\n"),
     EXIT_CONFIG_VALUE, "control.hydraulic_dt_multiplier must be nonnegative."),
    ("automatic hydraulic timing is rejected when unsupported",
     replace("has_hydraulic_diffusion = no",
             "has_hydraulic_diffusion = yes\nhydraulic_dt_multiplier = 0"),
     EXIT_CONFIG_VALUE, "hydraulic_dt_multiplier = 0 requires control.has_local_time_stepping=yes"),
    ("hydraulic substeps above one with a fixed timestep",
     replace("has_hydraulic_diffusion = no",
             "has_hydraulic_diffusion = yes\nhydraulic_dt_multiplier = 8"),
     EXIT_CONFIG_VALUE, "control.hydraulic_dt_multiplier above 1 requires control.fixed_dt=0."),
    ("temperature option 90, retired for 91",
     replace("[ic]\n", "[ic]\ntemperature_option = 90\n"), EXIT_CONFIG_VALUE,
     "ic.temperature_option 90 is retired: use 91"),
    ("viscosity limits in the wrong order",
     replace("[mat]\n", "[mat]\nmin_viscosity = 1e25\n"), EXIT_CONFIG_VALUE,
     "must not be above mat.max_viscosity"),
    ("remeshing_option 2",
     replace("remeshing_option = 0", "remeshing_option = 2"), EXIT_CONFIG_VALUE, "0, 1, 12 or 13"),
    ("remeshing_option 11",
     replace("remeshing_option = 0", "remeshing_option = 11"), EXIT_CONFIG_VALUE, "0, 1, 12 or 13"),
    ("unreleased fault source section name",
     append("[source]\nslip_option = 0"),
     EXIT_CONFIG_VALUE, "unrecognised option 'source.slip_option'"),
]


def mesh_options(**values):
    """An edit that sets [mesh] options the base cfg leaves at their defaults."""
    return replace("[mesh]\n", "[mesh]\n" + "".join(f"{k} = {v}\n" for k, v in values.items()))


# (mesh option, values it must refuse, part of the message); a NaN must fail every range test
BAD_MESH_VALUES = [
    ("smallest_size", ["-0.01", "nan", "inf"], "mesh.smallest_size must be finite and nonnegative"),
    ("largest_size", ["0", "nan", "inf"], "mesh.largest_size must be finite and positive"),
    ("min_quality", ["-0.1", "1.5", "nan"], "mesh.min_quality must be between 0 and 1"),
    ("min_angle", ["60", "nan", "inf", "-inf"], "mesh.min_angle must be finite and at most 34"),
    ("mmg_hausd_factor", ["0", "-0.01", "nan", "inf"], "mesh.mmg_hausd_factor must be finite and positive"),
    ("mmg_init_coarsening_factor", ["1e-100", "nan", "inf"],
     "mesh.mmg_init_coarsening_factor must be finite and >= 1"),
    ("mmg_metric_refine_coeff", ["-1", "nan", "inf"],
     "mesh.mmg_metric_refine_coeff must be finite and non-negative"),
    ("mmg_remesh_defensive_tiny_ratio", ["0.5", "nan", "inf"],
     "mesh.mmg_remesh_defensive_tiny_ratio must be finite and >= 1"),
    ("mmg_remesh_defensive_quality_ratio", ["nan", "inf"], "mesh.mmg_remesh_defensive_quality_ratio must be finite"),
    ("mmg_remesh_size_recovery_ratio", ["nan", "inf"], "mesh.mmg_remesh_size_recovery_ratio must be 0 (off) or a finite"),
    ("remesh_deborah_min", ["nan"], "mesh.remesh_deborah_min must be positive"),
    ("remesh_deborah_max", ["inf"], "less than a finite mesh.remesh_deborah_max"),
    ("mmg_aniso_wall_ratio", ["0.5", "nan", "inf"], "mesh.mmg_aniso_wall_ratio must be 0 (off) or a finite"),
]
REJECTED += [(f"mesh.{key} = {v}", mesh_options(**{key: v}), EXIT_CONFIG_VALUE, text)
             for key, values, text in BAD_MESH_VALUES for v in values]
REJECTED.append(("mesh.smallest_size = 0 on a moving unstructured 2D mesh",
                 lambda text: mesh_options(smallest_size="0")(
                     replace("has_moving_mesh = no", "has_moving_mesh = yes")(text)),
                 EXIT_CONFIG_VALUE, "mesh.smallest_size must be positive in 2D"))

def chain(*edits):
    """Apply edits in order."""
    def edit(text: str) -> str:
        for e in edits:
            text = e(text)
        return text
    return edit


def section_lines(section: str, *lines: str):
    return replace(f"[{section}]\n", f"[{section}]\n" + "".join(line + "\n" for line in lines))


def mat_lines(*lines: str):
    return section_lines("mat", *lines)


# Love's A, C, L, N, F in Pa with positive elastic energy.
TI_STIFFNESS = "ti_stiffness = [4.67e8, 5e8, 1.5e8, 2e8, 1.5e8]"
TI_ELASTIC = chain(delete("bulk_modulus = [2.0e8]"), delete("shear_modulus = [2.0e8]"),
                   mat_lines(TI_STIFFNESS))
REJECTED += [
    ("TI stiffness beside bulk_modulus and shear_modulus", mat_lines(TI_STIFFNESS),
     EXIT_CONFIG_VALUE, "omit mat.bulk_modulus and mat.shear_modulus"),
    ("TI stiffness without positive elastic energy",
     chain(delete("bulk_modulus = [2.0e8]"), delete("shear_modulus = [2.0e8]"),
           mat_lines("ti_stiffness = [4.67e8, 5e8, 1.5e8, 2e8, 4e8]")),
     EXIT_CONFIG_VALUE, "positive elastic energy"),
    ("TI ratios and a factor tensor for one transport law",
     mat_lines("ti_permeability_ratios = [1, 3]", "permeability_factor_tensor = [1, 1, 3, 0, 0, 0]"),
     EXIT_CONFIG_VALUE, "Specify only one of mat.ti_permeability_ratios and mat.permeability_factor_tensor"),
    ("TI axis with no law that uses it",
     mat_lines("ti_axis = [1, 0, 0]", "conductivity_factor_tensor = [1, 1, 3, 0, 0, 0]"),
     EXIT_CONFIG_VALUE, "mat.ti_axis requires"),
    ("TI stiffness with hydraulics and compressible grains",
     chain(TI_ELASTIC,
           replace("has_hydraulic_diffusion = no",
                   "has_hydraulic_diffusion = yes\nhas_poroelastic_pressure_feedback = yes"),
           replace("weakzone_option = 0", "weakzone_option = 0\nporosity_by_mattype = [0.2]"),
           mat_lines("biot_coeff = [0.9]")),
     EXIT_CONFIG_VALUE, "requires incompressible grains"),
    ("thermal pressurization with TI stiffness",
     chain(TI_ELASTIC,
           replace("has_thermal_diffusion = no",
                   "has_thermal_diffusion = yes\nhas_thermal_pressurization = yes"),
           replace("has_hydraulic_diffusion = no",
                   "has_hydraulic_diffusion = yes\nhas_poroelastic_pressure_feedback = yes"),
           replace("weakzone_option = 0", "weakzone_option = 0\nporosity_by_mattype = [0.2]")),
     EXIT_CONFIG_VALUE, "Thermal pressurization requires isotropic elastic stiffness"),
]

def bottom_restore(*changes):
    """A box on a restored Winkler bottom, which the solver accepts, with (old, new) lines changed."""
    lines = {"gravity = 0": "gravity = 10",
             "remeshing_option = 0": "remeshing_option = 1\nis_restoring_bottom_every_step = yes",
             "has_moving_mesh = no": "has_moving_mesh = yes",
             "has_winkler_foundation = no": "has_winkler_foundation = yes",
             **dict(changes)}
    return chain(*(replace(old, new) for old, new in lines.items()))


REJECTED += [
    (f"mesh.is_restoring_bottom_every_step with {new.strip()}".replace("\n", ", "), bottom_restore((old, new)),
     EXIT_CONFIG_VALUE, "mesh.is_restoring_bottom_every_step needs " + needs)
    for old, new, needs in (
        ("gravity = 0", "gravity = 0 ", "bc.has_winkler_foundation = yes and gravity"),
        ("has_winkler_foundation = no", "has_winkler_foundation = no ", "bc.has_winkler_foundation = yes and gravity"),
        ("has_moving_mesh = no", "has_moving_mesh = no ", "control.has_moving_mesh = yes"),
        ("remeshing_option = 0", "remeshing_option = 12\nis_restoring_bottom_every_step = yes",
         "mesh.remeshing_option 1 or 13"),
        ("has_water_loading = no", "has_water_loading = no\nwinkler_delta_rho = 10", "bc.winkler_delta_rho = 0"),
        ("has_elastic_foundation = no", "has_elastic_foundation = yes", "bc.has_elastic_foundation = no"),
        ("resolution = 0.25", "resolution = 0.25\nremesh_bottom_material = 0", "mesh.remesh_bottom_material = -1"),
        ("rheology_type = elastic", "rheology_type = viscous", "another mat.rheology_type than viscous"),
        ("has_hydraulic_diffusion = no", "has_hydraulic_diffusion = yes", "control.has_hydraulic_diffusion = no"),
    )]
REJECTED.append(("mesh.is_restoring_bottom_every_step with one layer of elements",
                 bottom_restore(("resolution = 0.25", "resolution = 1")),
                 EXIT_MESH_QUALITY, "touches the top and the bottom"))

# Compaction flow: what it cannot run with, and what its fluid, its permeability law and its start need.
COMPACTION_FLOW = chain(section_lines("control", "porosity_evolution_option = 3"),
                        replace("has_moving_mesh = no", "has_moving_mesh = yes"),
                        replace("is_using_mixed_stress = no", "is_using_mixed_stress = yes"))
THRESHOLD_LAW = mat_lines("permeability_evolution_option = 3", "permeability_reference_porosity = [0.05]")
CREEP = replace("rheology_type = elastic", "rheology_type = maxwell")
TWO_MATERIALS = replace("num_materials = 1", "num_materials = 2")
REJECTED += [
    (f"compaction flow with {what}", chain(COMPACTION_FLOW, *edits), EXIT_CONFIG_VALUE, f"does not support {what}")
    for what, *edits in [
        ("control.has_PT", replace("has_PT = no", "has_PT = yes")),
        ("control.has_hydraulic_diffusion",
         replace("has_hydraulic_diffusion = no", "has_hydraulic_diffusion = yes")),
        ("control.fluid_mass_option = 1", section_lines("control", "fluid_mass_option = 1")),
        ("control.has_highpass_damping",
         section_lines("control", "has_highpass_damping = yes", "highpass_averaging_time = 1e9")),
        ("control.has_shear_heating", section_lines("control", "has_shear_heating = yes")),
        ("mesh.force_balanced_stress_remap", section_lines("mesh", "force_balanced_stress_remap = yes")),
        ("control.is_using_mixed_stress = no",
         replace("is_using_mixed_stress = yes", "is_using_mixed_stress = no")),
        ("control.is_quasi_static = no", section_lines("control", "is_quasi_static = no")),
        ("ic.isostasy_adjustment_time_in_yr", section_lines("ic", "isostasy_adjustment_time_in_yr = 1")),
        ("control.has_moving_mesh = no", replace("has_moving_mesh = yes", "has_moving_mesh = no")),
        ("mat.ti_permeability_ratios", mat_lines("ti_permeability_ratios = [2, 1]")),
        ("bc.hbc_reference_depth_*", section_lines("bc", "hbc_z1 = 2", "hbc_reference_depth_z1 = 0")),
        *(("a plastic mat.rheology_type", replace("rheology_type = elastic", f"rheology_type = {law}"))
          for law in ("elasto-plastic", "elasto-visco-plastic", "elasto-plastic-rate-state-friction",
                      "elasto-duvautlions")),
        ("mat.rheology_type = viscous", replace("rheology_type = elastic", "rheology_type = viscous")),
        ("mat.biot_coeff other than 1", mat_lines("biot_coeff = [0.8]")),
        ("mat.biot_coeff other than 1 or mat.bulk_modulus_s", mat_lines("bulk_modulus_s = [4e10]")),
    ]
]
REJECTED += [
    ("a porosity option that has no code", section_lines("control", "porosity_evolution_option = 4"),
     EXIT_CONFIG_VALUE, "control.porosity_evolution_option must be 0, 1, 2 or 3"),
    ("a prescribed pressure at a side of compaction flow",
     chain(COMPACTION_FLOW, THRESHOLD_LAW, section_lines("bc", "hbc_x1 = 2")),
     EXIT_CONFIG_VALUE, "Compaction flow takes bc.hbc_x1 = 0, 3, not 2"),
    ("an open top of compaction flow that holds its first pressure",
     chain(COMPACTION_FLOW, THRESHOLD_LAW, section_lines("bc", "hbc_z1 = 1")),
     EXIT_CONFIG_VALUE, "Compaction flow takes bc.hbc_z1 = 0, 3 or 2, not 1"),
    ("a fluid without weight under compaction flow",
     chain(COMPACTION_FLOW, THRESHOLD_LAW, mat_lines("fluid_rho0 = 0")),
     EXIT_CONFIG_VALUE, "requires positive finite mat.fluid_rho0"),
    ("a porosity blob that reaches 1",
     chain(COMPACTION_FLOW, THRESHOLD_LAW,
           section_lines("ic", "porosity_option = 1", "porosity_by_mattype = [0.2]", "porosity_blob_amplitude = 0.8")),
     EXIT_CONFIG_VALUE, "in [0, 1)"),
    ("a porosity blob without a size",
     chain(COMPACTION_FLOW, THRESHOLD_LAW, section_lines("ic", "porosity_option = 1", "porosity_blob_radius = 0")),
     EXIT_CONFIG_VALUE, "requires a positive ic.porosity_blob_radius"),
    ("a porosity blob without compaction flow", section_lines("ic", "porosity_option = 1"),
     EXIT_CONFIG_VALUE, "ic.porosity_option must be 0"),
    ("the lithostatic pressure start without compaction flow", section_lines("ic", "pore_pressure_option = 3"),
     EXIT_CONFIG_VALUE, "ic.pore_pressure_option 0 and 3, and only it takes 3"),
    ("a uniform pressure start under compaction flow",
     chain(COMPACTION_FLOW, section_lines("ic", "pore_pressure_option = 2")),
     EXIT_CONFIG_VALUE, "ic.pore_pressure_option 0 and 3, and only it takes 3"),
    ("a permeability law that has no code", mat_lines("permeability_evolution_option = 4"),
     EXIT_CONFIG_VALUE, "mat.permeability_evolution_option must be 0, 1, 2 or 3"),
    ("compaction flow without its permeability law", COMPACTION_FLOW,
     EXIT_CONFIG_VALUE, "Compaction flow requires mat.permeability_evolution_option = 3 and"),
    ("compaction flow with the power law",
     chain(COMPACTION_FLOW, mat_lines("permeability_evolution_option = 2")),
     EXIT_CONFIG_VALUE, "Compaction flow requires mat.permeability_evolution_option = 3 and"),
    ("the threshold permeability law without compaction flow", THRESHOLD_LAW,
     EXIT_CONFIG_VALUE, "mat.permeability_evolution_option = 3 requires compaction flow"),
    ("a percolation threshold without the threshold law", mat_lines("percolation_threshold = [0.02]"),
     EXIT_CONFIG_VALUE, "mat.percolation_threshold requires mat.permeability_evolution_option = 3"),
    ("the threshold law without its reference porosity",
     chain(COMPACTION_FLOW, mat_lines("permeability_evolution_option = 3")),
     EXIT_CONFIG_VALUE, "mat.permeability_reference_porosity, the porosity at which"),
    ("the threshold law with an empty reference porosity",
     chain(COMPACTION_FLOW, mat_lines("permeability_evolution_option = 3", "permeability_reference_porosity = []"),
           section_lines("ic", "porosity_by_mattype = [0.03]")),
     EXIT_CONFIG_VALUE, "mat.permeability_reference_porosity, the porosity at which"),
    ("a reference porosity at the percolation threshold",
     chain(COMPACTION_FLOW, THRESHOLD_LAW, mat_lines("percolation_threshold = [0.05]")),
     EXIT_CONFIG_VALUE, "0 <= mat.percolation_threshold < mat.permeability_reference_porosity < 1"),
    ("a reference porosity of 1",
     chain(COMPACTION_FLOW, mat_lines("permeability_evolution_option = 3", "permeability_reference_porosity = [1]")),
     EXIT_CONFIG_VALUE, "0 <= mat.percolation_threshold < mat.permeability_reference_porosity < 1"),
    ("a negative permeability under compaction flow",
     chain(COMPACTION_FLOW, THRESHOLD_LAW, mat_lines("hydraulic_perm = [-1e-14]")),
     EXIT_CONFIG_VALUE, "nonnegative finite mat.hydraulic_perm"),
    ("a compaction viscosity that is not given",
     chain(COMPACTION_FLOW, THRESHOLD_LAW, CREEP),
     EXIT_CONFIG_VALUE, "positive finite mat.compaction_viscosity_ratio, which has no default"),
    ("a solid without resistance to compaction",
     chain(COMPACTION_FLOW, THRESHOLD_LAW, CREEP, mat_lines("compaction_viscosity_ratio = [0]")),
     EXIT_CONFIG_VALUE, "positive finite mat.compaction_viscosity_ratio"),
    ("a compaction viscosity that rises with the porosity",
     chain(COMPACTION_FLOW, THRESHOLD_LAW, CREEP,
           mat_lines("compaction_viscosity_ratio = [1]", "compaction_viscosity_exponent = [-1]")),
     EXIT_CONFIG_VALUE, "nonnegative finite mat.compaction_viscosity_exponent"),
]

# (name, edit, check on the files the run leaves in its directory)
ACCEPTED = [
    ("mesh.is_restoring_bottom_every_step", bottom_restore(), None),
    ("unchanged config", lambda t: t, None),
    *((f"wall time limit '{text}'", replace("max_steps = 2", f"max_steps = 2\nmax_walltime = {text}"), None)
      for text in ("1-12:00:00", "36:00:00", "00:30:00", "0:30:00", "0-23:59:59")),
    ("mesh.smallest_size = 0 on a fixed Triangle mesh", mesh_options(smallest_size="0"), None),
    ("comment after a value and after a list",
     replace("rho0 = [1]", "rho0 = [1]   # density"), None),
    ("leading zeros on a decimal integer",
     replace("max_steps = 2", "max_steps = 02"), None),
    ("every derived-field name",
     append("[sim]\nderived_fields = [initial-position, invariants, tensor-components, "
            "principal-stress, heat-flux, darcy-flux, reference-pressure]"), None),
    ("no derived field",
     append("[sim]\nderived_fields = []"), None),
    ("derived fields on",
     append("[sim]\nhas_derived_fields = yes\nderived_fields = [invariants, heat-flux]"), None),
    ("list with a trailing comma and blanks",
     replace("rho0 = [1]", "rho0 = [ 1 , ]"), None),
    ("one section opened twice, its keys split between the blocks",
     lambda text: append("[sim]\nmax_steps = 2")(delete("max_steps = 2")(text)), None),
    ("a section header repeated with no keys under it",
     append("[sim]"), None),
    ("a key written with its section, at the top of the file",
     lambda text: prepend("mat.rho0 = [1]")(delete("rho0 = [1]")(text)), None),
    ("a single quote that is never closed",
     replace("modelname = plane-strain-elastic", "modelname = 'abc"), "'abc"),
    ("string kept whole: commas, spaces and quotes",
     replace("modelname = plane-strain-elastic", 'modelname = "a,b  c"'), '"a,b  c"'),
    ("mesh options at the ends of their ranges",
     mesh_options(smallest_size="1e-6", min_quality="1", min_angle="34", mmg_init_coarsening_factor="1",
                  mmg_remesh_defensive_tiny_ratio="1", mmg_aniso_wall_ratio="1"), None),
    ("TI stiffness in place of bulk_modulus and shear_modulus", TI_ELASTIC, None),
    ("compaction flow", chain(COMPACTION_FLOW, THRESHOLD_LAW), None),
    ("compaction flow through the top and the base",
     chain(COMPACTION_FLOW, THRESHOLD_LAW, section_lines("bc", "hbc_z1 = 2", "hbc_z0 = 3", "hbc_val_z0 = -1e-12")),
     None),
    ("compaction flow with a reference porosity and a threshold for each material",
     chain(COMPACTION_FLOW, TWO_MATERIALS,
           mat_lines("permeability_evolution_option = 3", "permeability_reference_porosity = [0.05, 0.1]",
                     "percolation_threshold = [0, 0.02]"),
           section_lines("ic", "porosity_by_mattype = [0.01, 0]")), None),
    ("TI transport ratios about a tilted axis",
     mat_lines("ti_axis = [0.6, 0, 0.8]", "ti_permeability_ratios = [1, 3]",
               "conductivity_factor_tensor = [1, 1, 3, 0, 0.5, 0]"), None),
]


# A .poly mesh 3000 km deep, below the 2891 km of the PREM table.
DEEP_POLY = """\
4 2 0 0
0 0 0
1 0 -3000e3
2 1000e3 -3000e3
3 1000e3 0
4 1
0 0 1 1
1 1 2 16
2 2 3 2
3 3 0 32
0
1
0 500e3 -1500e3 0 1
"""

# PREM is read only with gravity and more than one material (input resets
# ref_pressure_option to 0 for one). The first case checks mesh.zlength at input, the
# second a mesh imported from DEEP_POLY that is deeper than its mesh.zlength.
def prem(zlength: str, mesh: str = ""):
    edits = [replace("gravity = 0", "gravity = 10\nref_pressure_option = 1"),
             replace("zlength = 1", f"zlength = {zlength}"),
             replace("resolution = 0.25", "resolution = 1e6" + mesh),
             replace("num_materials = 1", "num_materials = 2"),
             replace("rho0 = [1]", "rho0 = [1, 1]"),
             replace("alpha = [0]", "alpha = [0, 0]"),
             replace("bulk_modulus = [2.0e8]", "bulk_modulus = [2.0e8, 2.0e8]"),
             replace("shear_modulus = [2.0e8]", "shear_modulus = [2.0e8, 2.0e8]")]
    def edit(text: str) -> str:
        for e in edits:
            text = e(text)
        return text
    return edit


PREM_REJECTED = [
    ("mesh.zlength deeper than the PREM table",
     prem("3000e3"), "but mesh.zlength = 3000000 m"),
    ("imported mesh deeper than the PREM table and than mesh.zlength",
     prem("2800e3", "\nmeshing_option = 91\npoly_filename = deep.poly"),
     "but the mesh reaches 3000000 m"),
]


def run(exe: Path, cfg_text: str, workdir: Path, filename: str = "case.cfg"):
    cfg = workdir / filename
    cfg.write_text(cfg_text)
    env = os.environ.copy()
    env["OMP_NUM_THREADS"] = "1"
    return subprocess.run([str(exe), str(cfg)], cwd=workdir, env=env, timeout=120,
                          stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)


def report(failures: list[str], count: int) -> int:
    """Print the failed cases, or that all COUNT cases passed; return the exit code."""
    if failures:
        print(f"\n{len(failures)} case(s) failed:", file=sys.stderr)
        for line in failures:
            print(f"  {line}", file=sys.stderr)
        return 1
    print(f"\nall {count} cases behave as required")
    return 0


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--exe", type=Path, default=REPO_ROOT / "dynearthsol2d")
    parser.add_argument("--exe3d", type=Path, help="Optional 3D solver for TetGen input checks")
    parser.add_argument("--only-3d", action="store_true", help="Run the 3D cases alone")
    args = parser.parse_args()
    if args.only_3d and not args.exe3d:
        parser.error("--only-3d needs --exe3d")
    exe = args.exe.resolve()
    if not args.only_3d and not exe.is_file():
        raise FileNotFoundError(f"executable not found: {exe}")
    base = BASE_CFG.read_text()

    failures = []

    def check(name, ok, detail):
        print(f"{'ok  ' if ok else 'FAIL'} {name}")
        if not ok:
            failures.append(f"{name}: {detail}")

    tested_3d = 0
    if args.exe3d:
        exe3d = args.exe3d.resolve()
        base3d = (HERE.parent / "3d-evp-regular.cfg").read_text()
        for key, values in (("max_ratio", ("nan", "inf", "-inf", "0.5")),
                            ("min_tet_angle", ("nan", "inf", "-inf", "-1", "45", "46", "90"))):
            for value in values:
                with tempfile.TemporaryDirectory(prefix="des-bad-input-3d-") as tmp:
                    result = run(exe3d, mesh_options(**{key: value})(base3d), Path(tmp))
                    check(f"rejects: mesh.{key} = {value} (3D)",
                          result.returncode == EXIT_CONFIG_VALUE and
                          f"mesh.{key} must be finite" in result.stdout,
                          f"want a {key} error (exit {EXIT_CONFIG_VALUE}), got "
                          f"exit {result.returncode}: {result.stdout.strip().splitlines()[-4:]}")
                    tested_3d += 1

    if args.only_3d:
        return report(failures, tested_3d)

    for name, edit, code, text in REJECTED:
        with tempfile.TemporaryDirectory(prefix="des-bad-input-") as tmp:
            result = run(exe, edit(base), Path(tmp))
            tail = result.stdout.strip().splitlines()[-4:]
            check(f"rejects: {name}", result.returncode == code and text in result.stdout,
                  f"want exit {code} and {text!r}, got exit {result.returncode}: {tail}")

    # Keep a valid first row so silently skipping a malformed row cannot pass as an empty table.
    patch = "0.5 0 -0.5 0 45 90 0.01 0.4 0.4"
    malformed = (patch + " junk", "+", patch + " 1", patch.replace("0.01", "nan"))
    bad_subfaults = [(row, "must list 9 finite numbers") for row in malformed]
    bad_subfaults.append(("0.5 0 -0.5 0 45 90 1e200 0.4 1e200",
                          "must give a finite, positive area and slip potency"))
    for row, diagnostic in bad_subfaults:
        with tempfile.TemporaryDirectory(prefix="des-bad-input-") as tmp:
            folder = Path(tmp)
            (folder / "subfaults.txt").write_text(patch + " # valid comment\n" + row + "\n")
            cfg = append("[slip_source]\nslip_option = 3\nsubfault_filename = subfaults.txt")(base)
            result = run(exe, cfg, folder)
            message = f"subfaults.txt:2 {diagnostic}"
            check(f"rejects: subfault row {row!r}", result.returncode == EXIT_CONFIG_DATA
                  and message in result.stdout, result.stdout.strip().splitlines()[-4:])

    source = {"slip_option": "1", "patch_center": "[0.5, -0.5]", "patch_dip": "45",
              "patch_rake": "90", "patch_width": "0.4", "patch_slip": "0.01"}
    nonfinite_source = (("slip_duration_in_yr", "nan"), ("slip_duration_in_yr", "inf"),
                        ("slip_start_time_in_yr", "1e308"), ("patch_width", "inf"),
                        ("band_halfwidth", "inf"), ("patch_strike", "nan"))
    bad_source = [({key: value}, f"slip_source.{key}") for key, value in nonfinite_source]
    bad_source.append(({"patch_width": "1e200", "patch_slip": "1e200"}, "area and slip potency"))
    for invalid, diagnostic in bad_source:
        with tempfile.TemporaryDirectory(prefix="des-bad-input-") as tmp:
            settings = "\n".join(f"{name} = {setting}" for name, setting in {**source, **invalid}.items())
            result = run(exe, append("[slip_source]\n" + settings)(base), Path(tmp))
            label = ", ".join(f"slip_source.{key} = {value}" for key, value in invalid.items())
            check(f"rejects: {label}", result.returncode == EXIT_CONFIG_VALUE
                  and diagnostic in result.stdout, result.stdout.strip().splitlines()[-4:])

    for name, edit, text in PREM_REJECTED:
        with tempfile.TemporaryDirectory(prefix="des-bad-input-") as tmp:
            (Path(tmp) / "deep.poly").write_text(DEEP_POLY)
            result = run(exe, edit(base), Path(tmp))
            tail = result.stdout.strip().splitlines()[-4:]
            check(f"rejects: {name}", result.returncode == EXIT_CONFIG_VALUE and text in result.stdout,
                  f"want exit {EXIT_CONFIG_VALUE} and {text!r}, got exit {result.returncode}: {tail}")

    with tempfile.TemporaryDirectory(prefix="des-bad-input-") as tmp:
        missing = subprocess.run([str(exe), str(Path(tmp) / "nosuch.cfg")], cwd=tmp,
                                 stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)
        check("rejects: file that does not exist", missing.returncode == EXIT_CONFIG,
              f"want exit {EXIT_CONFIG}, got {missing.returncode}")
        folder = subprocess.run([str(exe), tmp], cwd=tmp,
                                stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)
        check("rejects: a directory in place of the file", folder.returncode == EXIT_CONFIG,
              f"want exit {EXIT_CONFIG}, got {folder.returncode}")

    for name, edit, prefix in ACCEPTED:
        with tempfile.TemporaryDirectory(prefix="des-bad-input-") as tmp:
            result = run(exe, edit(base), Path(tmp))
            ok = result.returncode == 0
            detail = f"want exit 0, got {result.returncode}: {result.stdout.strip().splitlines()[-4:]}"
            if ok and prefix:
                names = [p.name for p in Path(tmp).iterdir() if p.name.startswith(prefix)]
                ok = bool(names)
                detail = f"no output file starts with {prefix!r}"
            check(f"accepts: {name}", ok, detail)

    count = (len(REJECTED) + len(bad_subfaults) + len(bad_source)
             + len(PREM_REJECTED) + len(ACCEPTED) + 2 + tested_3d)
    return report(failures, count)


if __name__ == "__main__":
    sys.exit(main())
