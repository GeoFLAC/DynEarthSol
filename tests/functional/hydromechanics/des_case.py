"""Provenance, boundary, solver and analysis helpers for the hydromechanics checks, on top of
the configuration, solver and output helpers of tests/functional/des_test_utils.py."""
import copy
import json
import math
import os
from pathlib import Path
import subprocess
import sys

import numpy as np

ROOT = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(ROOT / 'tests/functional'))
from des_test_utils import (digest, lumped_volumes, read_config as _read_config,  # noqa: E402
                            reset_boundaries, run_des, simplex_gradients, simplex_volumes, write_config)

read_config = _read_config

# [mat] option of each poroelastic property, named as in the reference modules' constructors.
MATERIAL_KEYS = dict(bulk='bulk_modulus', shear='shear_modulus', biot='biot_coeff',
                     fluid_bulk='fluid_bulk_modulus', grain_bulk='bulk_modulus_s',
                     permeability='hydraulic_perm', viscosity='fluid_visc')
FLUID_KEYS = ('fluid_bulk', 'viscosity')


def material_one_fraction(model, frame, nelem):
    """Fraction of markers of type 1 in each element of a two-rock mesh."""
    e = model.read_field(frame, 'markerset.elem').astype(int)
    material = model.read_field(frame, 'markerset.mattype').astype(int)
    assert np.all((material == 0) | (material == 1))
    counts = np.bincount(e, minlength=nelem)
    assert np.all(counts > 0)
    return np.bincount(e, weights=material, minlength=nelem)/counts


def file_hashes(paths, root=None):
    """sha256 of each file in paths, keyed by its name or, with root, by its path relative to root."""
    return {str(p.relative_to(root)) if root else p.name: digest(p) for p in sorted(paths) if p.is_file()}


def check_hashes(hashes, root):
    """Assert that each file named in hashes, relative to root, still has its recorded sha256."""
    for name, sha in hashes.items():
        assert digest(Path(root)/name) == sha, name


def write_json(path, value):
    """Write value to path as indented JSON, refusing NaN and infinity."""
    Path(path).write_text(json.dumps(value, indent=2, allow_nan=False)+'\n')


def refinement_within_budget(errors, limit):
    """Require decreasing error until the refinement meets its error budget."""
    if len(errors) < 2 or not np.isfinite(errors).all() or errors[-1] > limit:
        return False
    return all(fine < coarse or max(coarse, fine) <= limit
               for coarse, fine in zip(errors, errors[1:]))


def refinement_report(cases, paths, limits):
    """Each metric's errors along each refinement path, with refinement_within_budget.

    cases maps a case key to its result; paths maps a path name to its case keys
    from coarse to fine; limits maps a metric to its final error budget."""
    report = {}
    for name, keys in paths.items():
        report[name] = {}
        for metric, limit in limits.items():
            errors = [cases[key][metric] for key in keys]
            report[name][metric] = dict(errors=errors, limit=limit,
                                        passed=refinement_within_budget(errors, limit))
    return report


def refinement_failures(report):
    """The path and metric of each failed entry of refinement_report, with its errors."""
    return [f'{name} {metric}: {entry["errors"]}' for name, metrics in report.items()
            for metric, entry in metrics.items() if not entry['passed']]


def set_material_options(cfg, props, **mat_options):
    """Set one material's properties and reference porosity in their input sections."""
    for name, value in props.items():
        if name in MATERIAL_KEYS:
            cfg['mat'][MATERIAL_KEYS[name]] = repr(value) if name in FLUID_KEYS else f'[{value!r}]'
    cfg['mat'].update(mat_options)
    if 'porosity' in props:
        cfg['ic']['porosity_by_mattype'] = f"[{props['porosity']!r}]"


def assert_accuracy(case, **limits):
    for metric, limit in limits.items():
        error = case[metric]
        assert 0 <= error <= limit, f'Expected {metric} in [0, {limit:g}], got {error:.6g}'


def initial_porosity(cfg):
    # Some archived benchmark inputs predate the current spelling.
    old = cfg.get('ic', 'porosity', fallback=cfg.get('mat', 'porosity', fallback='[0]'))
    return json.loads(cfg.get('ic', 'porosity_by_mattype', fallback=old))


def biot_materials(cfg):
    """Biot coefficient and grain compressibility lists for the analytical comparisons."""
    mat = cfg['mat']
    bulk = np.array(json.loads(mat['bulk_modulus']), dtype=float)
    if 'bulk_modulus_s' in mat:
        grain = np.array(json.loads(mat['bulk_modulus_s']), dtype=float)
        biot = (grain-bulk)/grain
        if 'biot_coeff' in mat:
            biot = np.array(json.loads(mat['biot_coeff']), dtype=float)
        return biot, 1/grain
    biot = np.array(json.loads(mat.get('biot_coeff', '[1]')), dtype=float)
    return biot, (1-biot)/bulk


def material_properties(cfg):
    """The first material's poroelastic properties from the input."""
    mat = cfg['mat']
    values = {name: float(mat[key]) if name in FLUID_KEYS else float(json.loads(mat[key])[0])
              for name, key in MATERIAL_KEYS.items()
              if name not in ('biot', 'grain_bulk')}
    values['porosity'] = float(initial_porosity(cfg)[0])
    biot, beta_s = biot_materials(cfg)
    ks = 1/float(beta_s[0]) if beta_s[0] else math.inf
    return dict(values, biot=float(biot[0]), grain_bulk=ks)


def mean_stress_modulus(dim, bulk, shear):
    """Relate mean total stress to volume strain, using the in-plane mean in 2D."""
    return bulk + shear/3 if dim == 2 else bulk


def write_poly(path, points, edges, regions):
    """Triangle .poly file of points (x, z), edges (start, end, marker), no holes and regions
    (x, z, attribute, maximum area)."""
    with Path(path).open('w') as stream:
        stream.write(f'{len(points)} 2 0 0\n')
        for i, (x, z) in enumerate(points):
            stream.write(f'{i} {x:.17g} {z:.17g}\n')
        stream.write(f'{len(edges)} 1\n')
        for i, (start, end, marker) in enumerate(edges):
            stream.write(f'{i} {start} {end} {marker}\n')
        stream.write(f'0\n{len(regions)}\n')
        for i, (x, z, attribute, area) in enumerate(regions):
            stream.write(f'{i} {x} {z} {attribute} {area}\n')


def source_revision(root=ROOT):
    try:
        top, revision = subprocess.check_output(
            ['git', 'rev-parse', '--show-toplevel', 'HEAD'], cwd=root,
            stderr=subprocess.DEVNULL, text=True).splitlines()
    except (FileNotFoundError, subprocess.CalledProcessError):
        return None
    return revision if Path(top).resolve() == Path(root).resolve() else None


def source_diff(root=ROOT):
    return subprocess.check_output(['git', 'diff', 'HEAD', '--binary'], cwd=root)


def provenance(executable, runner, output=None):
    """Executable path and sha256, runner sha256, source commit; writes output/source.diff if given."""
    revision = source_revision()
    if output is not None and revision is not None:
        (Path(output)/'source.diff').write_bytes(source_diff())
    return dict(executable=str(executable), executable_sha256=digest(executable),
                runner_sha256=digest(runner), source_commit=revision)


def check_manifest(manifest, binary_hash):
    """Parsed binary manifest, or None, after asserting it lists binary_hash (string or entry sha256)."""
    if not manifest:
        return None
    solver = json.loads(Path(manifest).read_text())
    hashes = {value['sha256'] if isinstance(value, dict) else value for value in solver['binaries'].values()}
    assert binary_hash in hashes, (manifest, binary_hash)
    return solver


def run_solver(command, *, log, **options):
    with Path(log).open('w') as stream:
        return subprocess.run(command, stdout=stream, stderr=subprocess.STDOUT, **options)


def run_model(executable, folder, cfg, name, *, timeout=600):
    """Run cfg as model name in folder, logging to name.log, and open its output."""
    from Dynearthsol import Dynearthsol
    cfg = copy.deepcopy(cfg)
    cfg['sim']['modelname'] = name
    run_des(executable, folder, name, cfg, timeout=timeout)
    return Dynearthsol(str(folder/name))


def expect_exit(executable, folder, name, cfg, code, timeout=120, message=None):
    """Run DES expecting exit status code and message in the log; return the run, log as stdout."""
    result = run_des(executable, folder, name, cfg, timeout, check=False)
    assert result.returncode == code, (str(folder), name, result.returncode, code, result.stdout[-2500:])
    assert message is None or message in result.stdout, (str(folder), name, message, result.stdout[-2500:])
    return result


def restart_check(executable, cfg_or_path, case, steps, restart_frame, require_remesh=False,
                  require_stationary=False, timeout=240):
    """Run pt_initial_checkpoint.py into new folder case; a cfg object goes to case.cfg, the log to case.log."""
    case = Path(case)
    if isinstance(cfg_or_path, (str, Path)):
        source = Path(cfg_or_path)
    else:
        source = case.parent/(case.name+'.cfg')
        write_config(source, cfg_or_path)
    command = [sys.executable, str(ROOT/'tests/functional/pt_initial_checkpoint.py'), str(executable),
               str(source), str(case), '--steps', str(steps), '--restart-frame', str(restart_frame)]
    command += ['--require-remesh']*require_remesh + ['--require-stationary']*require_stationary
    env = dict(os.environ, OMP_NUM_THREADS='1', OPENBLAS_NUM_THREADS='1', MKL_NUM_THREADS='1')
    return run_solver(command, log=case.parent/(case.name+'.log'), env=env, check=True, timeout=timeout)


def pore_saturation_options(*laws):
    """[mat] pore saturation lists for one unsaturated_reference.SaturationLaw per material."""
    from unsaturated_reference import MODELS
    return dict(pore_saturation_option=json.dumps([MODELS.index(law.model)+1 for law in laws]),
                pore_saturation_alpha=json.dumps([law.alpha for law in laws]),
                pore_saturation_residual=json.dumps([law.sr for law in laws]),
                pore_saturation_n=json.dumps([law.n if law.n is not None else 2.0 for law in laws]))


def layer_strain(coord, conn, ezz, h, origin, height):
    """Mean element ezz in each structured layer of thickness h from z = origin."""
    distance = np.abs(coord[conn][:, :, -1].mean(axis=1) - origin)
    layer = np.floor(distance/h).astype(int)
    n = int(round(height/h))
    count = np.bincount(layer, minlength=n).astype(float)
    assert len(count) == n and count.min() > 0, 'the column mesh must be structured in layers of height h'
    return np.bincount(layer, weights=ezz, minlength=n)/count


def hydraulic_substeps(x, conn, storage, mobility, dt):
    """Hydraulic substeps of step dt: dt over the least lumped storage over absolute P1 diffusion row sum."""
    volume = simplex_volumes(x, conn)
    gradients = simplex_gradients(x, conn)
    operator = mobility*volume[:, None, None]*(gradients @ gradients.swapaxes(1, 2))
    mass, row_bound = lumped_volumes(x, conn, storage*volume), np.zeros(len(x))
    np.add.at(row_bound, conn, np.abs(operator).sum(axis=2))
    active = row_bound > 0
    return math.ceil(dt/float(np.min(mass[active]/row_bound[active])))
