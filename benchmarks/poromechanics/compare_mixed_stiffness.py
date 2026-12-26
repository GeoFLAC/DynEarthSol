#!/usr/bin/env python3
"""Compare dry stresses on the same two-layer core complex at the same time."""

import argparse
from pathlib import Path
import sys

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
sys.path[:0] = [str(ROOT), str(ROOT/'tests/functional/hydromechanics')]
from Dynearthsol import Dynearthsol, scan_frames
from des_case import digest, read_config, run_des, write_json
from des_test_utils import simplex_volumes


def configuration():
    cfg = read_config(ROOT/'examples/core-complex.cfg')
    # Preserve the forcing and rheology. Only the elastic moduli differ by layer.
    cfg['ic'].update(mattype_option='1', num_mattype_layers='2',
                     layer_mattypes='[0,1]', mattype_layer_depths='[0.5]')
    cfg['mat'].update(num_materials='2', bulk_modulus='[32e9,40e9]', shear_modulus='[24e9,8e9]')
    cfg['control']['fixed_dt'] = '2e6'
    cfg['sim'].pop('output_time_interval_in_yr')
    cfg['sim'].update(modelname='core', has_marker_output='true',
                      max_steps='10000', output_step_interval='10000')
    return cfg


def run(exe, case, cfg):
    run_des(exe, case, 'input', cfg, timeout=600, threads=None)
    model = Dynearthsol(str(case/'core'))
    first, last = scan_frames(model.modelname)
    assert model.ndims == 2 and first['steps'] == 0 and last['steps'] == int(cfg['sim']['max_steps'])
    return model, last['walltime']-first['walltime']


def compare(parent, candidate):
    frame = candidate.frames[-1]
    assert scan_frames(parent.modelname)[-1]['time'] == scan_frames(candidate.modelname)[-1]['time']
    cells = parent.read_field(frame, 'connectivity')
    np.testing.assert_array_equal(candidate.read_field(frame, 'connectivity'), cells)
    x = parent.read_field(0, 'coordinate')
    np.testing.assert_array_equal(candidate.read_field(0, 'coordinate'), x)
    volume = simplex_volumes(x, cells)
    elem = candidate.read_field(frame, 'markerset.elem').astype(int)
    mat = candidate.read_field(frame, 'markerset.mattype')
    count = np.bincount(elem, minlength=len(cells))
    second = np.bincount(elem, weights=mat, minlength=len(cells))
    mixed = (second > 0) & (second < count)
    assert mixed.any() and np.all(count > 0)
    old, new = (model.read_field(frame, 'stress') for model in (parent, candidate))
    assert np.isfinite(old).all() and np.isfinite(new).all()

    def rms(stress, weights):
        # In-plane Frobenius norm, counting the two symmetric shear entries.
        return float(np.sqrt(np.average(stress**2 @ [1, 1, 2], weights=weights)))

    change = rms(new-old, volume)
    return dict(elements=len(cells), mixed=int(mixed.sum()), stress_change_rms_Pa=change,
                mixed_stress_change_rms_Pa=rms(new-old, volume*mixed),
                relative_stress_change=change/rms(old, volume))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('parent', type=Path)
    parser.add_argument('candidate', type=Path)
    parser.add_argument('output', type=Path)
    args = parser.parse_args()
    args.output.mkdir(parents=True)
    cfg = configuration()
    old, t0 = run(args.parent, args.output/'parent', cfg)
    new, t1 = run(args.candidate, args.output/'candidate', cfg)
    result = compare(old, new)
    result.update(parent_seconds=t0, candidate_seconds=t1,
                  parent_sha256=digest(args.parent), candidate_sha256=digest(args.candidate))
    write_json(args.output/'summary.json', result)
    print(result)


if __name__ == '__main__':
    main()
