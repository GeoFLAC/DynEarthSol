#!/usr/bin/env python3
"""Pore saturation laws in their saturated range reproduce saturated flow bit for bit.

Each case runs twice with one executable: with saturation laws whose
saturation threshold no node crosses, and without the saturation keys, which
is saturated flow and also an input for builds without partial saturation.
Every saved physical field that both runs write must be identical. The
unsaturated run also writes pore saturation, effective pore saturation and relative
permeability, which must be 1, and bulk density.

  two-laws      PT column of check_bishop_column.py: van Genuchten below
                Gardner, with the water table falling from 15 to 11 m above
                the base of the 10 m column.
  brooks-corey  The same column with Brooks-Corey and the water table falling
                from 9.5 to 9.2 m, so the top stays under less suction than
                the law's air-entry pressure.
  explicit      The two-law column with explicit mechanics.
  remesh        tests/functional/pt_remesh_restart.cfg with van Genuchten and
                the water table above the top, remeshed every step.

    check_saturated_limit.py EXECUTABLE OUTPUT [--ndims 2]
"""
import argparse
import copy
from pathlib import Path
import sys

import numpy as np

ROOT = Path(__file__).resolve().parents[3]
sys.path[:0] = [str(ROOT), str(ROOT/'benchmarks'/'poromechanics'), str(ROOT/'tests'/'functional')]
from Dynearthsol import YEAR2SEC
from des_test_utils import checkpoint_array, fields, physical_differences, record_name
from unsaturated_reference import SaturationLaw

import check_bishop_column as column
from des_case import read_config, pore_saturation_options, run_des, write_json

UNSATURATED_FIELDS = ('pore saturation', 'effective pore saturation', 'relative permeability', 'bulk density')


def tables(cfg, high, low):
    """Water table at high m above the column base, lowered to low by the base pressure."""
    cfg['ic']['hydrostatic_head'] = repr(high - column.H)
    cfg['bc'].update(hbc_val_z0=repr(column.GAMMA*high), hbc_period_z0_ratio=f'[1, 1, {low/high!r}]')


def cases(ndims):
    two_laws = column.config(ndims, 0.5, 'layered', 40)
    tables(two_laws, 15.0, 11.0)
    brooks_corey = column.config(ndims, 0.5, 'brooks_corey', 40)
    tables(brooks_corey, 9.5, 9.2)
    explicit = copy.deepcopy(two_laws)
    explicit['control'].update(has_PT='false', inertial_scaling='1e5', fixed_dt='0',
                               use_global_velocity_scaling='false', characteristic_speed='1e-5',
                               dt_fraction='0.5')
    explicit['sim'].update(max_steps='3000', output_step_interval='1000', output_time_interval_in_yr='1e9')
    # The base pressure drops over the first second.
    explicit['bc'].update(num_hbc_period_z0='2', hbc_period_z0_time_in_yr=f'[0, {1/YEAR2SEC!r}]',
                          hbc_period_z0_ratio=f'[1, {11/15!r}]')
    remesh = read_config(ROOT/'tests/functional/pt_remesh_restart.cfg')
    remesh['sim']['max_steps'] = '6'
    remesh['control']['PT_absolute_tolerance'] = '1e-8'
    remesh['ic']['hydrostatic_head'] = '0.5'
    remesh['mat'].update(pore_saturation_options(SaturationLaw('van_genuchten', 2e-4, 1.6, 0.1)))
    return {'two-laws': two_laws, 'brooks-corey': brooks_corey, 'explicit': explicit, 'remesh': remesh}


def saturated(cfg):
    cfg = copy.deepcopy(cfg)
    for key in pore_saturation_options(SaturationLaw('gardner', 1.0)):
        del cfg['mat'][key]
    return cfg


def compare(folder, name):
    """Compare every saved frame of the two runs; return the number of compared payloads."""
    wet, dry = folder/'unsaturated', folder/'saturated'
    frames = sorted(p.name for p in wet.glob(f'{name}.save.*.vtkhdf'))
    assert frames and frames == sorted(p.name for p in dry.glob(f'{name}.save.*.vtkhdf')), folder
    payloads = 0
    for frame in frames:
        stem = frame[:-len('.vtkhdf')]
        a, b = fields(wet/stem), fields(dry/stem)
        only = {record_name(k) for k in a.keys() - b.keys()}
        assert only == set(UNSATURATED_FIELDS), (frame, sorted(only))
        assert b.keys() <= a.keys(), (frame, sorted(b.keys() - a.keys()))
        different = physical_differences({k: a[k] for k in b}, b)
        assert not different, (frame, different)
        payloads += len(b)
        for field in UNSATURATED_FIELDS[:3]:
            np.testing.assert_array_equal(checkpoint_array(wet/stem, field), 1.0, err_msg=f'{frame} {field}')
    return payloads, len(frames)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('executable', type=Path)
    p.add_argument('output', type=Path)
    p.add_argument('--ndims', type=int, choices=(2, 3), default=2)
    a = p.parse_args()
    exe, out = a.executable.resolve(), a.output.resolve()
    out.mkdir(parents=True, exist_ok=False)
    summary = {}
    for case, cfg in cases(a.ndims).items():
        name = cfg['sim']['modelname']
        for label, run in (('unsaturated', cfg), ('saturated', saturated(cfg))):
            run_des(exe, out/case/label, name, run, timeout=1800)
        if case == 'remesh':
            assert 'Remeshing finished.' in (out/case/'unsaturated'/f'{name}.log').read_text(), case
        payloads, frames = compare(out/case, name)
        summary[case] = dict(frames=frames, payloads=payloads)
        print(case, summary[case], flush=True)
    write_json(out/'summary.json', summary)
    print('PASS: partial saturation in its saturated range matches saturated flow bit for bit')


if __name__ == '__main__':
    main()
