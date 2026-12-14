#!/usr/bin/env python3
"""Check the "darcy flux" output (sim.derived_fields = darcy-flux).

A hydraulic run without the entry writes no flux. With it, the flux of both frames (0 and 1)
must equal q = -(k*kr/mu_f)*(grad p + rho_f*g*e_z) at the frame's P1 pressure gradient. kr is
computed here from the frame's nodal pressure (Gardner, kr = exp(alpha*min(p, 0)), averaged
over the element's nodes), not read from the frame. A pressure linear in x between two
prescribed faces (ic.pore_pressure_option = 1) gives the constant permeability (frame 0 also
against the closed form), a suction case with kr < 1, and a permeability_factor_tensor with an
x-z coupling. The root array holds one column per dimension; ParaView's array in CellData has
three, the third 0 in 2D.

usage: check_darcy_flux.py <dynearthsol2d or dynearthsol3d>
"""

import copy
from pathlib import Path
import sys
import tempfile

import h5py
import numpy as np

ROOT = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(ROOT))

from des_case import read_config, run_model

K0, MU, RHO_F, G, PHI = 1.03e-12, 1.002e-3, 1000., 10., .3
P0, P1, LENGTH = 2e4, 0., 1.
ALPHA = 5e-5  # 1/Pa, Gardner alpha of the suction case
# [xx, yy, zz, xy, xz, yz], positive definite; 2D keeps the x-z plane.
TENSOR = '[2, 1, 0.5, 0, 0.3, 0]'


def shape(mat, ndims):
    """The permeability tensor's dimensionless shape in model coordinates."""
    if 'permeability_factor_tensor' not in mat:
        return np.eye(ndims)
    xx, yy, zz, xy, xz, yz = (float(c) for c in mat['permeability_factor_tensor'][1:-1].split(','))
    full = np.array([[xx, xy, xz], [xy, yy, yz], [xz, yz, zz]])
    return full[np.ix_([0, 2], [0, 2])] if ndims == 2 else full


def check_frame(model, frame, mat):
    """Compare the frame's flux with the law at the frame's own fields; return the flux."""
    ndims = model.ndims
    x = model.read_field(frame, 'coordinate')[:, :ndims]
    conn = model.read_field(frame, 'connectivity')
    p = model.read_field(frame, 'pore pressure')
    q = model.read_field(frame, 'darcy flux')
    assert q.shape == (len(conn), ndims), q.shape
    with h5py.File(model.get_fn(frame), 'r') as f:
        shown = f['VTKHDF/grid/CellData/darcy flux'][()]
    assert shown.shape == (len(conn), 3) and np.array_equal(shown[:, :ndims], q) \
        and not shown[:, ndims:].any(), shown.shape
    # The P1 gradient: edge vectors from the element's first node times grad p = pressure differences.
    edges = x[conn[:, 1:]] - x[conn[:, :1]]
    grad = np.linalg.solve(edges, (p[conn[:, 1:]] - p[conn[:, :1]])[..., None])[..., 0]
    grad[:, ndims - 1] += RHO_F*G
    mobility = np.full(len(conn), K0/MU)
    if 'pore_saturation_option' in mat:
        mobility = mobility*np.exp(ALPHA*np.minimum(p, 0))[conn].mean(axis=1)
    expected = -mobility[:, None]*grad @ shape(mat, ndims).T
    # Round-off of the two P1 gradients (DES and numpy) of the same nodal pressure.
    np.testing.assert_allclose(q, expected, rtol=0, atol=1e-12*max(np.abs(expected).max(), K0/MU*RHO_F*G))
    return q


def case_config(cfg, mat, left, right):
    cfg = copy.deepcopy(cfg)
    cfg['mat'].update(mat)
    cfg['bc'].update(hbc_x0='2', hbc_x1='2', hbc_val_x0=str(left), hbc_val_x1=str(right))
    return cfg


def main():
    exe = Path(sys.argv[1]).resolve()
    cfg = read_config(ROOT / 'tests/functional/pt_hydrostatic_equilibrium.cfg')
    cfg['mesh']['xlength'] = str(LENGTH)
    cfg['sim'].update(max_steps='1', output_step_interval='1', has_derived_fields='yes',
                      derived_fields='[darcy-flux]')
    cfg['control'].update(has_PT='false', gravity=str(G), fixed_dt='.01')
    cfg['ic'].update(pore_pressure_option='1', weakzone_option='0', has_body_force_adjustment='false',
                     porosity_by_mattype=f'[{PHI}]')
    cfg['mat'].update(hydraulic_perm=f'[{K0}]', fluid_visc=f'[{MU}]', fluid_rho0=f'[{RHO_F}]')
    suction = {'pore_saturation_option': '[3]', 'pore_saturation_alpha': f'[{ALPHA}]'}
    cases = (('constant', {}, P0, P1), ('suction', suction, -2e4, -6e4),
             ('anisotropic', {'permeability_factor_tensor': TENSOR}, P0, P1))
    with tempfile.TemporaryDirectory(prefix='des-darcy-flux-') as tmp:
        tmp = Path(tmp)
        plain = case_config(cfg, {}, P0, P1)
        plain['sim']['derived_fields'] = '[heat-flux]'
        run_model(exe, tmp, plain, 'plain', timeout=20)
        with h5py.File(tmp/f'plain.save.{0:06d}.vtkhdf', 'r') as frame:
            assert 'heat flux' in frame and 'darcy flux' not in frame, sorted(frame)
        print('PASS: without the derived-field entry a frame holds no darcy flux')
        for name, mat, left, right in cases:
            model = run_model(exe, tmp, case_config(cfg, mat, left, right), name, timeout=20)
            q = check_frame(model, 0, mat)
            check_frame(model, 1, mat)
            if name == 'constant':
                closed_form = np.zeros(model.ndims)
                closed_form[0], closed_form[model.ndims - 1] = K0/MU*(P0 - P1)/LENGTH, -K0/MU*RHO_F*G
                np.testing.assert_allclose(q, np.broadcast_to(closed_form, q.shape), rtol=0, atol=1e-12*K0/MU*P0)
            if name == 'suction':
                kr = np.exp(ALPHA*np.minimum(model.read_field(0, 'pore pressure'), 0))
                assert kr.max() < 1 and np.ptp(kr) > 0, (kr.min(), kr.max())
            print(f'PASS: {model.ndims}D {name}: |q| max {np.abs(q).max():.6e} m/s')


if __name__ == '__main__':
    main()
