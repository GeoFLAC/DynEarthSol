#!/usr/bin/env python3
"""Check the "darcy flux" output (sim.derived_fields = darcy-flux).

A hydraulic run without the entry writes no flux. With it, the flux of both frames (0 and 1)
must equal q = -(k*kr/mu_f)*(grad p + rho_f*g*e_z) at the frame's P1 pressure gradient. kr is
computed here from the frame's nodal pressure (Gardner, kr = exp(alpha*min(p, 0)), averaged
over the element's nodes), not read from the frame. A pressure linear in x between two
prescribed faces (ic.pore_pressure_option = 1) gives the constant permeability (frame 0 also
against the closed form), a suction case with kr < 1, and a permeability_factor_tensor with an
x-z coupling. A fourth case adds thermal buoyancy (control.has_darcy_thermal_buoyancy):
rho_f = rho_f0*(1 - alpha_f*(T - T_top)) at the frame's temperature, with a fixed bottom
temperature and a Gaussian anomaly, so that the linear conduction profile and the departure from
it both change the flux. The root array holds one column per dimension; ParaView's array in
CellData has three, the third 0 in 2D.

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
# The buoyant case: fluid expansivity (1/K), top and bottom temperatures (K) of a 1 m column,
# and a Gaussian anomaly (K) at its centre.
ALPHA_F, T_TOP, T_BOTTOM, ANOMALY, DEPTH = 2.07e-4, 273., 773., 200., 1.
# [xx, yy, zz, xy, xz, yz], positive definite; 2D keeps the x-z plane.
TENSOR = '[2, 1, 0.5, 0, 0.3, 0]'


def shape(mat, ndims):
    """The permeability tensor's dimensionless shape in model coordinates."""
    if 'permeability_factor_tensor' not in mat:
        return np.eye(ndims)
    xx, yy, zz, xy, xz, yz = (float(c) for c in mat['permeability_factor_tensor'][1:-1].split(','))
    full = np.array([[xx, xy, xz], [xy, yy, yz], [xz, yz, zz]])
    return full[np.ix_([0, 2], [0, 2])] if ndims == 2 else full


def check_frame(model, frame, mat, buoyant=False):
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
    # The P1 gradient: edge vectors from the element's first node times grad v = differences of v.
    edges = x[conn[:, 1:]] - x[conn[:, :1]]
    p1_grad = lambda v: np.linalg.solve(edges, (v[conn[:, 1:]] - v[conn[:, :1]])[..., None])[..., 0]
    grad = p1_grad(p)
    grad[:, ndims - 1] += RHO_F*G
    if buoyant:
        # rho_f*g = RHO_F*G - buoy*(T - T_TOP), z up from 0 at the top. The linear conduction
        # profile T_TOP - slope*z adds the P1 gradient of the potential buoy*slope*z**2/2; the
        # departure from the profile adds -buoy*(its element mean) to the z component.
        z, temperature = x[:, ndims - 1], model.read_field(frame, 'temperature')
        buoy, slope = ALPHA_F*RHO_F*G, (T_BOTTOM - T_TOP)/DEPTH
        departure = buoy*(temperature - (T_TOP - slope*z))[conn].mean(axis=1)
        plain = grad.copy()
        grad += p1_grad(buoy*slope*z**2/2)
        grad[:, ndims - 1] -= departure
        # Both parts change the flux far above the tolerance below.
        assert np.abs(grad - plain).max() > 1e-2*RHO_F*G and np.abs(departure).max() > 1e-2*RHO_F*G, \
            (np.abs(grad - plain).max(), np.abs(departure).max())
    mobility = np.full(len(conn), K0/MU)
    if 'pore_saturation_option' in mat:
        mobility = mobility*np.exp(ALPHA*np.minimum(p, 0))[conn].mean(axis=1)
    expected = -mobility[:, None]*grad @ shape(mat, ndims).T
    # Round-off of the two P1 gradients (DES and numpy) of the same nodal pressure.
    np.testing.assert_allclose(q, expected, rtol=0, atol=1e-12*max(np.abs(expected).max(), K0/MU*RHO_F*G))
    return q


def case_config(cfg, mat, left, right, sections=None):
    cfg = copy.deepcopy(cfg)
    cfg['mat'].update(mat)
    cfg['bc'].update(hbc_x0='2', hbc_x1='2', hbc_val_x0=str(left), hbc_val_x1=str(right))
    for section, values in (sections or {}).items():
        cfg[section].update(values)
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
    # Fixed top and bottom temperatures make the linear profile; option 5 adds the anomaly. At
    # 0.5 m the 3D mesh has no node between the two fixed faces, so none carries the anomaly.
    buoyancy = {'control': {'has_darcy_thermal_buoyancy': 'yes'},
                'mesh': {'zlength': str(DEPTH), 'resolution': '0.25'},
                'mat': {'fluid_alpha': f'[{ALPHA_F}]'},
                'bc': {'tbc_z0': '1', 'tbc_z1': '1', 'surface_temperature': str(T_TOP),
                       'mantle_temperature': str(T_BOTTOM)},
                'ic': {'temperature_option': '5', 'temperature_anomaly_amplitude': str(ANOMALY),
                       'temperature_anomaly_xcenter': str(LENGTH/2),
                       'temperature_anomaly_ycenter': '0.5',
                       'temperature_anomaly_zcenter': str(-DEPTH/2),
                       'temperature_anomaly_xwidth': '0.3', 'temperature_anomaly_ywidth': '0.3',
                       'temperature_anomaly_zwidth': '0.3'}}
    cases = (('constant', {}, P0, P1, {}), ('suction', suction, -2e4, -6e4, {}),
             ('anisotropic', {'permeability_factor_tensor': TENSOR}, P0, P1, {}),
             ('buoyant', {}, P0, P1, buoyancy))
    with tempfile.TemporaryDirectory(prefix='des-darcy-flux-') as tmp:
        tmp = Path(tmp)
        plain = case_config(cfg, {}, P0, P1)
        plain['sim']['derived_fields'] = '[heat-flux]'
        run_model(exe, tmp, plain, 'plain', timeout=20)
        with h5py.File(tmp/f'plain.save.{0:06d}.vtkhdf', 'r') as frame:
            assert 'heat flux' in frame and 'darcy flux' not in frame, sorted(frame)
        print('PASS: without the derived-field entry a frame holds no darcy flux')
        for name, mat, left, right, sections in cases:
            model = run_model(exe, tmp, case_config(cfg, mat, left, right, sections), name, timeout=20)
            q = check_frame(model, 0, mat, name == 'buoyant')
            check_frame(model, 1, mat, name == 'buoyant')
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
