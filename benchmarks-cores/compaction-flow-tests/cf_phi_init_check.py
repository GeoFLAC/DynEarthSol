#!/usr/bin/env python
"""Initial melt refinement A/B check (T0; mesh.mmg_remesh_phi_trigger, doc/dev/compaction-flow-mesh-refinement.md).

test-cf-phi-init-on-tiny.cfg starts on the mesh refined to the melt at t = 0 (remeshes, then the field ICs
re-run on the new mesh); test-cf-phi-init-off-tiny.cfg is the same run on the unrefined mesh. The refined
start must hold the ICs a fresh start would, which init_fields() guarantees only by returning to the fresh
allocation everything the ICs read before writing or write in part. At frame 0:

    the trigger leg is refined:          more elements than the reference leg;
    temperature is a function of x:      bitwise equal at every node whose coordinates are bitwise equal in
                                         both legs (MMG round-trips even pinned nodes at ~1e-12 m), over a
                                         geotherm spanning > 100 K -- the diffusivity of temperature_option 0
                                         reads element 0's T and phi, so an IC re-run on the remapped fields
                                         shifts it everywhere (7.9 K before the fix);
    no shear stress:                     every off-diagonal stress component exactly 0 in both legs -- the
                                         lithostat writes only the normal ones, and the t = 0 remesh's stress
                                         projection fills all of them (5 kPa before the fix);
    the melt is the IC:                  the melt fraction equals the cfg's Gaussian blob at every centroid to
                                         1e-14 in both legs, so a split element carries the IC evaluated on it,
                                         not its parent's copied value;
    no strain rate:                      exactly 0 in both legs -- with the moving side walls the t = 0
                                         remesh recomputes it for its output (370 nonzero elements before
                                         the fix), and the init viscosity and step 1's shear heating read it.
2-D only (the Gaussian centre below has two components).

Usage (from benchmarks-cores/, any python with h5py + numpy):
    cf_phi_init_check.py <trigger-leg modelname> <reference-leg modelname> <trigger-leg cfg>
"""
import os
import sys

import h5py
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..'))
from Dynearthsol import record_name  # either name of a renamed record (old pins)
import numpy as np


def cfg_value(path, key):
    for line in open(path):
        line = line.split('#')[0]
        if '=' in line and line.split('=')[0].strip() == key:
            return line.split('=')[1].strip()
    sys.exit('%s: no %s' % (path, key))


def load(model):
    with h5py.File(model + '.save.000000.vtkhdf', 'r') as f:
        return {k: f[k][:] for k in ('coordinate', 'connectivity', 'temperature', 'stress', 'strain-rate',
                                     'liquid porosity')}


def gaussian_ic(d, cfg):
    """initial_porosity_blob's Gaussian branch at the centroids (domain box of the frame-0 mesh)."""
    X, c = d['coordinate'], d['connectivity']
    lo, hi = X.min(axis=0), X.max(axis=0)
    cen = lo + np.array([float(cfg_value(cfg, 'porosity_blob_x_center')), float(cfg_value(cfg, 'porosity_blob_z_center'))]) * (hi - lo)
    sig = float(cfg_value(cfg, 'porosity_blob_radius')) * (hi[-1] - lo[-1])
    r2 = ((X[c].mean(axis=1) - cen) ** 2).sum(axis=1)
    return float(cfg_value(cfg, 'porosity_blob_background')) + \
        float(cfg_value(cfg, 'porosity_blob_amplitude')) * np.exp(-r2 / (2.0 * sig * sig))


def main():
    on_model, off_model, cfg = sys.argv[1:4]
    assert cfg_value(cfg, 'porosity_blob_gaussian') == 'yes'
    on, off = load(on_model), load(off_model)
    nd = on['coordinate'].shape[1]
    assert nd == 2, 'cf_phi_init_check.py is 2-D only'
    ok = True

    def check(name, good, detail):
        nonlocal ok
        ok &= bool(good)
        print('  %-28s %s  (%s)' % (name, 'PASS' if good else 'FAIL', detail))

    ne_on, ne_off = len(on['connectivity']), len(off['connectivity'])
    check('trigger leg refined', ne_on > ne_off, '%d vs %d elements' % (ne_on, ne_off))

    key_on = {tuple(x): i for i, x in enumerate(on['coordinate'])}
    pairs = [(key_on[tuple(x)], j) for j, x in enumerate(off['coordinate']) if tuple(x) in key_on]
    i_on, i_off = np.array(pairs).T
    dT = on['temperature'][i_on] - off['temperature'][i_off]
    span = np.ptp(off['temperature'][i_off])
    check('T equal where x is', len(pairs) > 0.5 * len(off['coordinate']) and span > 100.0 and not dT.any(),
          '%d of %d nodes bitwise-coincident, %d differ, max |dT| %.2e K, geotherm span %.0f K'
          % (len(pairs), len(off['coordinate']), np.count_nonzero(dT), np.abs(dT).max(), span))

    for lab, d in (('trigger', on), ('reference', off)):
        shear = np.abs(d['stress'][:, nd:]).max()
        check('no shear stress, ' + lab, shear == 0.0, 'max |off-diagonal| %.3e Pa' % shear)
        err = np.abs(d[record_name(d, 'liquid porosity')] - gaussian_ic(d, cfg)).max()
        check('melt = Gaussian IC, ' + lab, err < 1e-14, 'max |phi - IC| %.2e' % err)
        nsr = np.count_nonzero(d['strain-rate'])
        check('no strain rate, ' + lab, nsr == 0, '%d nonzero components, max %.2e 1/s'
              % (nsr, np.abs(d['strain-rate']).max()))

    print('cf_phi_init_check: %s' % ('PASS' if ok else 'FAIL'))
    sys.exit(0 if ok else 1)


if __name__ == '__main__':
    main()
