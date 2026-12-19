#!/usr/bin/env python
"""Compare two DynEarthSol output snapshots field-by-field.

Usage
-----
::

    python compare.py <path/to/old-modelname> <path/to/new-modelname> <frame>

    <path/to/old-modelname>  path including the model name prefix for the reference run
                             (e.g. orig-test-3d-equ-tiny.cfg/result)
    <path/to/new-modelname>  path including the model name prefix for the new run
                             (e.g. result  or  ~/data/jobs/test/result)
    <frame>                  output frame index to compare (integer, e.g. 4)

Exit codes
----------
0  no serious differences (bit-exact or round-off only)
1  at least one field has relative difference >= 1e-8, or a NaN/Inf was found

Restart troubleshooting
-----------------------
If a restarted run produces unexpected results, use compare.py to isolate
which field first diverges from the original run.  A restart whose
``restarting_from_modelname`` resolves to the model itself backs up the
restart frame's save file as ``<file>.old`` (``.old2``, ... on later
restarts) before overwriting it.
To compare that backed-up frame against the restarted output, rename or
copy the ``.old`` file to the expected name in a separate directory, then::

    python compare.py <dir-with-original>/result result <restart-frame>

A ``Status: BIT-EXACT`` result rules out restart divergence as the cause;
the first field with a large relative difference is the starting point for
debugging.
"""

from __future__ import print_function
import sys, os
import numpy as np
sys.path.append('../')
from Dynearthsol import Dynearthsol

def first_invariant(t):
    nstr = t.shape[1]
    ndims = 2 if (nstr == 3) else 3
    return np.sum(t[:,:ndims], axis=1) / ndims


def second_invariant(t):
    '''The second invariant of the deviatoric part of a symmetric tensor t,
    where t[:,0:ndims] are the diagonal components;
      and t[:,ndims:] are the off-diagonal components.'''
    nstr = t.shape[1]

    # second invariant: sqrt(0.5 * t_ij**2)
    if nstr == 3:  # 2D
        return np.sqrt(0.25 * (t[:,0] - t[:,1])**2 + t[:,2]**2)
    else:  # 3D
        a = (t[:,0] + t[:,1] + t[:,2]) / 3
        return np.sqrt( 0.5 * ((t[:,0] - a)**2 + (t[:,1] - a)**2 + (t[:,2] - a)**2) +
                        t[:,3]**2 + t[:,4]**2 + t[:,5]**2)


class Stuff():
    pass


def read_data(des, frame):
    stuff = Stuff()

    stuff.T = des.read_field(frame,'temperature')
    coordinate = des.read_field(frame, 'coordinate')
    stuff.x = np.array(coordinate[:,0])
    stuff.z = np.array(coordinate[:,-1])
    coord0 = des.read_field(frame, 'coord0')
    stuff.c0x = np.array(coord0[:,0])
    stuff.c0z = np.array(coord0[:,-1])
    velocity = des.read_field(frame, 'velocity')
    stuff.vx = np.array(velocity[:,0])
    stuff.vz = np.array(velocity[:,-1])
    stuff.pls = des.read_field(frame,'plastic strain')

    try:
        vel_d = des.read_field(frame, 'velocity segregation')
        stuff.vd_x = np.array(vel_d[:,0])
        stuff.vd_z = np.array(vel_d[:,-1])
        vel_s = des.read_field(frame, 'velocity solid')
        stuff.vs_x = np.array(vel_s[:,0])
        stuff.vs_z = np.array(vel_s[:,-1])
        stuff.pf = des.read_field(frame, 'fluid pressure')
        # The transported porosity itself. Without it a change confined to melt
        # transport -- moving phi only where k = 0, hence leaving q, v_d and pf
        # untouched -- compares BIT-EXACT on every other field.
        stuff.phi = des.read_field(frame, 'liquid porosity')
        # Cavitation void porosity (mat.cavitation): flag-gated field, zero when absent so
        # the restart/pin comparison of a cavitating case checks the void state too.
        try:
            stuff.vap = des.read_field(frame, 'vapour porosity')
        except KeyError:
            stuff.vap = np.zeros_like(stuff.phi)
        # Plastic damage (mat.damage_strain_scale): flag-gated persistent state, zero when absent.
        try:
            stuff.dmg = des.read_field(frame, 'damage')
        except KeyError:
            stuff.dmg = np.zeros_like(stuff.phi)
        # Rock melting (fluid_source.melting_law + mattype_solidified_melt): the solidified volume
        # not yet turned into a marker -- persistent restart state, zero when absent.
        try:
            stuff.acc = des.read_field(frame, 'rock solid acc')
        except KeyError:
            stuff.acc = np.zeros_like(stuff.phi)
    except KeyError:
        # No compaction flow fields; fill with zeros for comparison
        stuff.vd_x = np.zeros_like(stuff.vx)
        stuff.vd_z = np.zeros_like(stuff.vz)
        stuff.vs_x = np.zeros_like(stuff.vx)
        stuff.vs_z = np.zeros_like(stuff.vz)
        stuff.pf = np.zeros_like(stuff.pls)
        stuff.phi = np.zeros_like(stuff.pls)
        stuff.vap = np.zeros_like(stuff.pls)
        stuff.dmg = np.zeros_like(stuff.pls)
        stuff.acc = np.zeros_like(stuff.pls)

    # NMD sub-patch drift (control.nmd_stab_modulus): flag-gated, and INDEPENDENT of
    # compaction flow, so it is read outside the block above. It is now carried across a
    # remesh, i.e. cross-remesh/cross-restart state -- without it a change confined to the
    # drift transfer compares BIT-EXACT on every other field wherever the penalty is inert
    # (|drift| under the dead band), which is most of the suite.
    try:
        stuff.vdrift = des.read_field(frame, 'vol drift')
    except KeyError:
        stuff.vdrift = np.zeros_like(stuff.pls)

    # The melt-change remesh trigger baseline: checkpoint state that no kernel reads while the trigger is
    # off, so only this row sees a restart that resets it. Zero on a frame without a checkpoint.
    try:
        stuff.phi_base = des.read_field(frame, 'phi_excess_remesh')
    except KeyError:
        stuff.phi_base = np.zeros_like(stuff.pls)

    stress = des.read_field(frame, 'stress')
    stuff.tI = first_invariant(stress)
    stuff.tII = second_invariant(stress)
    strain = des.read_field(frame, 'strain')
    stuff.sI = first_invariant(strain)
    stuff.sII = second_invariant(strain)
    strain_rate = des.read_field(frame, 'strain-rate')
    stuff.srI = first_invariant(strain_rate)
    stuff.srII = second_invariant(strain_rate)

    stuff.visc = des.read_field(frame, 'viscosity')

    marker_data = des.read_markers(frame, markersetname)
    field = marker_data[markersetname + '.coord']
    stuff.m_x = field[:,0]
    stuff.m_z = field[:,-1]
    stuff.m_id = marker_data[markersetname + '.id']
    stuff.m_mat = marker_data[markersetname + '.mattype']
    stuff.m_time = marker_data[markersetname + '.time']
    # marker depletion D (rock melting); zero when the frame predates the field
    stuff.m_fmelt = marker_data.get(markersetname + '.fmelt', np.zeros_like(stuff.m_time))
    return stuff


def reldiff(oldf, newf):
    m = np.abs(oldf).max()
    diff = np.abs(newf - oldf)
    if m == 0.:
        return diff.max(), diff.std()
    else:
        return diff.max()/m, diff.std()/m


def show_msg(kind, max, sigma):
    """Print one field comparison line; return (fail, nonzero).

    fail=1  if max+sigma > 1e-8  (serious divergence)
    nonzero=1 if max+sigma > 0   (any difference, even round-off)
    Both zero means the field is bit-identical.
    """
    if not np.isfinite(max) or not np.isfinite(sigma):
        print('  %s:\t\t%s %s (NaN/Inf — field corrupt)' % (kind, max, sigma))
        return 1, 1
    if max + sigma > 1.e-8:
        print('  %s:\t\t%.3e %.3e (> 1.e-8)' % (kind, max, sigma))
        return 1, 1
    elif max + sigma > 0.:
        print('  %s:\t\t%.3e %.3e' % (kind, max, sigma))
        return 0, 1
    else:
        print('  %s:\t\t%.3e %.3e' % (kind, max, sigma))
        return 0, 0


def reldiff_and_show_msg(oldf, newf, kind, size_width):
    if oldf.size != newf.size:
        print('  %s:\t\t%*d -> %*d (size mismatch)'%(kind, size_width, oldf.size, size_width, newf.size))
        return 1, 1
    else:
        max, sigma = reldiff(oldf, newf)
        return show_msg(kind, max, sigma)


def compare(old, new):
    """Compare all fields; return (n_fail, n_nonzero).

    n_fail    — fields with relative diff >= 1e-8 (serious)
    n_nonzero — fields with any nonzero diff (round-off or worse)
    Caller uses these to distinguish: bit-exact / round-off / seriously wrong.
    """
    n_fail = n_nonzero = 0
    # marker counts are always >= node/element counts, so size their width first
    size_width = max(len(str(old.m_x.size)), len(str(new.m_x.size)))
    print('  %-12s\t\t %s  %s' % ('Field', 'max diff', 'stddev'))
    for a, b, kind in [
            (old.T,      new.T,      'Temperature'),
            (old.x,      new.x,      'X coordinate'),
            (old.z,      new.z,      'Z coordinate'),
            (old.c0x,    new.c0x,    'X coord0'),
            (old.c0z,    new.c0z,    'Z coord0'),
            (old.vx,     new.vx,     'X velocity'),
            (old.vz,     new.vz,     'Z velocity'),
            (old.vd_x,   new.vd_x,   'X Darcy vel'),
            (old.vd_z,   new.vd_z,   'Z Darcy vel'),
            (old.vs_x,   new.vs_x,   'X solid vel'),
            (old.vs_z,   new.vs_z,   'Z solid vel'),
            (old.pls,    new.pls,    'Pl. strain'),
            (old.tI,     new.tI,     'Stress I'),
            (old.tII,    new.tII,    'Stress II'),
            (old.sI,     new.sI,     'Strain I'),
            (old.sII,    new.sII,    'Strain II'),
            (old.srI,    new.srI,    'S. rate I'),
            (old.srII,   new.srII,   'S. rate II'),
            (old.pf,     new.pf,     'P.Fluid elem'),
            (old.phi,    new.phi,    'Porosity'),
            (old.vap,    new.vap,    'Vapour phi'),
            (old.dmg,    new.dmg,    'cf damage'),
            (old.acc,    new.acc,    'R.solid acc'),
            (old.vdrift, new.vdrift, 'NMDvol drift'),
            (old.phi_base, new.phi_base, 'phi baseline'),
            (old.visc,   new.visc,   'Viscosity'),
            (old.m_x,    new.m_x,    'Marker X'),
            (old.m_z,    new.m_z,    'Marker Z'),
            (old.m_mat,  new.m_mat,  'Marker Mat'),
            (old.m_time, new.m_time, 'Marker Time'),
            (old.m_fmelt, new.m_fmelt, 'Marker D')]:
        f, nz = reldiff_and_show_msg(a, b, kind, size_width)
        n_fail += f; n_nonzero += nz
    return n_fail, n_nonzero


if len(sys.argv) == 4:
    oldmodelname = sys.argv[1]
    modelname = sys.argv[2]
    frame = int(sys.argv[3])
else:
    print("Usage:")
    print("  python compare.py <path/to/old-modelname> <path/to/new-modelname> <frame>")
    sys.exit(1)

markersetname = 'markerset'

# read old and new results

try:
    des_old = Dynearthsol(oldmodelname)
except OSError:
    print("Error: Directory of old results doesn't exist:", oldmodelname)
    sys.exit(1)
old = read_data(des_old, frame)

try:
    des_new = Dynearthsol(modelname)
except OSError:
    print("Error: Directory of new results doesn't exist:", modelname)
    sys.exit(1)
new = read_data(des_new, frame)

# compare results
print()
print('Relative difference (max, stddev) of frame = %d  step = %d' \
            % (frame, int(des_old.steps[des_old.frames.index(frame)])))
print('  ---')
n_fail, n_nonzero = compare(old, new)
print('')
if n_fail > 0:
    print('  Status: !!!!!!!!!! SOMETHING WRONG !!!!!!!!!!')
elif n_nonzero > 0:
    print('  Status: Normal round-off error~')
else:
    print('  Status: BIT-EXACT (all fields identical)')
print('  ---')

sys.exit(0 if n_fail == 0 else 1)
