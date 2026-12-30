#!/usr/bin/env python3
"""Fit the diffusivity that DES applies to a cosine surface in an elastic box at rest.

usage: check_surface_diffusivity.py path/to/dynearthsol2d (or 3d) OUTDIR
Needs numpy and h5py. Zero gravity and fixed walls: only surface diffusion moves the top.
"""
# Adapted from the cosine decay test in issue #277.
import glob
import os
import subprocess
import sys
import h5py
import numpy as np

exe, out = os.path.abspath(sys.argv[1]), sys.argv[2]
dx = 600. if '3d' in os.path.basename(exe) else 250.
L, W, H = 20e3, 3e3, 3e3     # box (m)
A, KAPPA = 20., 1e-2         # amplitude (m), control.surface_diffusivity (m^2/s)
SIM = """[sim]
modelname = {}
max_steps = {}
output_step_interval = {}
has_output_during_remeshing = no
is_outputting_averaged_fields = no
{}
"""
REST = f"""[mesh]
meshing_option = 1
xlength = {L}
ylength = {W}
zlength = {H}
resolution = {dx}
min_quality = 0.001
quality_check_step_interval = 100000
[control]
surface_process_option = 1
surface_diffusivity = {KAPPA}
gravity = 0
characteristic_speed = 1e-9
[bc]
vbc_val_x0 = 0
vbc_val_x1 = 0
has_winkler_foundation = no
has_water_loading = no
surface_temperature = 273
mantle_temperature = 273
[mat]
rheology_type = elastic
"""

def run(name, steps, every, restart=''):
    with open(f'{out}/{name}.cfg', 'w') as f:
        f.write(SIM.format(name, steps, every, restart) + REST)
    with open(f'{out}/{name}.log', 'w') as log:
        subprocess.run([exe, name + '.cfg'], cwd=out, stdout=log, stderr=log, check=True)

os.makedirs(out, exist_ok=True)
run('flat', 1, 1)
with h5py.File(f'{out}/flat.save.000000.vtkhdf', 'r+') as f:   # give the flat top a cosine shape
    x = f['coordinate'][:]
    x[:, -1] += A*np.cos(2*np.pi*x[:, 0]/L)*(1 + x[:, -1]/H)
    f['coordinate'][...] = x
run('wave', 1200, 300, 'is_restarting = yes\nrestarting_from_modelname = flat\nrestarting_from_frame = 0')

time, amplitude = [], []
for path in sorted(glob.glob(f'{out}/wave.save.*.vtkhdf')):
    with h5py.File(path) as f:
        x = f['coordinate'][:]
        x = x[(f['bcflag'][:].ravel() & 32) > 0]               # top nodes
        wave = np.cos(2*np.pi*x[:, 0]/L)
        amplitude.append(np.linalg.lstsq(np.c_[wave, np.ones(len(x))], x[:, -1], rcond=None)[0][0])
        time.append(f['time_sec'][0])
assert len(time) >= 3 and np.all(np.array(amplitude) > 0)
rate = -np.polyfit(time, np.log(amplitude), 1)[0]              # exact: KAPPA (2 pi/L)^2
print('amplitude (m):', *np.round(amplitude, 2))
print(f'fitted diffusivity / control.surface_diffusivity = {rate/(2*np.pi/L)**2/KAPPA:.3f}')
# Allow spatial discretization error on the unstructured surface.
np.testing.assert_allclose(rate, KAPPA*(2*np.pi/L)**2, rtol=.02, atol=0)
