#!/usr/bin/env python3
"""Write the inputs of the high-pass damping comparison from examples/core-complex.cfg.

Each run is core-complex.cfg at 167 m (resolution 166.667) to 50 kyr, with frames every
1.5 kyr. The mesh quality is checked every 400, 500 or 600 steps (q400, q500, q600), with the
damping off and on; the q500 damped run is repeated at 0.5 and 2 times the default rate.
The damped runs fix T_f = 1e10 s, the default when they were made (10 L / c); the default is
now 10 H / c = 1e9 s for this domain.

    python3 make_inputs.py ../../examples/core-complex.cfg
"""
import re
from pathlib import Path
import sys

ALPHA = 5e-8   # the default 50 c / L of this domain, in 1/s
RUNS = {f'{kind}_q{q}': dict(q=q, on=kind == 'on') for kind in ('off', 'on') for q in (400, 500, 600)}
RUNS['on_q500_a05'] = dict(q=500, on=True, rate=0.5 * ALPHA)
RUNS['on_q500_a2'] = dict(q=500, on=True, rate=2 * ALPHA)


def make(source, name, q, on, rate=None):
    text = Path(source).read_text()
    text = re.sub(r'(?m)^modelname\s*=.*$', f'modelname = {name}', text)
    text = re.sub(r'(?m)^resolution\s*=.*$', 'resolution = 166.667', text)
    text = re.sub(r'(?m)^quality_check_step_interval\s*=.*$', f'quality_check_step_interval = {q}', text)
    if on:
        lines = ['has_highpass_damping = yes', 'highpass_averaging_time = 1e10']
        if rate:
            lines.append(f'highpass_damping_rate = {rate:g}')
        text = text.replace('[control]\n', '[control]\n' + '\n'.join(lines) + '\n', 1)
    Path(f'{name}.cfg').write_text(text)


if __name__ == '__main__':
    for name, run in RUNS.items():
        make(sys.argv[1], name, **run)
        print(f'{name}.cfg')
