#!/usr/bin/env python3
"""Run prescribed-slip cases against Okada's solution.

Each case writes a cfg from okada_base.cfg with its overrides, runs DES in its
own directory and calls compare_okada.py on the result.

    python3 run_okada_benchmark.py --case ss --resolution 2e3 --halfwidth 1.0
    python3 run_okada_benchmark.py --case thrust --resolution 1e3 --threads 16
    python3 run_okada_benchmark.py --ndims 2 --case thrust --resolution 500

Cases (3D patch 20 km x 10 km, 1 m of slip, center 10 km deep; 2D: the 10 km
wide segment, compared with a patch 1000 times longer than wide):
    ss      vertical, north-striking, left-lateral (rake 0); 3D only
    thrust  dipping 45 degrees east, rake 90
"""
import argparse
import os
import re
import subprocess
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
CASES = {
    'ss': {'slip_source.patch_strike': '0', 'slip_source.patch_dip': '90', 'slip_source.patch_rake': '0'},
    'thrust': {'slip_source.patch_strike': '0', 'slip_source.patch_dip': '45', 'slip_source.patch_rake': '90'},
}


def write_cfg(base, out, overrides):
    """Copy base, replacing section.key values and appending the missing ones."""
    lines, section, seen = [], '', set()
    with open(base) as f:
        for line in f:
            m = re.match(r'\s*\[(\w+)\]', line)
            if m:
                section = m.group(1)
            m = re.match(r'\s*(\w+)\s*=', line)
            if m and f'{section}.{m.group(1)}' in overrides:
                key = f'{section}.{m.group(1)}'
                line = f'{m.group(1)} = {overrides[key]}\n'
                seen.add(key)
            lines.append(line)
    missing = [k for k in overrides if k not in seen]
    for k in missing:
        sec, key = k.split('.', 1)
        idx = next(i for i, l in enumerate(lines) if l.strip() == f'[{sec}]')
        lines.insert(idx + 1, f'{key} = {overrides[k]}\n')
    with open(out, 'w') as f:
        f.writelines(lines)


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--ndims', type=int, choices=(2, 3), default=3)
    ap.add_argument('--case', choices=sorted(CASES), default='ss')
    ap.add_argument('--resolution', default=None,
                    help="element size in the refined zone (m) (default: the base cfg's)")
    ap.add_argument('--halfwidth', default='1.0', help='slip_source.band_halfwidth (x resolution)')
    ap.add_argument('--largest-size', default=None,
                    help="mesh.largest_size outside the zone (default: the base cfg's)")
    ap.add_argument('--max-steps', default=None)
    ap.add_argument('--threads', type=int, default=4)
    ap.add_argument('--exe', default=None, help='default: ../../dynearthsol<ndims>d')
    ap.add_argument('--outdir', default='.', help='where the case directories go')
    ap.add_argument('--csv', default='okada_metrics.csv', help='metrics table, in --outdir')
    ap.add_argument('--set', action='append', default=[], metavar='SECTION.KEY=VALUE',
                    help='any other cfg override; repeatable')
    ap.add_argument('--tag', default='', help='suffix of the case name')
    ap.add_argument('--write-only', action='store_true',
                    help='only write the case directory and its cfg (to run elsewhere)')
    ap.add_argument('--compare-only', action='store_true', help='skip the run')
    args = ap.parse_args()

    if args.ndims == 2 and args.case != 'thrust':
        ap.error('2D holds in-plane dip slip only: --case thrust')
    exe = args.exe or os.path.join(HERE, '..', '..', f'dynearthsol{args.ndims}d')
    if args.resolution is None:
        args.resolution = '2e3' if args.ndims == 3 else '500'
    name = f'okada{args.ndims}d-{args.case}-h{float(args.resolution)/1e3:g}km-b{args.halfwidth}' + (f'-{args.tag}' if args.tag else '')
    rundir = os.path.join(args.outdir, name)
    os.makedirs(rundir, exist_ok=True)
    overrides = dict(CASES[args.case])
    overrides.update({'sim.modelname': name,
                      'mesh.resolution': args.resolution,
                      'slip_source.band_halfwidth': args.halfwidth})
    if args.largest_size:
        overrides['mesh.largest_size'] = args.largest_size
    if args.max_steps:
        overrides['sim.max_steps'] = args.max_steps
    for item in args.set:
        key, value = item.split('=', 1)
        key = key.strip()
        if key.startswith('source.'):
            key = 'slip_source.' + key[len('source.'):]
        overrides[key] = value.strip()
    cfg = os.path.join(rundir, name + '.cfg')
    base = 'okada_base.cfg' if args.ndims == 3 else 'okada_base_2d.cfg'
    write_cfg(os.path.join(HERE, base), cfg, overrides)
    if args.write_only:
        print(cfg)
        return 0

    if not args.compare_only:
        env = dict(os.environ, OMP_NUM_THREADS=str(args.threads))
        with open(os.path.join(rundir, 'run.log'), 'w') as log:
            rc = subprocess.call([os.path.abspath(exe), name + '.cfg'],
                                 cwd=rundir, stdout=log, stderr=subprocess.STDOUT, env=env)
        if rc != 0:
            print(f'{name}: DES exited with {rc}; see {rundir}/run.log')
            return rc

    return subprocess.call([sys.executable, os.path.join(HERE, 'compare_okada.py'), name,
                            '--csv', os.path.abspath(os.path.join(args.outdir, args.csv))],
                           cwd=rundir)


if __name__ == '__main__':
    sys.exit(main())
