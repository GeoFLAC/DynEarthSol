#!/usr/bin/env python3
"""Check where a frame stores its arrays.
Usage: frame_layout.py EXECUTABLE CONFIG OUTPUT_DIRECTORY

1. An array goes into PointData or CellData by what it is, not by its length. A 2 km x 1 km
   box at 0.5 km resolution has as many nodes as elements (8); at 1 km every node is on the
   boundary, so the boundary segments are as many as the nodes (6); at 0.4 km neither holds
   (17 nodes, 19 elements, 13 segments). Frame 0 of each must hold the same names in
   PointData and in CellData.
Each box also needs its restart state in the /Checkpoint group, outside VTKHDF, where ParaView
does not list it: none of its names is in PointData, CellData or the grid block, and each has
its root name.
The output directory keeps the configs, logs and frames.
"""
import argparse
from pathlib import Path
import sys

import h5py

from des_test_utils import read_config, run_des

# mesh.resolution: nnode == nelem, nnode == nseg, and neither
BOXES = {'tie': '0.5e3', 'boundary': '1e3', 'apart': '0.4e3'}


def run_box(executable, source, output, name, resolution, timeout):
    """Frame 0 of a box: its sizes and the names in its groups."""
    cfg = read_config(source)
    cfg['sim'].update(modelname=name, max_steps='0')
    cfg['mesh'].update(meshing_option='1', xlength='2e3', zlength='1e3', resolution=resolution)
    run_des(executable, output, name, cfg, timeout)
    with h5py.File(output / (name + '.save.000000.vtkhdf'), 'r') as f:
        sizes = int(f['nnode'][0]), int(f['nelem'][0]), int(f['nseg'][0])
        groups = {g: set(f['VTKHDF/grid/' + g]) for g in ('PointData', 'CellData')}
        checkpoint = set(f['Checkpoint'])
        shown = groups['PointData'] | groups['CellData'] | set(f['VTKHDF/grid'])
        if not checkpoint or checkpoint & shown or any(n not in f for n in checkpoint):
            sys.exit(f'FAIL {name}: /Checkpoint holds {sorted(checkpoint)}; in VTKHDF too: '
                     f'{sorted(checkpoint & shown)}; without a root name: '
                     f'{sorted(n for n in checkpoint if n not in f)}')
    return sizes, groups


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('executable', type=Path)
    parser.add_argument('config', type=Path)
    parser.add_argument('output', type=Path)
    parser.add_argument('--timeout', type=float, default=300)
    args = parser.parse_args()
    executable, config, output = args.executable.resolve(), args.config.resolve(), args.output.resolve()
    output.mkdir(parents=True, exist_ok=False)

    # 1. The groups of boxes whose array lengths coincide
    frames = {name: run_box(executable, config, output, name, resolution, args.timeout)
              for name, resolution in BOXES.items()}
    sizes = {name: s for name, (s, _) in frames.items()}
    (tn, te, _), (bn, _, bs), (an, ae, as_) = sizes['tie'], sizes['boundary'], sizes['apart']
    if tn != te or bn != bs or an in (ae, as_):
        sys.exit(f'FAIL: the boxes have {sizes} nodes/elements/segments; the test needs '
                 'nnode == nelem, nnode == nseg and a mesh with neither')
    apart = frames['apart'][1]
    for name, tie in ('nnode == nelem', frames['tie'][1]), ('nnode == nseg', frames['boundary'][1]):
        for group in ('PointData', 'CellData'):
            if tie[group] != apart[group]:
                sys.exit(f'FAIL: {group} differs where {name}: only there '
                         f'{sorted(tie[group] - apart[group])}, missing {sorted(apart[group] - tie[group])}')
    print(f'PASS: {len(apart["PointData"])} nodal and {len(apart["CellData"])} element arrays are '
          'in the groups of a mesh with neither; '
          'the restart state is in /Checkpoint only, with its root names')


if __name__ == '__main__':
    main()
