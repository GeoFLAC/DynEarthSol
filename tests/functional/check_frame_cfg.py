#!/usr/bin/env python3
"""Check the records of /provenance that each frame stores: cfg, defaults and build.

    check_frame_cfg.py EXE OUT

- cfg is the input file byte for byte, comments included, in every frame; a cfg above the
  compact limit is stored too.
- defaults holds one line per key of `EXE --help`, sorted, each default in a text that reads
  back to the value.
- build is the build.snapshot block embedded in EXE.
- A separate marker file holds none of the records.
"""
import argparse
import math
from pathlib import Path
import re
import subprocess
import sys

import h5py

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from des_test_utils import read_config, run_des

COMPACT, CONTIGUOUS = h5py.h5d.COMPACT, h5py.h5d.CONTIGUOUS


def cfg_text(name, extra_comment=''):
    """The cfg as text, with a top comment block and an inline comment, which must stay."""
    cfg = read_config(HERE/'pt_hydrostatic_equilibrium.cfg')
    cfg['sim'].update(modelname=name, max_steps='2', output_step_interval='1')
    lines = []
    for section in cfg.sections():
        lines.append(f'[{section}]')
        lines += [f'{key} = {value}' for key, value in cfg[section].items()]
        lines.append('')
    text = '\n'.join(lines).replace('max_steps = 2', 'max_steps = 2   # two steps')
    return '# Records of a frame: a check.\n' + extra_comment + '\n' + text


def record(frame, name):
    with h5py.File(frame, 'r') as f:
        d = f['provenance/' + name]
        return d[()], d.id.get_create_plist().get_layout()


def frames(folder, name):
    paths = sorted(folder.glob(name + '.save.*.vtkhdf'))
    assert len(paths) >= 2, (folder, name)
    return paths


def check_cfg(exe, out):
    for name, comment, layout in (('small', '', COMPACT),
                                  ('large', ('#' * 99 + '\n') * 701, CONTIGUOUS)):
        text = cfg_text(name, comment)
        run_des(exe, out, name, text)
        stored = (out/f'{name}.cfg').read_bytes()
        assert stored == text.encode()
        for frame in frames(out, name):
            data, held = record(frame, 'cfg')
            assert data == stored, frame
            assert held == layout, (frame, held, len(stored))
        print(f'cfg: {name} cfg ({len(stored)} bytes) stored byte for byte in every frame')


def help_keys(exe):
    """key -> the default --help prints (6 digits), or None for a key without one."""
    text = subprocess.run([str(exe), '--help'], capture_output=True, text=True, check=True).stdout
    keys = {}
    for m in re.finditer(r'^  --(\S+) \S+(?: \((=.*|required)\))?$', text, re.M):
        value = m.group(2)
        keys[m.group(1)] = value[1:] if value and value.startswith('=') else None
    return keys


def check_defaults(exe, out):
    data, _ = record(frames(out, 'small')[0], 'defaults')
    lines = data.decode().splitlines()
    assert lines == sorted(lines), 'not sorted'
    stored = {}
    for line in lines:
        key, eq, value = line.partition(' = ')
        stored[key] = value if eq else None
    expected = help_keys(exe)
    assert stored.keys() == expected.keys(), sorted(stored.keys() ^ expected.keys())[:5]
    numbers = 0
    for key, shown in expected.items():
        assert (shown is None) == (stored[key] is None), key
        try:
            value, short = float(stored[key]), float(shown)
        except (TypeError, ValueError):
            continue
        # --help rounds to 6 digits; the record must carry at least those.
        assert abs(value - short) <= 5e-6 * abs(value) or (math.isnan(value) and math.isnan(short)), \
            (key, stored[key], shown)
        numbers += 1
    # A default that 6 digits cannot give: the largest double.
    assert float(stored['bc.vbc_val_z1_loading_period']) == sys.float_info.max, \
        stored['bc.vbc_val_z1_loading_period']
    print(f'defaults: {len(lines)} keys as --help lists them, {numbers} numbers at full precision')


def check_build(exe, out):
    binary = Path(exe).read_bytes()
    start = binary.index(b'build.snapshot.code ')
    block = binary[start:binary.index(b'\0', start)]
    data, _ = record(frames(out, 'small')[0], 'build')
    assert data == block, (data[:80], block[:80])
    print(f'build: the {len(block.splitlines())}-line build.snapshot block of the executable')


def check_marker_file(exe, out):
    cfg = read_config()
    cfg.read_string(cfg_text('markers'))
    cfg['sim']['has_separate_marker_file'] = 'yes'
    run_des(exe, out, 'markers', cfg)
    paths = sorted(out.glob('markers.marker.*.vtkhdf'))
    assert paths, 'no marker file'
    for path in paths:
        with h5py.File(path, 'r') as f:
            held = [n for n in ('cfg', 'defaults', 'build') if 'provenance/' + n in f]
        assert not held, (path, held)
    print(f'marker files: {len(paths)}, none holds a record')


def main():
    p = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    p.add_argument('exe', type=Path)
    p.add_argument('out', type=Path)
    args = p.parse_args()
    exe = args.exe.resolve()
    check_cfg(exe, args.out)
    check_defaults(exe, args.out)
    check_build(exe, args.out)
    check_marker_file(exe, args.out)


if __name__ == '__main__':
    main()
