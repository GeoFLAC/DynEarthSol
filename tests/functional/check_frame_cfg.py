#!/usr/bin/env python3
"""Check the records of /provenance that each frame stores: cfg, defaults and build.

    check_frame_cfg.py EXE OUT

- cfg is the input file byte for byte, comments included, in every frame; a cfg above the
  compact limit is stored too.
- defaults holds one line per key of `EXE --help`, sorted, each default in a text that reads
  back to the value.
- build is the build.snapshot block embedded in EXE.
- A separate marker file holds none of the records.
- A restart prints a [restart][defaults] line for each default that differs between the frame and
  the executable, and none if the lists are equal, if the frame is of the restart revision before, or if
  utils/convert_checkpoint.py gave it empty records.
"""
import argparse
import math
from pathlib import Path
import re
import shutil
import subprocess
import sys

import h5py
import numpy as np

HERE = Path(__file__).resolve().parent
CONVERTER = HERE.parents[1]/'utils'/'convert_checkpoint.py'
sys.path.insert(0, str(CONVERTER.parent))
from convert_checkpoint import RESTART_REVISION   # the revisions' one place
TAG = '[restart][defaults] '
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


def restart(exe, out, name, source, frame=1):
    """Restart from frame of source, and return the [restart][defaults] lines of its log."""
    cfg = read_config()
    cfg.read_string(cfg_text(name))
    cfg['sim'].update(is_restarting='yes', restarting_from_modelname=str(source),
                      restarting_from_frame=str(frame), max_steps='3')
    log = run_des(exe, out, name, cfg).stdout
    return [line for line in log.splitlines() if line.startswith(TAG)]


def edit_defaults(frame, change):
    """Replace the defaults record of frame by change(dict of key -> text or None)."""
    with h5py.File(frame, 'r+') as f:
        stored = {}
        for line in f['provenance/defaults'][()].decode().splitlines():
            key, eq, value = line.partition(' = ')
            stored[key] = value if eq else None
        change(stored)
        text = ''.join(k + ('' if v is None else ' = ' + v) + '\n' for k, v in sorted(stored.items()))
        del f['provenance/defaults']
        f['provenance'].create_dataset('defaults', data=np.bytes_(text.encode()))


def check_restart_defaults(exe, out):
    lines = restart(exe, out, 'same', 'small')
    assert not lines, lines
    print('restart: equal defaults print nothing')

    cfg = read_config()
    cfg.read_string(cfg_text('x'))
    set_in_cfg = {f'{s}.{k}' for s in cfg.sections() for k in cfg[s]}
    data, _ = record(out/'small.save.000001.vtkhdf', 'defaults')
    numeric = [line.split(' = ') for line in data.decode().splitlines()
               if re.fullmatch(r'\S+ = -?[0-9.]+(e[-+]?[0-9]+)?', line)]
    in_effect = next(k for k, _ in numeric if k not in set_in_cfg)
    set_key = next(k for k, _ in numeric if k in set_in_cfg)
    new_key = next(k for k, _ in numeric if k not in (in_effect, set_key))
    def change(stored):
        stored[in_effect] = '12345'
        stored[set_key] = '12345'
        del stored[new_key]
        stored['sim.retired_key'] = '3'
    shutil.copyfile(out/'small.save.000001.vtkhdf', out/'edited.save.000001.vtkhdf')
    edit_defaults(out/'edited.save.000001.vtkhdf', change)
    lines = restart(exe, out, 'from-edited', 'edited')
    expected = [f'changed, in effect: {in_effect}  12345 -> ', f'changed, set in cfg: {set_key}  12345 -> ',
                'retired: sim.retired_key  (was 3)', f'new: {new_key} = ']
    assert len(lines) == 1 + len(expected), lines
    assert lines[0].startswith(TAG + 'edited:1 is from '), lines[0]
    for want in expected:
        assert sum((TAG + want) in line for line in lines) == 1, (want, lines)
    assert '(set the key to keep 12345)' in next(l for l in lines if in_effect in l), lines
    print(f'restart: edited defaults print {len(lines) - 1} lines, each kind once')

    old = out/'old.save.000001.vtkhdf'
    shutil.copyfile(out/'small.save.000001.vtkhdf', old)
    with h5py.File(old, 'r+') as f:
        f.attrs['restart_revision'] = np.int32(RESTART_REVISION - 1)
        for name in ('cfg', 'defaults', 'build'):
            del f['provenance/' + name]
    assert not restart(exe, out, 'from-old', 'old')
    converted = out/'converted'
    subprocess.run([sys.executable, str(CONVERTER), str(out/'old'), '1', '-o', str(converted)],
                   check=True, capture_output=True)
    with h5py.File(converted/'old.save.000001.vtkhdf', 'r') as f:
        assert all(f['provenance/' + n][()] in (b'', b'\0') for n in ('cfg', 'defaults', 'build'))
    assert not restart(exe, out, 'from-converted', converted/'old')
    print(f'restart: a frame of restart revision {RESTART_REVISION - 1}, and its conversion with empty records, print nothing')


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
    check_restart_defaults(exe, args.out)


if __name__ == '__main__':
    main()
