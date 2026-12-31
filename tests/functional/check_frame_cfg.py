#!/usr/bin/env python3
"""Check the records of /provenance that each frame stores: cfg, defaults and build.

    check_frame_cfg.py EXE OUT
    check_frame_cfg.py EXE OUT --mpi MPI_EXE --launcher 'mpiexec ...'   (EXE unused)

- cfg is the input file byte for byte, comments included, in every frame; a cfg above the
  compact limit is stored too.
- defaults holds one line per key of `EXE --help`, sorted, each default in a text that reads
  back to the value.
- build is the build.snapshot block embedded in EXE.
- A separate marker file holds none of the records.
- A restart prints one block between the cfg check and the [build] report: a [restart][frame] line,
  the [restart][cfg] lines, then a [restart][defaults] line for each default that differs, a default
  in effect first, as a warning. No defaults line if the lists are equal; no block if the frame is of
  the restart revision before, or if utils/convert_checkpoint.py gave it empty records.
- A restart with sim.is_inheriting_frame_cfg and a four-line cfg, a restart with the full cfg and a
  fresh run write the same fields. The cfg of a restart leg keeps each changed key's old line as a
  note, a dropped key as a note, and a retired key as a note. Each refusal stops the run.
- utils/recreate_cfg.py restores a cfg whose rerun writes the fields of the original frames; a
  second restore gives one header, a restart frame says so, and a frame without a cfg is refused.
- With --mpi, on 2 ranks: a four-line restart and a full-cfg restart write the same fields, and
  each refusal prints its message once, with the serial exit code.
"""
import argparse
import math
import os
from pathlib import Path
import re
import shlex
import shutil
import subprocess
import sys

import h5py
import numpy as np

HERE = Path(__file__).resolve().parent
CONVERTER = HERE.parents[1]/'utils'/'convert_checkpoint.py'
RECREATE = HERE.parents[1]/'utils'/'recreate_cfg.py'
sys.path.insert(0, str(CONVERTER.parent))
from convert_checkpoint import RESTART_REVISION   # the revisions' one place
TAG = '[restart][defaults] '
sys.path.insert(0, str(HERE))
from des_test_utils import read_config, run_des, runtime_key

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


def restart_block(log):
    """The restart lines of a log, checked to be one block between the cfg check and [build]."""
    lines = log.splitlines()
    at = [i for i, line in enumerate(lines) if line.startswith('[restart][')]
    if not at:
        return []
    assert at == list(range(at[0], at[-1] + 1)), 'the restart lines are not one block'
    assert lines[at[0]].startswith('[restart][frame] '), lines[at[0]]
    check = next(i for i, line in enumerate(lines) if line.startswith('Checking consistency'))
    build = next(i for i, line in enumerate(lines) if line.startswith('[build][code]'))
    assert check < at[0] and at[-1] < build, (check, at, build)
    return [lines[i] for i in at]


def restart(exe, out, name, source, frame=1):
    """Restart from frame of source with a full cfg, and return its [restart][defaults] lines,
    the whole block and the log."""
    cfg = read_config()
    cfg.read_string(cfg_text(name))
    cfg['sim'].update(is_restarting='yes', restarting_from_modelname=str(source),
                      restarting_from_frame=str(frame), max_steps='3')
    log = run_des(exe, out, name, cfg).stdout
    block = restart_block(log)
    if block:
        assert block[0].startswith(f'[restart][frame] {source}:{frame}, written by '), block[0]
    return [line for line in block if line.startswith(TAG)], block, log


def in_effect_warnings(log):
    """The warning lines of the changed defaults in effect."""
    return [l for l in log.splitlines() if l.startswith('Warning: ') and " takes this build's default " in l]


def stored_defaults(frame):
    """The defaults record of frame, as a dict of key -> text or None."""
    data, _ = record(frame, 'defaults')
    stored = {}
    for line in data.decode().splitlines():
        key, eq, value = line.partition(' = ')
        stored[key] = value if eq else None
    return stored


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
    lines, block, _ = restart(exe, out, 'same', 'small')
    assert not lines and '[restart][cfg] sim.max_steps = 3  (was 2)' in block, block
    print('restart: equal defaults print no defaults line; the block names the frame and the changed keys')

    cfg = read_config()
    cfg.read_string(cfg_text('x'))
    set_in_cfg = {f'{s}.{k}' for s in cfg.sections() for k in cfg[s]}
    data, _ = record(out/'small.save.000001.vtkhdf', 'defaults')
    numeric = [line.split(' = ') for line in data.decode().splitlines()
               if re.fullmatch(r'\S+ = -?[0-9.]+(e[-+]?[0-9]+)?', line)]
    in_effect = next(k for k, _ in numeric if k not in set_in_cfg)
    set_key = next(k for k, _ in numeric if k in set_in_cfg)
    new_key = next(k for k, _ in numeric if k not in (in_effect, set_key))
    # A list default in another form of the same values prints no line.
    listed = next(k for k, v in sorted(stored_defaults(out/'small.save.000001.vtkhdf').items())
                  if v and re.fullmatch(r'\[[-+0-9.e, ]+\]', v))
    def change(stored):
        stored[in_effect] = '12345'
        stored[set_key] = '12345'
        del stored[new_key]
        stored['sim.retired_key'] = '3'
        stored[listed] = '[' + ', '.join('%.17e' % float(t) for t in stored[listed][1:-1].split(',')) + ']'
    shutil.copyfile(out/'small.save.000001.vtkhdf', out/'edited.save.000001.vtkhdf')
    edit_defaults(out/'edited.save.000001.vtkhdf', change)
    lines, _, log = restart(exe, out, 'from-edited', 'edited')
    # The kinds in their order: the default in effect first; it also gets a warning line.
    expected = [TAG + f'changed, in effect: {in_effect}  12345 -> ',
                TAG + f'changed, set in cfg: {set_key}  12345 -> ', TAG + f'new: {new_key} = ',
                TAG + 'retired: sim.retired_key  (was 3)']
    assert len(lines) == len(expected) and all(l.startswith(w) for l, w in zip(lines, expected)), lines
    assert lines[0] == TAG + f"changed, in effect: {in_effect}  12345 -> {lines[0].split(' -> ')[1]}", lines[0]
    assert ' ' not in lines[0].split(' -> ')[1], 'the block line carries no advice'
    assert in_effect_warnings(log) == [f"Warning: {in_effect} takes this build's default "
                                       f"{lines[0].split(' -> ')[1]}; edited:1 ran with 12345. "
                                       "Set it in the cfg to keep 12345."], in_effect_warnings(log)
    assert log.index(in_effect_warnings(log)[0]) < log.index('[restart][frame] '), 'warning after the block'
    print(f'restart: edited defaults print {len(lines)} lines, each kind once, in their order, '
          'and one warning for the default in effect')

    old = out/'old.save.000001.vtkhdf'
    shutil.copyfile(out/'small.save.000001.vtkhdf', old)
    with h5py.File(old, 'r+') as f:
        f.attrs['restart_revision'] = np.int32(RESTART_REVISION - 1)
        for name in ('cfg', 'defaults', 'build'):
            del f['provenance/' + name]
    assert restart(exe, out, 'from-old', 'old') [:2] == ([], [])
    converted = out/'converted'
    subprocess.run([sys.executable, str(CONVERTER), str(out/'old'), '1', '-o', str(converted)],
                   check=True, capture_output=True)
    with h5py.File(converted/'old.save.000001.vtkhdf', 'r') as f:
        assert all(f['provenance/' + n][()] in (b'', b'\0') for n in ('cfg', 'defaults', 'build'))
    assert restart(exe, out, 'from-converted', converted/'old') [:2] == ([], [])
    print(f'restart: a frame of restart revision {RESTART_REVISION - 1}, and its conversion with empty records, print no block')


def frame_data(path):
    """Every dataset of a frame but the runtime records, as bytes."""
    found = {}
    with h5py.File(path, 'r') as f:
        f.visititems(lambda n, o: found.__setitem__(n, o[()].tobytes())
                     if isinstance(o, h5py.Dataset) and not runtime_key(n) else None)
    return found


def stored_cfg(frame):
    return record(frame, 'cfg')[0].decode()


def four_line(name, source, frame, *extra):
    return '\n'.join(['[sim]', 'is_restarting = yes', 'is_inheriting_frame_cfg = yes',
                      f'restarting_from_modelname = {source}', f'restarting_from_frame = {frame}',
                      f'modelname = {name}', *extra]) + '\n'


def check_inherit(exe, out):
    # The fresh run of three steps, and the two kinds of restart from frame 1 of 'small'.
    fresh = cfg_text('fresh3').replace('max_steps = 2   # two steps', 'max_steps = 3')
    run_des(exe, out, 'fresh3', fresh)
    run_des(exe, out, 'inherit', four_line('inherit', 'small', 1, 'max_steps = 3   # three steps'))
    full = cfg_text('full').replace('max_steps = 2   # two steps', 'max_steps = 3\nis_restarting = yes\n'
                                    'restarting_from_modelname = small\nrestarting_from_frame = 1')
    run_des(exe, out, 'full', full)
    for frame in (2, 3):
        a, b, c = (frame_data(out/f'{n}.save.{frame:06d}.vtkhdf') for n in ('fresh3', 'inherit', 'full'))
        assert a == b == c, (frame, sorted(k for k in a if not (a[k] == b.get(k) == c.get(k)))[:5])
    print('inherit: a four-line restart, a full-cfg restart and a fresh run write the same fields')

    text = stored_cfg(out/'inherit.save.000003.vtkhdf')
    assert 'is_inheriting_frame_cfg' not in text, text
    assert '# ---- restart from small:1 ----' in text, text
    assert text.startswith('# Records of a frame: a check.\n'), text[:80]
    assert '# max_steps was 2 in small:1 # two steps\nmax_steps = 3   # three steps\n' in text, text
    assert '# modelname was small in small:1\nmodelname = inherit\n' in text, text
    block = restart_block(run_des(exe, out, 'leg3', four_line('leg3', 'inherit', 3, 'max_steps = 4',
                                                             '[mesh]', 'min_quality = 0.5')).stdout)
    for want in ('[restart][frame] inherit:3, written by ', '[restart][cfg] sim.modelname = leg3  (was inherit)',
                 '[restart][cfg] sim.max_steps = 4  (was 3)', '[restart][cfg] mesh.min_quality = 0.5  (was the default 0.4)'):
        assert sum(line.startswith(want) for line in block) == 1, (want, block)
    # From a frame whose defaults differ: a key that only the parent's cfg sets is labelled so.
    log = run_des(exe, out, 'inherit-edited', four_line('inherit-edited', 'edited', 1)).stdout
    block = restart_block(log)
    assert any(l.startswith(TAG + "changed, set in the parent's cfg: ") for l in block), block
    assert not any(l.startswith(TAG + 'changed, set in cfg: ') for l in block), block
    assert sum(l.startswith(TAG + 'changed, in effect: ') for l in block) == 1, block
    assert len(in_effect_warnings(log)) == 1, log
    text = stored_cfg(out/'leg3.save.000004.vtkhdf')
    assert ('# max_steps was 2 in small:1 # two steps\n# max_steps was 3 in inherit:3 # three steps\n'
            'max_steps = 4\n') in text, text
    assert text.count('# ---- restart from ') == 2, text
    full_text = stored_cfg(out/'full.save.000003.vtkhdf')
    assert '# max_steps was 2 in small:1 # two steps\nmax_steps = 3\n' in full_text, full_text
    assert full_text.count('# Records of a frame: a check.') == 1, full_text
    print('inherit: the notes of a leg, of a chain of three legs and of a full-cfg restart')

    # A full cfg that drops a key of the parent and sets a key that the parent left at its default,
    # from a parent cfg with a retired key and with another default of the dropped key.
    shutil.copyfile(out/'small.save.000001.vtkhdf', out/'aged.save.000001.vtkhdf')
    with h5py.File(out/'aged.save.000001.vtkhdf', 'r+') as f:
        cfg = f['provenance/cfg'][()].decode().replace('[sim]\n', '[sim]\nold_key = 7\n', 1)
        del f['provenance/cfg']
        f['provenance'].create_dataset('cfg', data=np.bytes_(cfg.encode()))
    edit_defaults(out/'aged.save.000001.vtkhdf', lambda d: d.update({'control.damping_factor': '777'}))
    assert re.search(r'^damping_factor = 0.3$', full, re.M), 'the cfg must set damping_factor = 0.3'
    full_aged = (re.sub(r'^damping_factor = 0.3\n', '', full, flags=re.M)
                 .replace('[mesh]\n', '[mesh]\nmin_quality = 0.5\n', 1)
                 .replace('restarting_from_modelname = small', 'restarting_from_modelname = aged')
                 .replace('modelname = full', 'modelname = full-aged'))
    block = restart_block(run_des(exe, out, 'full-aged', full_aged).stdout)
    for want in ('[restart][cfg] control.damping_factor = the default 0.8  (was 0.3)',
                 '[restart][cfg] mesh.min_quality = 0.5  (was the default 0.4)',
                 '[restart][cfg] sim.old_key: retired in this build  (was 7)',
                 TAG + "changed, set in the parent's cfg: control.damping_factor  777 -> 0.8"):
        assert want in block, (want, block)
    text = stored_cfg(out/'full-aged.save.000001.vtkhdf')
    assert '# old_key = 7 in aged:1, retired in this build\n' in text, text
    assert '# damping_factor = 0.3 in aged:1, now the default 0.8\n' in text, text
    assert '# min_quality was 0.4 in aged:1, the default\nmin_quality = 0.5\n' in text, text
    print('inherit: a dropped, a new and a retired key are reported with their defaults, and become notes')

    # Keys written as section.key before any section, in the input and in the parent.
    dotted = ''.join(f'sim.{k} = {v}\n' for k, v in (
        ('is_restarting', 'yes'), ('is_inheriting_frame_cfg', 'yes'), ('restarting_from_modelname', 'small'),
        ('restarting_from_frame', '1'), ('modelname', 'dotted'), ('max_steps', '3')))
    run_des(exe, out, 'dotted', dotted)
    assert frame_data(out/'dotted.save.000003.vtkhdf') == frame_data(out/'inherit.save.000003.vtkhdf')
    run_des(exe, out, 'from-dotted', four_line('from-dotted', 'dotted', 3, 'max_steps = 4'))
    # A parent cfg with a repeated [sim] header.
    shutil.copyfile(out/'small.save.000001.vtkhdf', out/'twice.save.000001.vtkhdf')
    with h5py.File(out/'twice.save.000001.vtkhdf', 'r+') as f:
        cfg = f['provenance/cfg'][()].decode() + '\n[sim]\nhas_marker_output = yes\n'
        del f['provenance/cfg']
        f['provenance'].create_dataset('cfg', data=np.bytes_(cfg.encode()))
    run_des(exe, out, 'from-twice', four_line('from-twice', 'twice', 1, 'max_steps = 3'))
    assert stored_cfg(out/'from-twice.save.000003.vtkhdf').count('\nis_restarting = yes\n') == 1
    # A cfg restored from a frame, as a full cfg: the parent's notes once.
    restored = re.sub(r'^modelname = inherit$', 'modelname = restored',
                      stored_cfg(out/'inherit.save.000003.vtkhdf'), flags=re.M)
    restored = (restored.replace('restarting_from_modelname = small', 'restarting_from_modelname = inherit')
                .replace('restarting_from_frame = 1', 'restarting_from_frame = 3')
                .replace('max_steps = 3   # three steps', 'max_steps = 4'))
    run_des(exe, out, 'restored', restored)
    text = stored_cfg(out/'restored.save.000004.vtkhdf')
    assert text.count('# max_steps was 2 in small:1') == 1, text
    assert '# max_steps was 3 in inherit:3 # three steps\nmax_steps = 4\n' in text, text
    # The same, saved with CRLF line ends.
    (out/'crlf.cfg').write_bytes(re.sub(r'^modelname = restored$', 'modelname = crlf', restored,
                                        flags=re.M).replace('\n', '\r\n').encode())
    run_des(exe, out, 'crlf', None)
    text = stored_cfg(out/'crlf.save.000004.vtkhdf')
    assert text.count('# max_steps was 2 in small:1') == 1 and text.count('# ---- restart from inherit:3') == 1
    assert '\r' not in text, 'the merged cfg keeps a CR'
    print('inherit: dotted keys, a repeated section and a restored cfg (LF and CRLF) merge as written')

    # Refusals.
    def refused(name, text, code, words):
        r = run_des(exe, out, name, text, check=False)
        assert r.returncode == code and words in r.stdout, (name, r.returncode, r.stdout[-400:])
    refused('no-restart', '[sim]\nis_inheriting_frame_cfg = yes\n', 10, 'needs sim.is_restarting = yes')
    refused('no-source', '[sim]\nis_restarting = yes\nis_inheriting_frame_cfg = yes\n', 10,
            'must set sim.restarting_from_modelname and sim.restarting_from_frame itself')
    refused('no-name', cfg_text('no-name').replace('modelname = no-name\n', ''), 10,
            "the option 'sim.modelname' is required but missing")
    refused('from-old-cfg', four_line('x', 'old', 1), 22, 'holds no cfg')
    refused('from-missing', four_line('z', 'small', 9), 20, 'cannot open the frame')
    refused('from-aged', four_line('y', 'aged', 1), 11, 'utils/recreate_cfg.py')
    print('inherit: each refusal stops the run with its message')


def recreate(frame, *args, check=True):
    return subprocess.run([sys.executable, str(RECREATE), str(frame), *map(str, args)],
                          capture_output=True, text=True, check=check)


def check_recreate(exe, out):
    rerun = out/'rerun'
    rerun.mkdir()
    recreate(out/'small.save.000002.vtkhdf', '-o', rerun/'small.cfg')
    restored = (rerun/'small.cfg').read_text()
    assert restored.count('# ==== restored by utils/recreate_cfg.py from small.save.000002.vtkhdf') == 1
    assert '# Restart: no\n' in restored and '#   make ndims=' in restored, restored[:600]
    assert restored.endswith((out/'small.cfg').read_text()), 'the stored cfg follows the header'
    run_des(exe, rerun, 'small', None)
    for frame in (0, 1, 2):
        a, b = (frame_data(d/f'small.save.{frame:06d}.vtkhdf') for d in (out, rerun))
        assert a == b, (frame, sorted(k for k in a if a[k] != b.get(k))[:5])
    again = recreate(rerun/'small.save.000002.vtkhdf').stdout
    assert again.count('# ==== restored by utils/recreate_cfg.py') == 1, again[:800]
    assert again.count('# ==== end of the recreate_cfg.py header ====') == 1, again[:800]
    # A header whose last line a user deleted stays, with the cfg below it.
    shutil.copyfile(rerun/'small.save.000002.vtkhdf', out/'cut.save.000002.vtkhdf')
    with h5py.File(out/'cut.save.000002.vtkhdf', 'r+') as f:
        cut = f['provenance/cfg'][()].decode().replace('# ==== end of the recreate_cfg.py header ====\n', '')
        del f['provenance/cfg']
        f['provenance'].create_dataset('cfg', data=np.bytes_(cut.encode()))
    assert recreate(out/'cut.save.000002.vtkhdf').stdout.endswith(cut)
    print('recreate: the rerun of a restored cfg writes the original fields; a second restore has one header')

    # A cfg in another encoding than UTF-8 comes back byte for byte.
    shutil.copyfile(out/'small.save.000002.vtkhdf', out/'latin.save.000002.vtkhdf')
    with h5py.File(out/'latin.save.000002.vtkhdf', 'r+') as f:
        latin = b'# T in \xb0C\n' + f['provenance/cfg'][()].rstrip(b'\0')
        del f['provenance/cfg']
        f['provenance'].create_dataset('cfg', data=np.bytes_(latin))
    recreate(out/'latin.save.000002.vtkhdf', '-o', out/'latin.cfg')
    assert (out/'latin.cfg').read_bytes().endswith(latin)
    piped = subprocess.run([sys.executable, str(RECREATE), str(out/'latin.save.000002.vtkhdf')],
                           capture_output=True, check=True).stdout
    assert piped.endswith(latin)
    print('recreate: a cfg in another encoding comes back byte for byte')

    leg = recreate(out/'inherit.save.000003.vtkhdf').stdout
    assert '# Restart: yes, from small:1: a rerun of this cfg needs that frame\n' in leg, leg[:400]
    assert '# max_steps was 2 in small:1' in leg, leg
    r = recreate(out/'converted'/'old.save.000001.vtkhdf', check=False)
    assert r.returncode == 1 and 'holds no cfg' in r.stderr, (r.returncode, r.stderr)
    assert recreate(out/'small.save.000002.vtkhdf', '-o', rerun/'small.cfg', check=False).returncode == 1
    print('recreate: a restart frame says so; a frame without a cfg and an existing file are refused')


def check_mpi(mpi, launcher, out):
    out.mkdir(parents=True, exist_ok=True)
    def run(name, text, check=True):
        (out/f'{name}.cfg').write_text(text)
        r = subprocess.run(shlex.split(launcher) + ['-n', '2', str(mpi), f'{name}.cfg'], cwd=out,
                           env=dict(os.environ, OMP_NUM_THREADS='1'), capture_output=True, timeout=300)
        log = r.stdout.decode(errors='replace') + r.stderr.decode(errors='replace')
        assert not check or r.returncode == 0, (name, r.returncode, log[-600:])
        return r.returncode, log
    run('mp', cfg_text('mp'))
    run('mp-inherit', four_line('mp-inherit', 'mp', 1, 'max_steps = 3'))
    full = cfg_text('mp-full').replace('max_steps = 2   # two steps', 'max_steps = 3\nis_restarting = yes\n'
                                       'restarting_from_modelname = mp\nrestarting_from_frame = 1')
    run('mp-full', full)
    for frame in (2, 3):
        a, b = (frame_data(out/f'{n}.save.{frame:06d}.vtkhdf') for n in ('mp-inherit', 'mp-full'))
        assert a == b, (frame, sorted(k for k in a if a[k] != b.get(k))[:5])
    block = restart_block(run('mp-inherit-2', four_line('mp-inherit-2', 'mp', 1, 'max_steps = 2'))[1])
    assert sum(line.startswith('[restart][frame] ') for line in block) == 1, block
    print('mpi: on 2 ranks, a four-line restart and a full-cfg restart write the same fields; '
          'rank 0 alone prints the restart block')
    for name, text, code, words in (
            ('mp-missing', four_line('mp-missing', 'mp', 9), 20, 'cannot open the frame'),
            ('mp-no-restart', '[sim]\nis_inheriting_frame_cfg = yes\n', 10, 'needs sim.is_restarting = yes')):
        returncode, log = run(name, text, check=False)
        assert returncode == code and log.count(words) == 1, (name, returncode, log[-600:])
    print('mpi: each refusal prints its message once, with the serial exit code')


def main():
    p = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    p.add_argument('exe', type=Path)
    p.add_argument('out', type=Path)
    p.add_argument('--mpi', type=Path, help='an MPI build: run only the MPI checks')
    p.add_argument('--launcher', default='mpiexec --oversubscribe --bind-to none')
    args = p.parse_args()
    if args.mpi:
        check_mpi(args.mpi.resolve(), args.launcher, args.out)
        return
    exe = args.exe.resolve()
    check_cfg(exe, args.out)
    check_defaults(exe, args.out)
    check_build(exe, args.out)
    check_marker_file(exe, args.out)
    check_restart_defaults(exe, args.out)
    check_inherit(exe, args.out)
    check_recreate(exe, args.out)


if __name__ == '__main__':
    main()
