#!/usr/bin/env python3
'''Restore the cfg that made a DynEarthSol frame, below a header that says how to rebuild its executable.

The frame's /provenance holds the cfg of the run, byte for byte (for a restart leg, the merged cfg
with its notes), and the build.snapshot block of the executable (doc/provenance.md). The header
gives the revision, a clone and make line, the toolchain and the machine, and lists the input files
that the cfg sets, which the frame does not hold; a file that the run reads through a default
(mesh.poly_filename = mesh.poly) is not listed. A header that an earlier restore wrote and a
rerun stored is replaced, so a cfg restored twice has one header.

Usage: python utils/recreate_cfg.py <frame> [-o out.cfg] [-f]
       Without -o the cfg goes to the standard output.
'''
import argparse
import os
import re
import sys

import h5py

FIRST = '# ==== restored by utils/recreate_cfg.py from '
LAST = '# ==== end of the recreate_cfg.py header ===='
# The keys whose value names an input file.
FILE_KEYS = ('mesh.poly_filename', 'mesh.exo_filename', 'ic.gwb_filename', 'ic.Temp_filename',
             'ic.Nodes_filename', 'ic.Connectivity_filename',
             'control.surface_process_gospl_config_file', 'slip_source.subfault_filename')


# DES stores the cfg bytes as the user wrote them, in any encoding: bytes that are not UTF-8 pass
# through unchanged.
ERRORS = 'surrogateescape'


def text(group, name):
    '''A text record of /provenance, without the NULs that pad it.'''
    return group[name][()].rstrip(b'\0').decode('utf-8', ERRORS) if name in group else ''


def attr(group, name):
    value = group.attrs.get(name, 'unknown')
    return value.decode() if isinstance(value, bytes) else str(value)


def without_header(cfg):
    '''The cfg without the header of an earlier restore; a header without its last line stays.'''
    lines = cfg.splitlines(True)
    first = next((i for i, l in enumerate(lines) if l.startswith(FIRST)), None)
    if first is None:
        return cfg
    last = next((i for i in range(first, len(lines)) if lines[i].startswith(LAST)), None)
    if last is None:
        return cfg
    return ''.join(lines[:first] + lines[last + 1:])


def input_files(cfg):
    '''The values of FILE_KEYS that cfg sets, in the grammar of the DES parser.'''
    found, section = [], ''
    for line in cfg.splitlines():
        line = line.split('#', 1)[0].strip()
        if line.startswith('['):
            section = line[1:line.find(']')].strip()
        elif '=' in line:
            name, value = (s.strip() for s in line.split('=', 1))
            key = section + '.' + name if section else name
            if key in FILE_KEYS and value:
                found.append(value)
    return found


def build_fields(block):
    '''topic -> the text after "build.snapshot.<topic> :".'''
    fields = {}
    for line in block.splitlines():
        m = re.match(r'build\.snapshot\.(\w+)\s*:\s?(.*)$', line)
        if m:
            fields[m.group(1)] = m.group(2)
    return fields


def header(path, group, cfg, build):
    b = build_fields(build)
    code = dict(re.findall(r'(\w+)=(\S+)', b.get('code', '')))
    rev = code.get('rev', attr(group, 'code_rev'))
    commit = re.search(r'-g([0-9a-f]+)', rev)
    origin = code.get('origin', attr(group, 'code_origin'))
    url = 'https://' + origin.replace(':', '/', 1) if ':' in origin and '//' not in origin else origin
    dirty = code.get('dirty', attr(group, 'code_dirty'))
    restart = attr(group, 'restart_from')
    lines = [FIRST + '%s (written %s) ====' % (os.path.basename(path), attr(group, 'write_time')),
             '# Restart: ' + ('no' if restart == 'no' else
                              'yes, from %s: a rerun of this cfg needs that frame' % restart),
             '#',
             '# Executable: DynEarthSol %s, %s, branch %s' % (rev, dirty, code.get('branch', 'unknown')),
             '#   git clone %s && cd DynEarthSol' % url,
             '#   git checkout %s' % (commit.group(1) if commit else rev),
             # The snapshot names the GPU architecture gpu_cc=ccNN; the Makefile takes GPU_CC=NN.
             '#   make %s' % re.sub(r'\bgpu_cc=cc(\d+)', r'GPU_CC=\1', b.get('options', '').strip())]
    if dirty != 'clean':
        lines.append('# Warning: built from a changed tree (%s): the revision alone does not rebuild it.'
                     % dirty)
    lines += ['# Toolchain:  ' + b.get('toolchain', 'unknown').strip(),
              '# Libraries:  ' + b.get('libs', 'unknown').strip(),
              '# Compile:    %s   Defines: %s' % (b.get('compile', '').strip(), b.get('defines', '').strip()),
              '# Ran on:     %s, %s, omp_threads=%s, %s kernel'
              % (attr(group, 'os'), attr(group, 'cpu_model'), attr(group, 'omp_threads'), attr(group, 'kernel'))]
    files = input_files(cfg)
    if files:
        lines.append('# Input files that this cfg sets (not stored): ' + ', '.join(files))
    lines.append(LAST)
    return '\n'.join(lines) + '\n'


def main():
    p = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    p.add_argument('frame', help='a .save.NNNNNN.vtkhdf frame')
    p.add_argument('-o', '--output', help='the cfg file to write; the standard output without it')
    p.add_argument('-f', '--force', action='store_true', help='overwrite an existing output file')
    args = p.parse_args()

    with h5py.File(args.frame, 'r') as f:
        group = f['provenance'] if 'provenance' in f else None
        cfg = text(group, 'cfg') if group is not None else ''
        if not cfg:
            print('Error: %s holds no cfg: it is a frame of a build before the cfg records, '
                  'or one that utils/convert_checkpoint.py converted' % args.frame, file=sys.stderr)
            sys.exit(1)
        cfg = without_header(cfg)
        restored = header(args.frame, group, cfg, text(group, 'build')) + cfg

    if not args.output:
        sys.stdout.buffer.write(restored.encode('utf-8', ERRORS))
        return
    if os.path.exists(args.output) and not args.force:
        print('Error: %s exists; use -f to overwrite it' % args.output, file=sys.stderr)
        sys.exit(1)
    with open(args.output, 'w', newline='', encoding='utf-8', errors=ERRORS) as out:
        out.write(restored)
    print('Wrote %s' % args.output)


if __name__ == '__main__':
    main()
