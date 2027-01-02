#!/usr/bin/env python3
"""Check the --section.key=value arguments, which replace keys of the cfg file.

    check_command_line.py EXE OUT
    check_command_line.py EXE OUT --mpi MPI_EXE --launcher 'mpiexec ...'   (EXE unused)

- A run with overrides (a number, a negative number, a list, a string with spaces, a bool; keys that
  the file sets, keys and a section that it does not) writes the same fields as a run whose file
  holds these values. The order of the arguments does not matter.
  The file can also hold its keys as section.key at its top, or end its lines as Windows does.
- The stored cfg is the file with the changed lines marked "# command line", and a run of what
  utils/recreate_cfg.py restores writes the same fields again. Without overrides it is the file.
- An override wins over the file, and the file over the cfg that a restart inherits. The restart
  itself can be asked for on the command line.
- A refused override names itself and stops the run before it writes a file, with exit 11 for a
  wrong key or value and 10 for an argument in another form.
- --output-dir replaces the directory of sim.modelname, from the file, an override or the cfg that a
  restart inherits, and the run leaves nothing beside it. Two models in one directory write the
  monitor and seismic files that each writes alone.
- --validate checks the input, and --dry-run also sets up the model, a fresh one or a restart. Both
  exit with 0, or with the code of the error, and change no file, not even those of a finished run of
  the same name. --dry-run prints the mesh and dt of the first frame, and finds a missing mesh file.
- With --mpi, on 2 ranks: the same fields as with the values in the file, also when an override
  makes the restart inherit its cfg, and one message for a refused override.
"""
import argparse
import os
from pathlib import Path
import shlex
import subprocess
import sys

import h5py

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from des_test_utils import fields, physical_differences, read_config, write_config

RECREATE = HERE.parents[1]/'utils'/'recreate_cfg.py'
CONFIG, CONFIG_VALUE, IO_OPEN = 10, 11, 20


def base():
    cfg = read_config(HERE/'pt_hydrostatic_equilibrium.cfg')
    cfg['sim'].update(modelname='run', max_steps='2', output_step_interval='1')
    return cfg


def run(command, folder, *arguments):
    folder.mkdir(parents=True, exist_ok=True)
    return subprocess.run([*command, *arguments], cwd=folder, env=dict(os.environ, OMP_NUM_THREADS='1'),
                          text=True, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, timeout=120)


def completed(command, folder, *arguments):
    result = run(command, folder, *arguments)
    assert result.returncode == 0, (arguments, result.returncode, result.stdout[-2000:])
    return result


def stored_cfg(frame):
    with h5py.File(frame, 'r') as f:
        return bytes(f['provenance/cfg'][()]).decode()


def assert_same_frames(a, b, count, what):
    for n in range(count):
        different = physical_differences(fields(f'{a}.save.{n:06d}'), fields(f'{b}.save.{n:06d}'))
        assert not different, (what, n, different[:8])


# section, key, value; the last section is not in the file
CHANGES = (('sim', 'max_steps', '3'), ('mat', 'rho0', '[3100]'), ('bc', 'vbc_val_z1', '-1e-12'),
           ('control', 'has_moving_mesh', 'no'), ('sim', 'modelname', 'a run'),
           ('debug', 'dt', 'yes'))


def check_same_as_file(command, out):
    folder = out/'values'
    folder.mkdir(parents=True)
    write_config(folder/'run.cfg', base())
    edited = base()
    for section, key, value in CHANGES:
        if not edited.has_section(section):
            edited.add_section(section)
        edited[section][key] = value
    edited['sim']['modelname'] = 'file'
    write_config(folder/'file.cfg', edited)
    overrides = [f'--{s}.{k}={v}' for s, k, v in CHANGES]
    completed(command, folder, 'file.cfg')
    completed(command, folder, *overrides[:3], 'run.cfg', *overrides[3:])
    assert_same_frames(folder/'file', folder/'a run', 4, 'overrides')

    # Each key with its section in its name, and the line ends of Windows.
    cfg = base()
    lines = [f'{s}.{k} = {v}' for s in cfg.sections() for k, v in cfg[s].items()]
    (folder/'dotted.cfg').write_bytes('\r\n'.join(lines).encode())
    completed(command, folder, 'dotted.cfg', *overrides, '--sim.output_step_interval=1')
    assert_same_frames(folder/'file', folder/'a run', 4, 'dotted keys')
    completed(command, folder, 'run.cfg', *overrides)       # for check_stored()
    print('overrides give the frames of a file with the same values')
    return folder


def check_stored(command, folder):
    text, stored = (folder/'run.cfg').read_text(), stored_cfg(folder/'a run.save.000000.vtkhdf')
    lines = stored.splitlines()
    assert [l for l in lines if '# command line' not in l and l != '[debug]'] == \
        [l for l in text.splitlines() if not l.startswith(tuple(f'{k} = ' for _, k, _ in CHANGES))], stored
    assert 'max_steps = 3   # command line; was 2' in lines and 'dt = yes   # command line' in lines, stored
    restored = subprocess.run([sys.executable, str(RECREATE), str(folder/'a run.save.000000.vtkhdf')],
                              cwd=folder, text=True, stdout=subprocess.PIPE, check=True).stdout
    (folder/'again.cfg').write_text(restored)
    completed(command, folder, 'again.cfg', '--sim.modelname=again')
    assert_same_frames(folder/'file', folder/'again', 4, 'restored cfg')
    completed(command, folder, 'run.cfg')
    assert stored_cfg(folder/'run.save.000000.vtkhdf') == text
    print('the stored cfg marks the overrides and repeats the run')


def check_precedence(command, out):
    folder = out/'restart'
    folder.mkdir(parents=True)
    write_config(folder/'run.cfg', base())
    completed(command, folder, 'run.cfg')
    (folder/'leg.cfg').write_text('[sim]\nis_restarting = yes\nrestarting_from_modelname = run\n'
                                  'restarting_from_frame = 1\nmodelname = leg\nmax_steps = 3\n')
    log = completed(command, folder, 'leg.cfg', '--sim.is_inheriting_frame_cfg=yes', '--sim.max_steps=4').stdout
    assert log.count('[restart][cfg] sim.max_steps = 4  (was 2)') == 1, log[-3000:]
    stored = stored_cfg(folder/'leg.save.000001.vtkhdf')
    assert '# max_steps was 2 in run:1\nmax_steps = 4   # command line; was 3\n' in stored, stored
    write_config(folder/'whole.cfg', base())
    completed(command, folder, 'whole.cfg', '--sim.modelname=whole', '--sim.max_steps=4')
    for n in (2, 3, 4):
        different = physical_differences(fields(folder/f'leg.save.{n:06d}'), fields(folder/f'whole.save.{n:06d}'))
        assert not different, (n, different[:8])
    print('command line > file > inherited cfg')


def check_refused(command, out):
    folder = out/'refused'
    folder.mkdir(parents=True)
    write_config(folder/'run.cfg', base())
    nameless = base()
    del nameless['sim']['modelname']
    write_config(folder/'nameless.cfg', nameless)
    for arguments, code, message in (
            (['--sim.max_step=5'], CONFIG_VALUE, "--sim.max_step=5: unrecognised option 'sim.max_step'"),
            (['--sim.max_steps=5', '--sim.max_steps=5'], CONFIG_VALUE, '--sim.max_steps=5: given more than once'),
            (['--sim.max_steps=5 # five'], CONFIG_VALUE, "cannot hold '#'"),
            (['--sim.max_steps=5\nmax_time_in_yr=1'], CONFIG_VALUE, 'or a line break'),
            (['--sim.max_steps=five'], CONFIG_VALUE, '--max_steps: not a decimal integer'),
            (['--mat.rho0=3000'], CONFIG_VALUE, 'must be a list'),
            (['--monitor.output_prefix=m'], CONFIG_VALUE, 'the files are <sim.modelname>.monitor_point_N.csv'),
            (['--output-dir=out', 'nameless.cfg'], CONFIG, "the option 'sim.modelname' is required but missing"),
            (['--sim.max_steps'], CONFIG, '--sim.max_steps: no argument of DES; a key has the form --section.key=value'),
            (['--max_steps=5'], CONFIG, '--max_steps=5: no argument of DES'),
            (['--dry-run=mesh'], CONFIG, '--dry-run=mesh: no argument of DES'),
            (['-n=5'], CONFIG, '-n=5: no argument of DES')):
        result = run(command, folder, *([] if 'nameless.cfg' in arguments else ['run.cfg']), *arguments)
        assert result.stdout.count(message) == 1, (arguments, result.stdout[-2000:])
        assert result.returncode == code, (arguments, result.returncode)
        assert sorted(p.name for p in folder.iterdir()) == ['nameless.cfg', 'run.cfg'], arguments
    for arguments in ([], ['run.cfg', 'run.cfg'], ['--sim.max_steps=5'], ['run.cfg', '--sim.max_steps', '5'],
                      ['run.cfg', '--validate', '--dry-run'], ['run.cfg', '--output-dir='],
                      ['run.cfg', '--output-dir', 'out'], ['run.cfg', '--output-dir=a', '--output-dir=b']):
        result = run(command, folder, *arguments)
        assert result.returncode != 0 and 'Usage: ' in result.stdout, (arguments, result.stdout[-2000:])
    print('refused arguments name themselves and leave no file')


def check_output_dir(command, out):
    folder = out/'output-dir'
    folder.mkdir(parents=True)
    cfg = base()    # weak rock, pulled fast: an earthquake starts in the first step
    cfg['sim'].update(seismic_moment_calculate_output='yes', earthquake_start_factor='.5', earthquake_end_factor='.1')
    cfg['control'].update(has_PT='no', has_hydraulic_diffusion='no')
    cfg['bc'].update(vbc_x1='1', vbc_val_x1='1e-3')
    cfg['mat'].update(rheology_type='elasto-plastic-rate-state-friction', direct_a='[.01]', evolution_b='[.015]',
                      characteristic_velocity='[1e-9]', characteristic_distance='[1e-2]', cohesion0='[0]',
                      cohesion1='[0]', friction_angle0='[2]', friction_angle1='[2]')
    cfg['monitor'] = dict(enabled='yes', step_interval='1', num_points='1', points_x='[0.5]', points_y='[0.5]',
                          points_z='[-0.5]')
    write_config(folder/'run.cfg', cfg)
    completed(command, folder, 'run.cfg', '--output-dir=a/b/')
    completed(command, folder, 'run.cfg', '--output-dir=c', '--sim.modelname=x/y/other', '--mat.rho0=[3100]')
    completed(command, folder, 'run.cfg', '--output-dir=c')
    (folder/'leg.cfg').write_text('[sim]\nis_restarting = yes\nis_inheriting_frame_cfg = yes\n'
                                  'restarting_from_modelname = a/b/run\nrestarting_from_frame = 1\n')
    completed(command, folder, 'leg.cfg', '--output-dir=d')
    assert sorted(p.name for p in folder.iterdir()) == ['a', 'c', 'd', 'leg.cfg', 'run.cfg'], list(folder.iterdir())
    for name in ('a/b/run', 'c/other'):
        assert (folder/f'{name}.manifest').is_file() and (folder/f'{name}.save.000002.vtkhdf').is_file(), name
        assert len((folder/f'{name}.monitor_point_0.csv').read_text().splitlines()) == 4, name
        assert (folder/f'{name}.seismic_moment_magnitude.txt').read_text().count('event started') == 1, name
    assert_same_frames(folder/'a/b/run', folder/'c/run', 3, 'output directory')
    for file in ('monitor_point_0.csv', 'seismic_moment_magnitude.txt'):
        assert (folder/f'a/b/run.{file}').read_text() == (folder/f'c/run.{file}').read_text(), file
    assert (folder/'c/other.monitor_point_0.csv').read_text() != (folder/'c/run.monitor_point_0.csv').read_text()
    different = physical_differences(fields(folder/'a/b/run.save.000002'), fields(folder/'d/run.save.000002'))
    assert not different, different[:8]
    assert 'modelname = c/other   # command line; was ' in stored_cfg(folder/'c/other.save.000000.vtkhdf')
    print('--output-dir moves the output of a run and of a restart')


def snapshot(folder):
    return {p.name: (p.stat().st_mtime_ns, p.stat().st_size) for p in folder.iterdir()}


def check_modes(command, out):
    folder = out/'modes'
    folder.mkdir(parents=True)
    write_config(folder/'run.cfg', base())
    completed(command, folder, 'run.cfg')
    before = snapshot(folder)
    first = (folder/'run.info').read_text().splitlines()[0].split()     # frame, step, time, dt, wall time, nnode, nelem
    size = f'nnode = {first[5]}, nelem = {first[6]}, dt = '
    restart = ('--sim.is_restarting=yes', '--sim.restarting_from_modelname=run', '--sim.restarting_from_frame=1')
    for more in ((), restart, (*restart, '--sim.is_inheriting_frame_cfg=yes')):
        assert completed(command, folder, 'run.cfg', '--validate', *more).stdout.count('The input is valid.') == 1
        log = completed(command, folder, '--dry-run', 'run.cfg', *more).stdout
        assert log.count(size) == 1 and 'Starting simulation' not in log, log[-2000:]
        assert more or abs(float(log.split(size)[1].split()[0])/float(first[3]) - 1) < 1e-4, (log[-200:], first)
    for arguments, code in (
            (('--validate', '--sim.max_steps=five'), CONFIG_VALUE), (('--dry-run', '--sim.max_walltime=90'), CONFIG_VALUE),
            (('--dry-run', '--mesh.meshing_option=91', '--mesh.poly_filename=missing.poly'), IO_OPEN),
            (('--dry-run', *restart[:2], '--sim.restarting_from_frame=7'), IO_OPEN)):
        result = run(command, folder, 'run.cfg', *arguments)
        assert result.returncode == code, (arguments, result.returncode, result.stdout[-2000:])
    completed(command, folder, 'run.cfg', '--dry-run', '--sim.modelname=new/run')
    assert snapshot(folder) == before
    print('--validate and --dry-run change no file')


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument('exe', type=Path)
    parser.add_argument('out', type=Path)
    parser.add_argument('--mpi', type=Path)
    parser.add_argument('--launcher', default='mpiexec')
    args = parser.parse_args()
    out = args.out.resolve()
    command = [str(args.exe.resolve())]
    if args.mpi:
        command = [*shlex.split(args.launcher), '-n', '2', str(args.mpi.resolve())]
    folder = check_same_as_file(command, out)
    check_stored(command, folder)
    check_precedence(command, out)
    check_refused(command, out)
    check_output_dir(command, out)
    check_modes(command, out)
