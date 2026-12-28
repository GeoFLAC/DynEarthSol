#!/usr/bin/env python3
"""Check that a rigid top plate (bc.vbc_z1 = 8) moves by the same bits with one and with three threads.

Its velocity comes from a sum over the top nodes. The box is much wider than high, so that each thread holds
some of them.

Usage: check_platen_threads.py EXECUTABLE OUTPUT_DIRECTORY
"""
from pathlib import Path
import sys

TESTS = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(TESTS))
from des_test_utils import fields, physical_differences, read_config, run_des


def main():
    exe, out = (Path(argument).resolve() for argument in sys.argv[1:3])
    for threads in (1, 3):
        cfg = read_config(TESTS / '2d-ep-irregular.cfg', inline_comment_prefixes='#')
        cfg['sim'].update(modelname=f'plate{threads}', max_steps='200', output_step_interval='100')
        cfg['mesh']['quality_check_step_interval'] = '100'
        cfg['bc'].update(vbc_z1='8', has_water_loading='no')
        run_des(exe, out, f'plate{threads}', cfg, threads=threads)
    frames = sorted(path.name.split('.')[2] for path in out.glob('plate1.save.*.vtkhdf'))
    assert len(frames) > 1
    for frame in frames:
        one, three = (fields(out / f'plate{threads}.save.{frame}') for threads in (1, 3))
        differ = physical_differences(one, three)
        assert not differ, f'frame {frame} differs with three threads: {len(differ)} records, such as {differ[0]}'
    print(f'{len(frames)} frames with a rigid top plate have the same bytes with one and three threads')
    print('PASS')


if __name__ == '__main__':
    main()
