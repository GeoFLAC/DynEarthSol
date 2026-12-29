#!/usr/bin/env python3
"""Check the frames at the end of a run and after a restart between mesh checks.

Usage: run_end_frames.py EXECUTABLE CONFIG OUTPUT_DIRECTORY

1. A run ends with a frame of its last step: at sim.max_steps, or on the first step past
   sim.max_time_in_yr. With averaged fields, that frame holds the step's own fields under the
   averaged names off a full window; with sim.is_waiting_for_full_window the run goes on to the
   first mesh check that ends a full window. The last frame keeps the output schedule: a
   restart from it with a larger sim.max_steps writes the frames of the later steps byte for
   byte as a run that never stopped. A restart from it with the same limits runs no step and
   writes no frame.
2. A restart with averaged fields from a frame between mesh checks writes its first regular
   frame on schedule, with the step's own fields under the averaged names; with
   sim.is_waiting_for_full_window, at the first mesh check that ends a full window. The frames
   after it are those of a run that never stopped.
3. A frame held back past later targets of the schedule counts them: regular frames go on.
4. Every frame of each of these runs holds the same names.
The output directory keeps the configs and logs.
"""
import argparse
from pathlib import Path
import sys

import h5py

sys.path.insert(0, str(Path(__file__).resolve().parent))
from des_test_utils import check_same_fields, read_config, run_des
from des_test_utils import runtime_key
from restart_every_frame import fields

OUTPUT_EVERY = 500   # steps between regular frames
CHECK_EVERY = 100    # mesh.quality_check_step_interval, the averaging window
AVERAGED = ('velocity averaged', 'plastic strain-rate averaged', 'strain-rate averaged',
            'stress averaged')


def run(executable, source, output, name, **sim):
    cfg = read_config(source)
    for key in ('max_steps', 'max_time_in_yr'):
        cfg['sim'].pop(key, None)
    cfg['sim'].update(modelname=name, output_step_interval=str(OUTPUT_EVERY),
                      is_outputting_averaged_fields='no')
    cfg['sim'].update({k: str(v) for k, v in sim.items()})
    cfg['mesh']['quality_check_step_interval'] = str(CHECK_EVERY)
    run_des(executable, output, name, cfg, timeout=600)


def restart(executable, source, output, name, start, frame, **sim):
    run(executable, source, output, name, is_restarting='yes',
        restarting_from_modelname=str(output / start), restarting_from_frame=frame, **sim)


def frames(output, name):
    """{frame number: (step, time in s)} of the frames on disk."""
    result = {}
    for path in output.glob(name + '.save.*.vtkhdf'):
        with h5py.File(path, 'r') as stream:
            result[int(path.name.split('.')[2])] = (int(stream['steps'][0]),
                                                     float(stream['time_sec'][0]))
    return dict(sorted(result.items()))


def steps(output, name):
    return [s for s, _ in frames(output, name).values()]


def same_frames(output, a, b, at_steps):
    """The frames of a and b at these steps hold the same datasets, byte for byte."""
    by_step = lambda name: {s: f for f, (s, _) in frames(output, name).items()}
    fa, fb = by_step(a), by_step(b)
    for s in at_steps:
        x, y = fields(output, a, fa[s], False), fields(output, b, fb[s], False)
        diff = sorted(k for k in x.keys() | y.keys()
                      if not runtime_key(k) and x.get(k) != y.get(k))
        assert not diff, f'{b} step {s} differs from {a} in {diff[:6]}'


def full_window(output, name, frame):
    """The frame holds the averaged fields as arrays of their own, over a window of
    CHECK_EVERY - 1 steps after its first: dt_sec is that span's mean step."""
    with h5py.File(output / f'{name}.save.{frame:06d}.vtkhdf', 'r') as stream:
        for n in AVERAGED:
            assert n in stream and stream[n] != stream[n[:-len(' averaged')]], \
                f'{name} frame {frame}: {n} is not an array of its own'
        return float(stream['dt_sec'][0])


def linked(output, name, frame):
    """The frame holds the step's own fields under the averaged names."""
    with h5py.File(output / f'{name}.save.{frame:06d}.vtkhdf', 'r') as stream:
        for n in AVERAGED:
            assert n in stream and stream[n] == stream[n[:-len(' averaged')]], \
                f'{name} frame {frame}: {n} is not a link to the step\'s own field'


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('executable', type=Path)
    parser.add_argument('source', type=Path)
    parser.add_argument('output', type=Path)
    args = parser.parse_args()
    exe, src, out = args.executable, args.source, args.output.resolve()
    out.mkdir(parents=True)

    # 1. The last frame of a run, and restarts from it.
    run(exe, src, out, 'plain', max_steps=1250)
    assert steps(out, 'plain') == [0, 500, 1000, 1250], steps(out, 'plain')
    run(exe, src, out, 'plain2250', max_steps=2250)
    assert steps(out, 'plain2250') == [0, 500, 1000, 1500, 2000, 2250], steps(out, 'plain2250')
    restart(exe, src, out, 'again', 'plain', 3, max_steps=1250)
    assert steps(out, 'again') == [1250], steps(out, 'again')
    assert 's/step' not in (out / 'again.log').read_text()
    restart(exe, src, out, 'longer', 'plain', 3, max_steps=2250)
    assert steps(out, 'longer') == [1250, 1500, 2000, 2250], steps(out, 'longer')
    assert '/ 1000 =' in (out / 'longer.log').read_text()
    same_frames(out, 'plain2250', 'longer', [1500, 2000, 2250])

    avg = dict(is_outputting_averaged_fields='yes')
    wait = dict(avg, is_waiting_for_full_window='yes')
    run(exe, src, out, 'avg', max_steps=1255, **avg)
    assert steps(out, 'avg') == [0, 500, 1000, 1255], steps(out, 'avg')
    full_window(out, 'avg', 2)
    linked(out, 'avg', 3)
    run(exe, src, out, 'avgwait', max_steps=1255, **wait)
    assert steps(out, 'avgwait') == [0, 500, 1000, 1300], steps(out, 'avgwait')
    full_window(out, 'avgwait', 3)

    year = 365.2422 * 86400
    run(exe, src, out, 'avgtime', max_time_in_yr=97, **avg)
    run(exe, src, out, 'avgtimewait', max_time_in_yr=97, **wait)
    run(exe, src, out, 'plaintime', max_time_in_yr=97)
    end = list(frames(out, 'avgtime').values())[-1]
    end_wait = list(frames(out, 'avgtimewait').values())[-1]
    assert end == list(frames(out, 'plaintime').values())[-1], (end, 'plaintime')
    assert end[1] > 97 * year and end[0] % CHECK_EVERY != 0, (end[0], end[1] / year)
    linked(out, 'avgtime', len(frames(out, 'avgtime')) - 1)
    assert end_wait[0] % CHECK_EVERY == 0 and end[0] < end_wait[0] < end[0] + CHECK_EVERY, \
        (end, end_wait)
    full_window(out, 'avgtimewait', len(frames(out, 'avgtimewait')) - 1)

    # 2. A restart between mesh checks, 50 steps before a regular frame is due. The later
    # frames are those of a run that never stopped.
    run(exe, src, out, 'held', max_steps=1450)
    assert steps(out, 'held') == [0, 500, 1000, 1450], steps(out, 'held')
    run(exe, src, out, 'avg2250', max_steps=2250, **avg)
    assert steps(out, 'avg2250') == [0, 500, 1000, 1500, 2000, 2250], steps(out, 'avg2250')
    restart(exe, src, out, 'ontime', 'held', 3, max_steps=2250, **avg)
    assert steps(out, 'ontime') == [1450, 1500, 2000, 2250], steps(out, 'ontime')
    linked(out, 'ontime', 4)
    same_frames(out, 'avg2250', 'ontime', [2000, 2250])
    # Waiting, the frame due at 1500 waits for the window 1501..1600.
    run(exe, src, out, 'avg2250wait', max_steps=2250, **wait)
    assert steps(out, 'avg2250wait') == [0, 500, 1000, 1500, 2000, 2300], \
        steps(out, 'avg2250wait')
    restart(exe, src, out, 'delayed', 'held', 3, max_steps=2250, **wait)
    assert steps(out, 'delayed') == [1450, 1600, 2000, 2300], steps(out, 'delayed')
    full_window(out, 'delayed', 4)
    same_frames(out, 'avg2250wait', 'delayed', [2000, 2300])

    # 3. A changed output interval at a restart on step 20 starts the schedule there: its
    # targets (520, 1020, ...) are off the mesh checks. A restart on step 1010 waits for the
    # window 1101..1200, which holds back the frame due at 1020 by more than a window.
    run(exe, src, out, 'shift', max_steps=20, output_step_interval=1500)
    restart(exe, src, out, 'shift', 'shift', 1, max_steps=1010)
    assert steps(out, 'shift') == [0, 20, 520, 1010], steps(out, 'shift')
    restart(exe, src, out, 'shiftwait', 'shift', 3, max_steps=2000, **wait)
    assert steps(out, 'shiftwait') == [1010, 1200, 1600, 2000], steps(out, 'shiftwait')
    restart(exe, src, out, 'shifton', 'shift', 3, max_steps=2000, **avg)
    assert steps(out, 'shifton') == [1010, 1100, 1600, 2000], steps(out, 'shifton')
    linked(out, 'shifton', 4)

    for info in out.glob('*.info'):
        check_same_fields(out, info.stem)
    print('PASS: a run ends with a frame of its last step, a restart from it continues the '
          'schedule, and a restart between mesh checks writes its frames on schedule, or with '
          'sim.is_waiting_for_full_window at full windows')


if __name__ == '__main__':
    main()
