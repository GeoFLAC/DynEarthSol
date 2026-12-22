#!/usr/bin/env python3
"""Run the cf-t0 gate (the Makefile's cf-t0-run recipe) in parallel groups.

The recipe lines are grouped by what they share: a case file, a model name (the case's modelname, a
model a check reads, an orig-<case>/ folder) or a work folder. Lines in one group keep their order;
groups run side by side on --jobs workers, each case at --omp threads; the groups of the --heavy
cases start first and run at --omp-heavy threads. A line that names nothing
(an rm of a scratch folder, say) joins the group of the line before it. A group stops at its first
failure and its later lines are reported as skipped. Every line prints PASS, FAIL or SKIP with its
wall time; the exit status is 1 if any line failed.

usage: cf_t0_par.py [--jobs N] [--omp N] [--heavy 'CASE ...'] [--omp-heavy N] [--python PY] [--exe EXE]
                    [--self-pin] [--logs DIR] [--list]
  --self-pin  run `make set` before each `make cmp`: pins from this binary (a host with no pins)

Run from benchmarks-cores/ (make cf-t0-par does that).
"""
import argparse, os, re, subprocess, sys, time
from concurrent.futures import ThreadPoolExecutor

ap = argparse.ArgumentParser()
ap.add_argument('--jobs', type=int, default=8)
ap.add_argument('--omp', type=int, default=1)
ap.add_argument('--heavy', default='', help='cases (space-separated) whose groups start first')
ap.add_argument('--omp-heavy', type=int, default=4)
ap.add_argument('--python', default=sys.executable)
ap.add_argument('--exe', default='../dynearthsol2d')
ap.add_argument('--self-pin', action='store_true')
ap.add_argument('--logs', default='cf-t0-logs')
ap.add_argument('--list', action='store_true', help='print the groups and stop')
a = ap.parse_args()

# The recipe, continuation lines joined.
recipe, cur, on = [], '', False
for raw in open('Makefile'):
    if raw.startswith('cf-t0-run:'):
        on = True
        continue
    if on and raw.strip() and not raw.startswith('\t'):
        break
    if on:
        cur += raw.rstrip('\n').lstrip('\t')
        if cur.endswith('\\'):
            cur = cur[:-1]
            continue
        if cur.strip() and not cur.strip().startswith('@echo'):
            recipe.append(re.sub(r'\s+', ' ', cur.strip()))
        cur = ''
assert recipe, 'no cf-t0-run recipe in Makefile'


def modelname(cfg):
    for l in open(cfg):
        m = re.match(r'\s*modelname\s*=\s*(\S+)', l)
        if m:
            return m.group(1)
    raise SystemExit('no modelname in %s' % cfg)


def names(line):
    """What a line reads or writes: case files, model names, folders."""
    out = set()
    for case in re.findall(r'CASE=(\S+)', line):
        out.add('case:' + case)
        if os.path.exists(case):        # a cfg the recipe writes on the fly has no file yet
            out.add('model:' + modelname(case))
    out |= {'model:' + m for m in re.findall(r'DES_MODEL_PATH=benchmarks-cores/(\S+)', line)}
    out |= {'model:' + os.path.basename(m) for m in re.findall(r'orig-\S+?/([A-Za-z0-9_.-]+)', line)}
    out |= {'model:' + m for m in re.findall(r'\b([a-z0-9][a-z0-9_.-]*-test)\b', line)}
    out |= {'case:' + c for c in re.findall(r'([A-Za-z0-9_./-]+\.cfg)\b', line)}
    return out


# Union-find over the lines.
parent = list(range(len(recipe)))


def find(i):
    while parent[i] != i:
        parent[i] = parent[parent[i]]
        i = parent[i]
    return i


owner = {}
for i, line in enumerate(recipe):
    m = re.match(r'rm -r?f (\S+)$', line)
    if m and i:                         # a cleanup follows the last line that names the folder, else the line before
        k = max([j for j in range(i) if m.group(1) in recipe[j]] or [i - 1])
        parent[find(i)] = find(k)
        continue
    ns = names(line)
    if not ns and i:
        parent[find(i)] = find(i - 1)
    for n in ns:
        if n in owner:
            parent[find(i)] = find(owner[n])
        owner[n] = i
groups = {}
for i in range(len(recipe)):
    groups.setdefault(find(i), []).append(i)
heavy = set(a.heavy.split())
assert heavy <= {c for line in recipe for c in re.findall(r'CASE=(\S+)', line)}, 'a --heavy case is not in the recipe'
is_heavy = lambda g: any(c in heavy for i in g for c in re.findall(r'CASE=(\S+)', recipe[i]))
groups = sorted(groups.values(), key=lambda g: (not is_heavy(g), g[0]))   # heavy groups first


if a.list:
    for k, g in enumerate(groups):
        print('g%02d: %s' % (k + 1, ' | '.join(recipe[i][:70] for i in g)))
    sys.exit(0)


def command(line, omp):
    """The shell command of a recipe line, as make would run it here."""
    m = re.match(r'\$\{MAKE\} (\S+)(.*)$', line)
    if m:
        return 'make %s%s NDIMS=2 OMP=%d PYTHON=%s' % (m.group(1), m.group(2), omp, a.python)
    cmd = line.replace('${PYTHON}', a.python).replace('${EXE}', a.exe)
    assert '${' not in cmd and '$(' not in cmd, 'unknown variable in: %s' % line
    return cmd


env = dict(os.environ, OMP_NUM_THREADS=str(a.omp))
env.pop('MAKEFLAGS', None)
env.pop('MFLAGS', None)
os.makedirs(a.logs, exist_ok=True)
t0 = time.time()


def run_group(k):
    rows, failed = [], False
    omp = a.omp_heavy if is_heavy(groups[k]) else a.omp
    genv = dict(env, OMP_NUM_THREADS=str(omp))
    for i in groups[k]:
        line = recipe[i]
        steps = []
        m = re.match(r'\$\{MAKE\} cmp (.*)$', line)
        if a.self_pin and m:
            steps.append('make set %s NDIMS=2 OMP=%d' % (re.sub(r' FRAME=\d+', '', m.group(1)), omp))
        steps.append(command(line, omp))
        for j, cmd in enumerate(steps):
            log = os.path.join(a.logs, 'g%02d-l%03d%s.log' % (k + 1, i + 1, 'p' if j < len(steps) - 1 else ''))
            if failed:
                rows.append(('SKIP', 0.0, cmd, log))
                continue
            s = time.time()
            with open(log, 'w') as f:
                rc = subprocess.run(cmd, shell=True, stdout=f, stderr=subprocess.STDOUT, env=genv).returncode
            rows.append(('PASS' if rc == 0 else 'FAIL', time.time() - s, cmd, log))
            failed = rc != 0
    return rows


print('cf-t0-par: %d lines in %d groups (%d heavy at OMP %d), %d jobs, OMP %d%s'
      % (len(recipe), len(groups), sum(map(is_heavy, groups)), a.omp_heavy, a.jobs, a.omp,
         ', self-pin' if a.self_pin else ''), flush=True)
with ThreadPoolExecutor(a.jobs) as pool:
    results = list(pool.map(run_group, range(len(groups))))
fails = 0
for k, rows in enumerate(results):
    for st, dt, cmd, log in rows:
        fails += st == 'FAIL'
        print('%s [g%02d] %7.1f s  %s (%s)' % (st, k + 1, dt, cmd[:150], log))
print('DONE %d steps in %d groups, %d failed, %.0f s wall' % (sum(map(len, results)), len(groups), fails,
                                                             time.time() - t0))
sys.exit(1 if fails else 0)
