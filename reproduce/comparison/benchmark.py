"""Run a fresh serial benchmark on one setting or on the full archived workload."""

import argparse
from collections import defaultdict
import json
import os
from statistics import median
import subprocess
import sys
from time import perf_counter_ns

from .cases import DEGREES, PAIRED, RANKS, cases, inputs, require, schedule
from .plot import FIELD

THREADS = ('OMP', 'OPENBLAS', 'MKL', 'BLIS', 'NUMBA', 'NUMEXPR')


def plan(args):
    if args.paired:
        if args.method or args.repeats:
            raise ValueError('--paired fixes the two methods and all ten repetitions')
        for rep, n, r, label in schedule():
            if not args.cell or args.cell == [n, r]:
                yield rep, n, r, {'AH': 'ah', 'WHT': 'fwht'}[label]
    else:
        methods = args.method or (FIELD if args.grid else ('ah', 'fwht'))
        for n in DEGREES:
            for r in RANKS:
                if args.cell and args.cell != [n, r]:
                    continue
                for m in methods:
                    if m != 'ah' and n > (24 if m == 'fwht' else 16):
                        require(args.grid, f'No {m} timing in Fig. 3 for N={n}')
                        continue
                    for rep in range(args.repeats or (3 if args.grid else 1)):
                        yield rep, n, r, m


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('cell', nargs='*', type=int, help='Field degree N and rank r')
    group = parser.add_mutually_exclusive_group()
    group.add_argument('--paired', action='store_true', help='Run the Table I pairs in order')
    group.add_argument('--grid', action='store_true', help='Run the complete Figure 3 grid serially')
    parser.add_argument('--method', nargs='+', choices=FIELD)
    parser.add_argument('--repeats', type=int)
    parser.add_argument('--cpu', type=int, help='Set the worker CPU affinity on Linux')
    args = parser.parse_args()
    if args.grid and args.cell or not args.grid and not args.paired and not args.cell:
        parser.error('Supply N r for one setting, --grid or --paired')
    if args.cell and (len(args.cell) != 2 or args.cell[0] not in (PAIRED if args.paired else DEGREES)
                      or args.cell[1] not in RANKS):
        parser.error('Use a measured N r pair')
    if args.repeats is not None and args.repeats < 1:
        parser.error('Use a positive repetition count')
    if args.cpu is not None and (not hasattr(os, 'sched_getaffinity')
                                 or args.cpu not in os.sched_getaffinity(0)):
        parser.error('CPU unavailable')
    jobs = list(plan(args))
    require(jobs and len(set(jobs)) == len(jobs), 'Empty workload or repeated method')
    refs = cases()
    env = os.environ.copy()
    env.update({k + '_NUM_THREADS': '1' for k in THREADS})
    env['VECLIB_MAXIMUM_THREADS'] = '1'
    cpu = '-' if args.cpu is None else str(args.cpu)
    times = defaultdict(list)
    for i, (rep, n, r, method) in enumerate(jobs):
        f, cs = inputs(n)
        cmd = [sys.executable, '-B', '-m', 'reproduce.comparison.worker', cpu, method,
               *map(str, (n, r, f, *cs))]
        start = perf_counter_ns()
        raw = subprocess.run(cmd, env=env, stdout=subprocess.PIPE, check=True)
        wall = perf_counter_ns() - start
        actual = json.loads(raw.stdout)
        require(actual == refs[n, r] and all(type(x) is int for x in actual), (n, r, method, actual))
        print(json.dumps(dict(index=i, rep=rep, N=n, r=r, f=f, parameters=cs, method=method,
                              outputs=actual, cpu=args.cpu, wall_ns=wall, exit=raw.returncode)), flush=True)
        times[n, r, method].append(wall)
    for (n, r, method), samples in times.items():
        print(f'N={n} r={r} {method} median {median(samples)/1e9:.9g} s, '
              f'range {min(samples)/1e9:.9g} to {max(samples)/1e9:.9g} s', file=sys.stderr)
        if method == 'ah' and (n, r, 'fwht') in times:
            ratio = median(times[n, r, 'fwht']) / median(samples)
            print(f'N={n} r={r} WHT/AH {ratio:.2f}', file=sys.stderr)


if __name__ == '__main__':
    main()
