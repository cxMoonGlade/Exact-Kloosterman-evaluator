"""Verify the archived comparisons, recompute Table I and optionally redraw Fig. 3."""

import argparse
from collections import Counter, defaultdict
import csv
import json
import math
from pathlib import Path
from statistics import median

from . import plot, validate
from .cases import DEGREES, HERE, PAIRED, RANKS, cases, four, require, rows, schedule


def check_pari(runs):
    """Compare all individual times, CPUs and schedules with the original PARI release."""
    seen = set()
    for line in rows(HERE.parents[1] / 'results/pari_25_cells.csv'):
        key = int(line['N']), int(line['L']), line['method']
        require(key[2] == 'pari_cyclic' and key not in seen, key)
        seen.add(key)
        samples = []
        for rep, label in enumerate(json.loads(line['scheduling'])):
            row = runs[key + (rep,)]
            mode = 'parallel' if label['execution_epoch'] == 'pcores_parallel_20261006_v1' else 'serial'
            require((int(row['cpu']), row['schedule'], rep) == (label['cpu'], mode, label['repeat']), key)
            samples.append(float(row['wall_s']))
        require(samples == json.loads(line['samples']), key)
        require(sorted(samples) == [float(line[k]) for k in ('minimum','median','maximum')], key)
    require(len(seen) == 25, 'PARI coverage')


def figure(refs):
    expected = {(n, r, method, rep) for r in RANKS for method in plot.FIELD
                for n in DEGREES if method == 'ah' or n <= (24 if method == 'fwht' else 16)
                for rep in range(3)}
    runs, events, excluded = {}, [], []
    counts = Counter()
    for row in rows('figure3_runs.csv'):
        n, r, rep, cpu = (int(row[k]) for k in ('N', 'r', 'rep', 'cpu'))
        method, mode = row['method'], row['schedule']
        key = (n, r, method, rep)
        secs = float(row['wall_s'])
        require(key in expected and 0 < secs < math.inf, key)
        if int(row['exit']):
            require(row['exit'] == '-9' and all(not row[f'k{j}'] for j in range(4)), key)
            excluded.append(row['attempt'])
            continue
        require(key not in runs and four(row, 'k') == refs[n, r], key)
        runs[key] = row
        if method == 'ah':
            idx = (DEGREES.index(n) * len(RANKS) + RANKS.index(r)) * 3 + rep
            require(mode == 'serial' and cpu == 0 and row['attempt'] == f'{idx:03}', key)
            require((int(row['stop_ns']) - int(row['start_ns'])) / 1e9 == secs, key)
            counts['ah'] += 1
        else:
            counts[mode] += 1
            if mode == 'parallel':
                start, stop = int(row['start_ns']), int(row['stop_ns'])
                require(n <= 16 and (stop-start)/1e9 >= secs, key)
                events.extend([(start, 1, cpu), (stop, -1, cpu)])
            else:
                require(cpu == 4 and not row['start_ns'] and not row['stop_ns'], key)
    require(set(runs) == expected and counts == dict(ah=135, serial=120, parallel=270), counts)
    require(excluded == ['conv_binary_N16_L6_r0_a00'] and
            runs[16, 6, 'conv_binary', 0]['attempt'] == 'conv_binary_N16_L6_r0_a01', excluded)
    end = -1
    for row in sorted((v for v in runs.values() if v['method'] == 'ah'), key=lambda v: v['attempt']):
        require(int(row['start_ns']) >= end, row['attempt'])
        end = int(row['stop_ns'])
    active, peak = set(), 0
    for t, delta, cpu in sorted(events):
        if delta == 1:
            require(cpu not in active, ('Overlapping jobs', cpu, t))
            active.add(cpu)
            peak = max(peak, len(active))
        else:
            active.remove(cpu)
    require(not active and peak == 5, ('Parallel phase', peak))
    check_pari(runs)
    summary = {}
    data = []
    for n, r, method in sorted({key[:3] for key in runs}):
        times = [float(runs[n, r, method, i]['wall_s']) for i in range(3)]
        stats = median(times), min(times), max(times)
        summary[r, method, n] = stats
        data.append((n, r, method, *stats, *times))
    for r in RANKS:
        require(all(summary[r, 'fwht', 16][0] < summary[r, m, 16][0]
                    for m in plot.FIELD if m not in ('ah', 'fwht')), r)
        require((summary[r, 'ah', 12][0] < summary[r, 'fwht', 12][0]) == (r <= 8), r)
    print('Fig. 3  175 medians and ranges from 525 completed runs. Excluded one interrupted attempt.')
    print('        135 serial AH runs. Table runs included 120 serial and 270 with up to five at once.')
    for method in ('ah', 'fwht'):
        times = [summary[r, method, 24][0] for r in RANKS]
        print(f'        N=24 {method} medians in seconds from {min(times):.9g} to {max(times):.9g}.')
    return summary, data


def table(refs):
    times = defaultdict(list)
    end = -1
    for i, (row, planned) in enumerate(zip(rows('table1_runs.csv'), schedule(), strict=True)):
        rep, n, r, method = planned
        require((int(row['rep']), int(row['N']), int(row['r']), row['method']) == planned, i)
        require(int(row['index']) == i and row['cpu'] == '4' and row['exit'] == '0', i)
        require(four(row, 'k') == refs[n, r], i)
        start, stop, wall = (int(row[k]) for k in ('start_ns', 'stop_ns', 'wall_ns'))
        require(start >= end and stop-start == wall > 0, i)
        end = stop
        times[n, r, method].append(wall)
    ratios, data = {}, []
    print('Table I  WHT / AH, ratio of the two ten-run median times')
    print('  N', *(f'{r:>5}' for r in RANKS))
    for n in PAIRED:
        for r in RANKS:
            ah, wht = [median(times[n, r, m]) for m in ('AH', 'WHT')]
            ratios[n, r] = wht / ah
            data.append((n, r, ah/1e9, wht/1e9, wht/ah, f'{wht/ah:.2f}'))
        print(f'{n:3}', *(f'{ratios[n, r]:5.2f}' for r in RANKS))
    first = [min(n for n in PAIRED if ratios[n, r] > 1) for r in RANKS]
    require(first == [13, 13, 13, 13, 14], first)
    print('First N with a lower AH median by rank', *first)
    return data


def write(path, columns, data):
    with path.open('w', newline='', encoding='ascii') as stream:
        writer = csv.writer(stream, lineterminator='\n')
        writer.writerow(columns.split())
        writer.writerows(data)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--out', type=Path, help='Write figure3.csv, figure3.tex and table1.csv')
    args = parser.parse_args()
    refs = cases()
    validate.verify(refs)
    summary, data = figure(refs)
    paired = table(refs)
    if args.out:
        args.out.mkdir(exist_ok=True, parents=True)
        write(args.out/'figure3.csv', 'N r method median_s minimum_s maximum_s rep0_s rep1_s rep2_s', data)
        write(args.out/'table1.csv', 'N r AH_median_s WHT_median_s WHT_over_AH printed', paired)
        plot.figure3(args.out/'figure3', summary)


if __name__ == '__main__':
    main()
