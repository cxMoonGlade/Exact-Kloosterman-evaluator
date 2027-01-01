"""Verify the recorded batches or repeat their sampling with the current solver."""

import argparse
import csv
import gzip
import hashlib
import json
import math
import statistics
from collections import Counter
from pathlib import Path
from time import perf_counter_ns

from core.rank_cost_optimized_20260930.code.fwht import run as wht
from .matrix import Decomposition, F, N, Q, RANK, require
from .sampler import Sampler

ROOT = Path(__file__).resolve().parent
BATCH_SIZE = 128
SEEDS = range(202612186400, 202612186408)


def sha(data):
    return hashlib.sha256(data).hexdigest()


def digest(items):
    return sha(json.dumps(items, separators=(',', ':')).encode())


def load_batch(row, input_sha, decomposition_sha):
    i = row['batch']
    raw = (ROOT / 'records' / f'batch_{i}.json.gz').read_bytes()
    require(sha(raw) == row['record_sha256'], f'batch {i} file digest')
    record = json.loads(gzip.decompress(raw))
    require(record['batch'] == i and record['seed'] == row['seed'] == SEEDS[i], 'batch or seed')
    require(record['input_sha256'] == input_sha and record['method'] == 'full', 'input or method')
    require(record['decomposition_sha256'] == decomposition_sha, 'matrix decomposition')
    require(len(record['queries']) == row['AH_calls'] and len(record['trials']) == row['outer_trials']
            and len(record['outputs']) == row['outputs'] == BATCH_SIZE, 'saved counts')
    elapsed = sum(row[s + '_wall_ns'] for s in ('matrix', 'prepare', 'sampling'))
    require(row['returncode'] == 0 and row['process_wall_ns'] > elapsed > 0, 'batch receipt')
    return record


def check(result, record, table):
    """Check the sampled prefix including every failed inner and outer proposal."""
    trials = result['trials']
    units = result['units']
    labels = result['outputs']
    require(trials == record['trials'][:len(trials)], 'trial mismatch')
    require(labels == record['outputs'][:len(labels)], 'vertex mismatch')
    require(trials[-1][-1] == len(units) <= len(record['queries']), 'query count')
    for i, (_, a, value, _) in enumerate(units):
        require(record['queries'][i] == [a, value] and value == table[a],
                f'batch {record["batch"]}, query {i}')
    if len(labels) == BATCH_SIZE:
        require(len(trials) == len(record['trials']) and len(units) == len(record['queries']),
                'extra recorded trial or query')
        require(result['random_draws'] == record['random_draws'], 'random draw count')
        require(digest(units) == record['units_sha256'], 'inner proposals and draws')


def summarize(results, rows, live):
    trials, calls = [], []
    methods = Counter()
    parameters = set()
    v_units = 0
    for result in results:
        parameters.update(u[1] for u in result['units'])
        n = previous = start = 0
        for method, y, _, _, _, signed, draw, end in result['trials']:
            n += 1
            methods[method] += 1
            # Recovered block widths are 8, 24 and 32 bits, from low to high.
            unit = all((y >> t) & ((1 << w) - 1) for t, w in ((0, 8), (8, 24), (32, 32)))
            require((end > previous) == (method == 'V' and unit), 'inner call placement')
            v_units += int(method == 'V' and unit)
            previous = end
            if draw < signed**2:
                trials.append(n)
                calls.append(end - start)
                n, start = 0, end
        require(n == 0 and start == len(result['units']), 'incomplete batch')
    require(len(trials) == sum(len(r['outputs']) for r in results), 'output count')

    def counts(values, expected):
        return dict(total=sum(values), mean=statistics.mean(values), expected=expected,
                    se=statistics.stdev(values) / math.sqrt(len(values)) if len(values) > 1 else None)

    per_v = RANK**2 * math.prod((1 << w) - 1 for w in (8, 24, 32)) / Q
    summary = dict(mode='live' if live else 'WHT replay', batches=[row['batch'] for row in rows],
                   outputs=len(trials), trials=counts(trials, 9), queries=counts(calls, 3 * per_v),
                   expected_queries_per_V=per_v, methods=methods, V_all_nonzero=v_units,
                   V_with_zero=methods['V'] - v_units, distinct_parameters=len(parameters),
                   random_draws=sum(r['random_draws'] for r in results))
    if live:
        summary['first_vertex_by_batch'] = [r['outputs'][0] for r in results]
        summary['live_loop_ms_per_output_by_batch'] = [
            r['loop_ns'] / 1e6 / len(r['outputs']) for r in results]
    else:
        require((len(trials), sum(trials), sum(calls), len(parameters)) == (1024, 8773, 147019, 255),
                'campaign totals')
        require(methods == {'V': 2952, 'I': 2919, 'R': 2902} and v_units == 2937, 'branch totals')
        summary['recorded_median_wall_ms'] = {
            stage + ('_per_output' if stage in ('sampling', 'process') else '_per_batch'):
            statistics.median(row[stage + '_wall_ns'] /
                              (row['outputs'] if stage in ('sampling', 'process') else 1)
                              for row in rows) / 1e6
            for stage in ('matrix', 'prepare', 'sampling', 'process')}
    return summary


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--live', type=int, metavar='COUNT',
                        help='call ah_exact for the first 1 to 128 samples per selected batch')
    group = parser.add_mutually_exclusive_group()
    group.add_argument('--batch', type=int, choices=range(8), help='live batch index (default 0)')
    group.add_argument('--all-batches', action='store_true', help='use all eight live seeds')
    args = parser.parse_args()
    if args.live is not None and not 1 <= args.live <= BATCH_SIZE:
        parser.error('--live must be between 1 and 128')
    if args.live is None and (args.batch is not None or args.all_batches):
        parser.error('batch selection requires --live')

    raw = (ROOT / 'input.json').read_bytes()
    inp = json.loads(raw)
    d = Decomposition(inp)
    require(d.widths == [8, 24, 32] and inp['delta'] == 2, 'RV instance')
    recovered = digest([d.widths, list(map(list, d.blocks)), d.to_wire, d.from_wire])
    table = [0] + wht(N, RANK, F, range(1, 1 << N))['outputs']
    require(table == json.loads((ROOT / 'wht.json').read_text()), 'WHT table')
    with (ROOT / 'batches.csv').open(newline='') as stream:
        rows = [{k: v if k.endswith('_sha256') else int(v) for k, v in row.items()}
                for row in csv.DictReader(stream)]
    require([r['batch'] for r in rows] == list(range(8)), 'batch order')
    if args.live and not args.all_batches:
        rows = [rows[args.batch or 0]]

    results = []
    for row in rows:
        record = load_batch(row, sha(raw), recovered)
        sampler = Sampler(d)
        if args.live:
            from ah_exact import Solver
            solve = Solver(N, RANK, method='full')
            query = lambda a: solve(F, a)
        else:
            query = table.__getitem__
        start = perf_counter_ns()
        result = sampler.run(inp['start'], row['seed'], args.live or BATCH_SIZE, query)
        result['loop_ns'] = perf_counter_ns() - start
        check(result, record, table)
        results.append(result)
    print(json.dumps(summarize(results, rows, args.live), indent=2))


if __name__ == '__main__':
    main()
