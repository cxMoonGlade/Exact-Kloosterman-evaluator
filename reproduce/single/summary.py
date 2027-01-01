"""Recompute the finite-grid statistics and Figure 4 from 120 process records."""
import argparse
import csv
from fractions import Fraction
import json
import math
from pathlib import Path
from statistics import mean, stdev

import numpy as np

from .batches import ARCHIVE, BASE, order, parameters, read_batches


def validate(rows):
    """Check the grid, seeds, counts and post-batch results before aggregation."""
    table = {}
    for job, row in zip(order(), rows, strict=True):
        mode, N, ell, rep = job
        queries = row["queries"]
        facts = [
            job == tuple(row[k] for k in ("mode", "N", "ell", "rep")),
            row["f"] == BASE[N],
            row["P"] == (N*(ell-1)+1)//2 + 1,
            0 < row["batch_seconds"] < row["wall_seconds"],
            0 < row["setup_seconds"] < row["wall_seconds"],
            len(queries) == len(row["api_seconds"]),
            all(t > 0 for t in row["api_seconds"]),
            all(0 < c < (1 << N) and rho == N for c, k, rho in queries),
        ]
        if mode == "scalar":
            facts += [
                row["seed"] == 0xC6261029 + 1000*N + ell-1,
                [q[0] for q in queries] == parameters(N, row["seed"]),
                rep == 0 or queries == table[mode, N, ell, 0]["queries"],
            ]
        else:
            facts += [
                row["seed"] == 0xC4261029 + 1000*N + 10*ell + rep,
                row["field_seed"] == 0xF120261029 + 1000*N + ell,
                len(row["h"]) == ell+1 and row["h"][-1] == 1,
                len(row["outputs"]) == len(row["calls"]) == 16,
                sum(row["calls"]) == len(queries),
                row["audit"] == [queries[0], queries[-1]],
                all(0 <= x < 1 << (N*ell) and (x == 0) == (count == 0)
                    for x, count in zip(row["outputs"], row["calls"])),
            ]
        if not all(facts):
            raise ValueError(f"invalid batch {job}")
        table[job] = row
    return table


def stats(values):
    return dict(mean=mean(values), sd=stdev(values), replicates=values)


def aggregate(table, N, ell):
    samples = [table["sample", N, ell, rep] for rep in range(4)]
    scalar = [table["scalar", N, ell, rep] for rep in range(4)]
    r, Q = ell-1, 1 << (N*ell)
    expected = Fraction(r*r*(Q-1), Q)
    counts = [sum(b["calls"]) for b in samples]
    result = dict(N=N, ell=ell, r=r, label_bits=N*ell, outputs=64,
                  scalar_calls=64, sampling_calls=sum(counts),
                  expected_proposals_per_output=float(expected),
                  acquisition_seconds=stats([b["setup_seconds"] for b in scalar]),
                  query_api_seconds=stats([sum(b["api_seconds"])/16 for b in scalar]),
                  proposals_per_output=stats([n/16 for n in counts]),
                  sampling_seconds_per_output=stats([b["batch_seconds"]/16 for b in samples]),
                  end_to_end_seconds_per_output=stats([b["wall_seconds"]/16 for b in samples]),
                  audit_seconds_per_output=stats([b["audit_seconds"]/16 for b in samples]),
                  end_to_end_without_audit_seconds_per_output=stats([
                      (b["wall_seconds"]-b["audit_seconds"])/16 for b in samples]))
    if all("check_seconds" in b for b in scalar):
        result["query_instrumented_seconds"] = stats([
            (sum(b["api_seconds"]) + sum(b["check_seconds"]))/16 for b in scalar])
    return result


def fit(rows, field, seed):
    """OLS on 60 batch means, bootstrapping four batches within each cell."""
    values = [row[field]["replicates"] for row in rows]
    X = np.array([[1, math.log(row["N"]/32), math.log(row["r"]/4)]
                  for row in rows for _ in range(4)])
    y = np.array([math.log(t) for group in values for t in group])
    beta = np.linalg.lstsq(X, y, rcond=None)[0]
    residual = y-X@beta
    logs = np.log(np.array(values))
    rng = np.random.Generator(np.random.PCG64(seed))
    boot = []
    for _ in range(2000):
        indices = rng.integers(0, 4, size=(15, 4))
        sample = np.take_along_axis(logs, indices, axis=1).reshape(-1)
        boot.append(np.linalg.lstsq(X, sample, rcond=None)[0])
    bounds = np.quantile(np.array(boot), [.025, .975], axis=0)
    result = dict(response=field, observations=len(y), replicates_per_cell=4,
                  bootstrap_repetitions=2000, bootstrap_seed=seed,
                  R2=float(1-sum(residual**2)/sum((y-y.mean())**2)),
                  residual_log_RMSE=float(np.sqrt(np.mean(residual**2))),
                  max_abs_log_residual=float(max(abs(residual))))
    for j, name in enumerate(("beta0", "betaN", "betar")):
        result[name] = float(beta[j])
        result[name+"_interval"] = bounds[:, j].tolist()
    return result


def summarize(records):
    table = validate(records)
    rows = [aggregate(table, N, ell) for N in BASE for ell in range(5, 10)]
    fits = dict(query=fit(rows, "query_api_seconds", 0xC8261029),
                sampler=fit(rows, "sampling_seconds_per_output", 0xC826102A))
    expected = sum(Fraction(64*row["r"]**2)*(
        1-Fraction(1, 1 << row["label_bits"])) for row in rows)
    return dict(rows=rows, fits=fits, expected_calls_rounded=round(expected),
                total_outputs=sum(row["outputs"] for row in rows),
                total_sampling_calls=sum(row["sampling_calls"] for row in rows),
                total_scalar_calls=sum(row["scalar_calls"] for row in rows),
                total_audits=sum(len(rec.get("audit", [])) for rec in records))


def figure4(results, output):
    from ..comparison.plot import axis, build, legend, series, SAMPLE

    draw = []
    panels = [("query", "One evaluation", "Time per evaluation (s)", .0007, .07, [-3, -2]),
              ("sampler", "One sample", "Time per sample (s)", .012, 6, [-1, 0])]
    for j, (study, title, unit, ymin, ymax, powers) in enumerate(panels):
        x, y = axis(draw, rf'\textbf{{({chr(97+j)})}}\enspace {title}',
                    (13.5+89*j, 15, 74.5, 39.5), (3.85, 8.3, ymin, ymax),
                    (range(4, 9), powers), unit, r'Rank $r$')
        model = results["fits"][study]
        for N in SAMPLE:
            points = []
            for row in results["rows"]:
                if row["N"] == N:
                    cell = row[model["response"]]
                    m, sd = cell["mean"], cell["sd"]
                    points.append((row["r"], m, m-sd, m+sd))
            trend = [(r, math.exp(model["beta0"] + model["betaN"]*math.log(N/32)
                                  + model["betar"]*math.log(r/4))) for r in (4, 8)]
            series(draw, x, y, N, points, trend)
    for N, left in zip(SAMPLE, (54, 81, 108)):
        draw.extend(legend(left, 2.6, N))
    build(str(output/"sampling_scaling"), 61, draw)


def save(results, output, plot):
    output.mkdir(parents=True)
    (output/"sampling_RESULTS.json").write_text(json.dumps(results, indent=2)+"\n")
    rows = []
    for row in results["rows"]:
        flat = {}
        for key, value in row.items():
            if isinstance(value, dict):
                for statistic in ("mean", "sd"):
                    flat[key+"_"+statistic] = value[statistic]
            else:
                flat[key] = value
        rows.append(flat)
    with (output/"sampling_COSTS.csv").open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
    if plot:
        figure4(results, output)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input", type=Path, default=ARCHIVE, help="complete .jsonl.gz grid")
    parser.add_argument("--out", type=Path, help="new directory for CSV, JSON and TikZ")
    parser.add_argument("--no-plot", action="store_true", help="omit fixed-range TikZ figure")
    args = parser.parse_args()
    results = summarize(read_batches(args.input))
    top = results["rows"][-1]
    print(f'{results["total_outputs"]} outputs. Expected {results["expected_calls_rounded"]} '
          f'calls (rounded), observed {results["total_sampling_calls"]}.')
    print(f'{results["total_audits"]} endpoint checks and '
          f'{results["total_scalar_calls"]} separate scalar calls.')
    print("N=64 ell=9 means")
    for key, value in top.items():
        if isinstance(value, dict):
            print(f'  {key} = {value["mean"]:.9g}')
    for study, model in results["fits"].items():
        print(f'{study} beta_N = {model["betaN"]:.6f}, beta_r = {model["betar"]:.6f}')
    if args.out:
        save(results, args.out, not args.no_plot)


if __name__ == "__main__":
    main()
