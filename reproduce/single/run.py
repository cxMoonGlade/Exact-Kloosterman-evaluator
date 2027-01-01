"""Generate fresh 16-output or 16-query batches from the Figure 4 seeds."""
import argparse
import gzip
import json
from pathlib import Path
import subprocess
import sys
from time import perf_counter

from ah_exact.walk import determinant
from .batches import BASE, order, parameters, read_batches
from .sampler import Evaluator, Field, audit, require, sample


def generate(mode, N, ell, rep):
    f = BASE[N]
    row = dict(mode=mode, N=N, ell=ell, rep=rep, f=f)
    if mode == "sample":
        field = Field(N, ell, f)
        seed = 0xC4261029 + 1000*N + 10*ell + rep
        evaluate = Evaluator(N, ell, f)
        result = sample(field, evaluate, seed, 16, 8192)
        proposals = result["proposals"]
        queries = [p[1:4] for p in proposals]
        for x in result["outputs"]:
            require(field.norm(x) == determinant(x, field.coeff, N, f), "wrong norm")
        begin = perf_counter()
        checks = audit(field, proposals)
        row.update(field_seed=field.seed, h=field.coeff, outputs=result["outputs"],
                   calls=result["calls"], batch_seconds=result["loop_seconds"],
                   audit=checks, audit_seconds=perf_counter()-begin)
    else:
        seed = 0xC6261029 + 1000*N + ell-1
        selected = parameters(N, seed)
        evaluate = Evaluator(N, ell, f)
        begin = perf_counter()
        queries = [list(evaluate(c)) for c in selected]
        row.update(batch_seconds=perf_counter()-begin)
    row.update(seed=seed, queries=queries, P=evaluate.precision,
               setup_seconds=evaluate.setup_seconds, api_seconds=evaluate.times)
    return row


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--mode", choices=["sample", "scalar", "both"], default="sample")
    parser.add_argument("--N", type=int, choices=BASE, default=32)
    parser.add_argument("--ell", type=int, choices=range(5, 10), default=5)
    parser.add_argument("--rep", type=int, choices=range(4), nargs="+", default=[0])
    parser.add_argument("--all", action="store_true", help="all 120 batches, overriding filters")
    parser.add_argument("--save", type=Path, help="new .jsonl.gz with fresh records")
    parser.add_argument("--worker", nargs=4, help=argparse.SUPPRESS)
    args = parser.parse_args()
    if args.worker:
        mode, N, ell, rep = args.worker
        print(json.dumps(generate(mode, int(N), int(ell), int(rep))))
        return

    selected = [job for job in order() if args.all or (
        args.mode in ("both", job[0]) and (args.N, args.ell) == job[1:3] and job[3] in args.rep)]
    recorded = dict(zip(order(), read_batches(), strict=True))
    stream = gzip.open(args.save, "xt") if args.save else None
    try:
        for job in selected:
            command = [sys.executable, "-B", "-m", "reproduce.single.run", "--worker",
                       *map(str, job)]
            start = perf_counter()
            data = subprocess.check_output(command)
            wall = perf_counter() - start
            new = json.loads(data)
            new["wall_seconds"] = wall
            if stream:
                print(json.dumps(new, separators=(",", ":")), file=stream, flush=True)
            expected = recorded[job]
            for key in expected:
                if not key.endswith("_seconds"):
                    require(new[key] == expected[key], f"{job} mismatch in {key}")
            print(f"{job} matched {len(new['queries'])} evaluations in {wall:.3f} s",
                  flush=True)
            if "outputs" in new:
                print("outputs =", *map(hex, new["outputs"]), flush=True)
    finally:
        if stream:
            stream.close()


if __name__ == "__main__":
    main()
