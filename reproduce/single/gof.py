"""Two complete small-graph comparisons and Monte Carlo calibrations."""
import argparse
from collections import Counter
from fractions import Fraction
import gzip
from itertools import product
import json
from math import lcm
from pathlib import Path

import numpy as np
from ah_exact.walk import binary_product, determinant
from .sampler import Evaluator, Field, audit, require, sample

CASES = ((2, 5, 7), (4, 3, 19))
M, B = 8192, 9999
REFERENCE = Path(__file__).with_name("gof.json.gz")


def reference(field):
    """Integer arithmetic on E, independent of the FLINT norms and Solver."""
    N, ell, f, h = field.N, field.ell, field.f, field.coeff
    q, Q, r = field.q, field.Q, ell-1

    def mul(a, b):
        return binary_product(a, b, f)

    def extension(a, b):
        # Multiplication followed by reduction modulo h.
        coeff = [0]*(2*ell-1)
        for i in range(ell):
            for j in range(ell):
                coeff[i+j] ^= mul((a >> (N*i)) % q, (b >> (N*j)) % q)
        for k in range(2*ell-2, ell-1, -1):
            for j in range(ell):
                coeff[k-ell+j] ^= mul(coeff[k], h[j])
        return sum(c << (N*i) for i, c in enumerate(coeff[:ell]))

    def trace(x, bits, times):
        t = 0
        for _ in range(bits):
            t ^= x
            x = times(x, x)
        require(t in (0, 1), "invalid absolute trace")
        return t

    # Walsh characters use the bit dot product. Translate each vertex
    # to the corresponding Walsh index via the trace Gram matrix.
    bits = N*ell
    basis = [1 << i for i in range(bits)]
    mask = sum(trace(x, bits, extension) << i for i, x in enumerate(basis))
    columns = [sum(((extension(x, y) & mask).bit_count() % 2) << i
                   for i, x in enumerate(basis)) for y in basis]
    perm = [0]*Q
    for x in range(1, Q):
        low = x & -x
        perm[x] = perm[x ^ low] ^ columns[low.bit_length()-1]
    require(len(set(perm)) == Q, "singular trace pairing")
    norms = [determinant(x, h, N, f) for x in range(Q)]
    signs = [1-2*trace(c, N, mul) for c in range(q)]
    values = [signs[c] for c in norms]
    for step in basis:
        for start in range(0, Q, 2*step):
            for j in range(start, start+step):
                a, b = values[j], values[j+step]
                values[j], values[j+step] = a+b, a-b
    amplitudes = [values[j] for j in perm]
    weights = [a*a for a in amplitudes]
    require(sum(weights) == Q*Q, "Parseval check failed")

    # Direct definition, grouped by product, as an independent cross-check.
    direct = [0]*q
    for xs in product(range(1, q), repeat=r):
        c, s = 1, 0
        for x in xs:
            c, s = mul(c, x), s ^ x
        direct[c] += signs[s]
    for x, c in enumerate(norms):
        expected = (-1)**r*q*direct[c] if x else 1-(Q-1)//(q-1)
        require(amplitudes[x] == expected, "signed Fourier coefficient mismatch")
        require(field.norm(x) == c, "determinant and FLINT norms disagree")
    return weights, norms, direct


def calibrate(histogram, weights, norms, seed):
    Q = len(weights)
    p = np.array(weights, dtype=np.float64)/(Q*Q)
    require(sum(histogram) == M and p.sum() == 1.0, "bad totals")
    unique = sorted(set(weights) - {0})
    L = lcm(*unique)
    groups = [(np.flatnonzero(np.asarray(weights) == w), L//w) for w in unique]
    zero = p == 0

    def score(counts):
        require(not counts[zero].any(), "structural-zero observation")
        # Each partial sum is at most M**2. Only the weights need big integers.
        return sum(int(np.sum(counts[ix]**2, dtype=np.int64))*factor
                   for ix, factor in groups)

    observed = score(np.array(histogram, dtype=np.int64))
    pearson = Fraction(Q*Q*observed, M*L) - M
    rng = np.random.Generator(np.random.PCG64(seed))
    scores = [score(rng.multinomial(M, p)) for _ in range(B)]
    tail = sum(v >= observed for v in scores)

    # Sensitivity control. Move every count to the first label of the same norm.
    first = {}
    control = np.zeros(Q, dtype=np.int64)
    for x, n in enumerate(histogram):
        control[first.setdefault(norms[x], x)] += n
    control_score = score(control)
    control_p = (1 + sum(s >= control_score for s in scores))/(B+1)
    require(control_p <= .01, "failed to detect within-norm collapse")
    return dict(null_seed=seed, null_scores=scores, null_ge=tail,
                score=observed, score_common_denominator=L,
                Pearson_exact_numerator=pearson.numerator,
                Pearson_exact_denominator=pearson.denominator,
                Pearson_X2=float(pearson), raw_p=(1+tail)/(B+1),
                control_p=control_p, control_score=control_score)


def generate(N, ell, f):
    field = Field(N, ell, f)
    weights, norms, direct = reference(field)
    evaluate = Evaluator(N, ell, f)
    checked = Evaluator(N, ell, f, check=True)
    for c in range(1, field.q):
        value = evaluate(c)
        require(value == checked(c) and value[1] == direct[c],
                "direct sum check failed")

    seed = 0xC5261029 + 1000*N + ell
    run = sample(field, evaluate, seed, M, 500000)
    del run["loop_seconds"]
    run["audit"] = audit(field, run["proposals"])
    for x, c, k, _, _ in run["proposals"]:
        require(norms[x] == c and direct[c] == k, "wrong proposal norm or sum")
    counts = Counter(run["outputs"])
    histogram = [counts[x] for x in range(field.Q)]
    stats = calibrate(histogram, weights, norms, 0xC7261029 + 1000*N + ell)
    return dict(N=N, ell=ell, f=f, h=field.coeff, field_seed=field.seed,
                sampling_seed=seed, P=evaluate.precision, weights=weights,
                histogram=histogram, **run, **stats)


def holm(rows):
    adjusted = 0
    for i, row in enumerate(sorted(rows, key=lambda r: r["raw_p"])):
        adjusted = min(1, max(adjusted, (len(rows)-i)*row["raw_p"]))
        row["holm_p"] = adjusted


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--save", type=Path, help="also write new records to a new .json.gz file")
    args = parser.parse_args()
    rows = [generate(*case) for case in CASES]
    holm(rows)
    for row in rows:
        print(f'N={row["N"]} ell={row["ell"]} outputs={len(row["outputs"])} '
              f'calls={sum(row["calls"])} Pearson={row["Pearson_X2"]:.8f} '
              f'tail={row["null_ge"]}/{B} p={row["raw_p"]:.4f} Holm={row["holm_p"]:.4f}',
              flush=True)
    if args.save:
        with gzip.open(args.save, "xt") as stream:
            json.dump(rows, stream, separators=(",", ":"))
    with gzip.open(REFERENCE, "rt") as stream:
        require(rows == json.load(stream), "records differ from the supplied run")
    print("All proposals, outputs, weights, histograms and null scores agree.")


if __name__ == "__main__":
    main()
