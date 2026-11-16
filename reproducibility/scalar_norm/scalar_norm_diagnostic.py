#!/usr/bin/env python3
"""Bounded exact diagnostic; see scalar_norm_protocol.json before execution."""
from __future__ import annotations

import hashlib
import itertools
import json
from pathlib import Path
import random
import time
import traceback


def convolution(a, b):
    out = [0] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            out[i + j] += x * y
    return out


def graeffe(h):
    degree = len(h) - 1
    product = convolution(h, [x * (-1) ** i for i, x in enumerate(h)])
    return [(-1) ** degree * product[2 * i] for i in range(degree + 1)]


def teich_lift(binary, width):
    h = binary[:]
    for j in range(1, width):
        modulus = 1 << (j + 1)
        h = [x % modulus for x in graeffe(h)]
    assert h[-1] == 1
    assert all((x - y) % (1 << width) == 0 for x, y in zip(graeffe(h), h))
    return h


def reduce_polynomial(a, h, modulus):
    degree = len(h) - 1
    a = a[:] + [0] * max(0, degree - len(a))
    for j in range(len(a) - 1, degree - 1, -1):
        coefficient = a[j] % modulus
        for i in range(degree):
            a[j - degree + i] -= coefficient * h[i]
    return [x % modulus for x in a[:degree]]


def multiply(a, b, h, modulus):
    return reduce_polynomial(convolution(a, b), h, modulus)


def frobenius(a, h, modulus):
    spread = [0] * (2 * len(a) - 1)
    spread[::2] = a
    return reduce_polynomial(spread, h, modulus)


def multiplication_matrix(alpha, h, modulus):
    """Columns via companion recurrence, without ring convolution."""
    degree = len(alpha)
    column = alpha[:]
    columns = []
    for _ in range(degree):
        columns.append(column)
        last = column[-1]
        column = [(-h[0] * last) % modulus] + [
            (column[i - 1] - h[i] * last) % modulus for i in range(1, degree)
        ]
    return [list(row) for row in zip(*columns)]


def bareiss(a):
    a = [row[:] for row in a]
    n = len(a)
    previous = 1
    for k in range(n - 1):
        pivot = a[k][k]
        assert pivot != 0
        for i in range(k + 1, n):
            for j in range(k + 1, n):
                numerator = a[i][j] * pivot - a[i][k] * a[k][j]
                assert numerator % previous == 0
                a[i][j] = numerator // previous
        for i in range(k + 1, n):
            a[i][k] = 0
        previous = pivot
    return a[-1][-1]


def transpose(a):
    return [list(row) for row in zip(*a)]


def matmul(a, b, modulus):
    return [[sum(x * y for x, y in zip(row, col)) % modulus
             for col in zip(*b)] for row in a]


def matvec(a, b, modulus):
    return [sum(x * y for x, y in zip(row, b)) % modulus for row in a]


def matsub(a, b, modulus):
    return [[(x - y) % modulus for x, y in zip(ar, br)] for ar, br in zip(a, b)]


def vectorsub(a, b, modulus):
    return [(x - y) % modulus for x, y in zip(a, b)]


def identity(n):
    return [[int(i == j) for j in range(n)] for i in range(n)]


def inverse(a, modulus):
    """Dense reference inversion using only odd pivots."""
    n = len(a)
    a = [row[:] + eye for row, eye in zip(a, identity(n))]
    for j in range(n):
        assert a[j][j] % 2 == 1
        unit_inverse = pow(a[j][j], -1, modulus)
        a[j] = [(x * unit_inverse) % modulus for x in a[j]]
        for i in range(n):
            if i != j:
                multiplier = a[i][j]
                a[i] = [(x - multiplier * y) % modulus for x, y in zip(a[i], a[j])]
    return [row[n:] for row in a]


def displacement(a, modulus):
    n = len(a)
    return [[((a[i - 1][j] if i else 0) - (a[i][j + 1] if j + 1 < n else 0)) % modulus
             for j in range(n)] for i in range(n)]


def outer_sum(g_columns, f_columns, modulus):
    n = len(g_columns[0])
    return [[sum(g[i] * f[j] for g, f in zip(g_columns, f_columns)) % modulus
             for j in range(n)] for i in range(n)]


def reconstruct(first, g_columns, f_columns, modulus):
    """Finite shift sum for C-Z C Z^T = c0 e0^T-G F^T Z^T."""
    n = len(first)
    h = [[(first[i] if j == 0 else 0) -
          sum(g[i] * (f[j - 1] if j else 0) for g, f in zip(g_columns, f_columns))
          for j in range(n)] for i in range(n)]
    return [[sum(h[i - k][j - k] for k in range(min(i, j) + 1)) % modulus
             for j in range(n)] for i in range(n)]


def audit_recursion(c, g, f, modulus, stats, depth=0):
    n = len(c)
    stats["nodes"] += 1
    stats["max_depth"] = max(stats["max_depth"], depth)
    stats["max_generator_width"] = max(stats["max_generator_width"], len(g))
    assert len(g) <= 2 + depth
    assert [[x % 2 for x in row] for row in c] == identity(n)
    assert displacement(c, modulus) == outer_sum(g, f, modulus)
    first = [row[0] for row in c]
    assert reconstruct(first, g, f, modulus) == c
    cinv = inverse(c, modulus)
    assert matmul(c, cinv, modulus) == identity(n)
    gi = [[(-x) % modulus for x in matvec(cinv, col, modulus)] for col in g]
    fi = [matvec(transpose(cinv), col, modulus) for col in f]
    assert displacement(cinv, modulus) == outer_sum(gi, fi, modulus)
    assert reconstruct([row[0] for row in cinv], gi, fi, modulus) == cinv
    if n == 1:
        assert c[0][0] % 2 == 1
        return c[0][0]
    k = n // 2
    a = [row[:k] for row in c[:k]]
    b = [row[k:] for row in c[:k]]
    lower = [row[:k] for row in c[k:]]
    d = [row[k:] for row in c[k:]]
    ainv = inverse(a, modulus)
    ea = matmul(lower, ainv, modulus)
    ainvb = matmul(ainv, b, modulus)
    schur = matsub(d, matmul(ea, b, modulus), modulus)
    ga = [col[:k] for col in g] + [[row[0] for row in b]]
    fa = [col[:k] for col in f] + [[int(i == k - 1) for i in range(k)]]
    gs = [vectorsub(col[k:], matvec(ea, col[:k], modulus), modulus) for col in g]
    fs = [vectorsub(col[k:], matvec(transpose(ainvb), col[:k], modulus), modulus) for col in f]
    gs.append([(-row[0]) % modulus for row in schur])
    fs.append(ainvb[-1][:])
    da = audit_recursion(a, ga, fa, modulus, stats, depth + 1)
    ds = audit_recursion(schur, gs, fs, modulus, stats, depth + 1)
    assert da * ds % modulus == bareiss(c) % modulus
    return da * ds % modulus


def cases(degree, width, rng):
    if width == 1:
        return [[0] * degree]
    if width == 2:
        return [list(row) for row in itertools.product(range(2), repeat=degree)]
    rows = [[0] * degree, [1] * degree]
    rows += [[int(i == j) for i in range(degree)] for j in range(degree)]
    rows += [[rng.randrange(1 << (width - 1)) for _ in range(degree)] for _ in range(12)]
    return [list(row) for row in dict.fromkeys(tuple(row) for row in rows)]


def main():
    directory = Path(__file__).resolve().parent
    protocol_path = directory / "scalar_norm_protocol.json"
    protocol = json.loads(protocol_path.read_text())
    started = time.monotonic()
    rng = random.Random(protocol["inputs"]["seed"])
    stats = {"nodes": 0, "max_depth": 0, "max_generator_width": 0}
    result = {
        "schema": "ah_scalar_norm_bounded_diagnostic.result.v1",
        "status": "RUNNING",
        "protocol_sha256": hashlib.sha256(protocol_path.read_bytes()).hexdigest(),
        "script_sha256": hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
        "cases": [],
        "identity_statistics": stats,
        "scope": protocol["question"],
        "excluded_claims": protocol["excluded_claims"],
    }
    current_case = None
    try:
        for binary in protocol["inputs"]["binary_moduli_low_first"]:
            degree = len(binary) - 1
            for width in protocol["inputs"]["e"]:
                modulus = 1 << width
                h = teich_lift(binary, width)
                for j in range(degree):
                    basis = [int(i == j) for i in range(degree)]
                    image = basis[:]
                    for _ in range(degree):
                        image = frobenius(image, h, modulus)
                    assert image == basis
                for u in cases(degree, width, rng):
                    assert time.monotonic() - started < protocol["budget"]["wall_seconds"]
                    alpha = [(2 * x + int(i == 0)) % modulus for i, x in enumerate(u)]
                    current_case = {"rho": degree, "e": width, "h": h, "alpha": alpha}
                    matrix = multiplication_matrix(alpha, h, modulus)
                    determinant = bareiss(matrix) % modulus
                    conjugate = alpha[:]
                    product = [1] + [0] * (degree - 1)
                    for _ in range(degree):
                        product = multiply(product, conjugate, h, modulus)
                        conjugate = frobenius(conjugate, h, modulus)
                    assert conjugate == alpha
                    assert product == [determinant] + [0] * (degree - 1)
                    v = h[:-1]
                    last_row = matrix[-1][:]
                    b = matvec(matrix, v, modulus)
                    assert b == multiply(alpha, v, h, modulus)
                    g = [v, [(-x) % modulus for x in b]]
                    f = [last_row, [0] * (degree - 1) + [1]]
                    reciprocal = [1]
                    for j in range(1, degree):
                        reciprocal.append(-sum(h[degree - i] * reciprocal[j - i]
                                               for i in range(1, j + 1)) % modulus)
                    tail = [0] * (degree - 1) + reciprocal
                    correlation = [sum(alpha[i] * tail[i + j] for i in range(degree)) % modulus
                                   for j in range(degree)]
                    assert last_row == correlation
                    structured_pivots = audit_recursion(matrix, g, f, modulus, stats)
                    assert structured_pivots == determinant
                    result["cases"].append({**current_case, "determinant_mod_2e": determinant,
                                            "frobenius_product": product, "status": "PASS"})
                print(f"rho={degree}, e={width}: completed", flush=True)
        result["status"] = "PASS"
    except Exception:
        result["status"] = "FAIL"
        result["failed_case"] = current_case
        result["traceback"] = traceback.format_exc()
    result["elapsed_seconds"] = time.monotonic() - started
    result["case_count"] = len(result["cases"])
    output = directory / "scalar_norm_diagnostic.json"
    output.write_text(json.dumps(result, indent=2) + "\n")
    print(json.dumps({key: result[key] for key in
                      ("status", "case_count", "elapsed_seconds", "identity_statistics")}), flush=True)
    if result["status"] != "PASS":
        print(result["traceback"], flush=True)
        raise SystemExit(1)


if __name__ == "__main__":
    main()
