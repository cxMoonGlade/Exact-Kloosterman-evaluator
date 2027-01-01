"""Recover the four-query inputs and pairing order independently of the timing rows."""

import csv
from functools import cache
from hashlib import sha256
from pathlib import Path

from core.rank_cost_optimized_20260930.reference.code import convolution as field
from .plot import DEGREES, RANKS

HERE = Path(__file__).resolve().parent
PAIRED = range(12, 17)
FIXED = {4: 19, 6: 67, 8: 283, 16: 69643, 32: 4294967437, 64: 18446744073709551643}


def require(condition, detail):
    if not condition:
        raise ValueError(str(detail))


def rows(path):
    with (HERE / path).open(encoding='ascii', newline='') as stream:
        yield from csv.DictReader(stream)


def four(row, key):
    return [int(row[f'{key}{i}']) for i in range(4)]


def degree(a, n, f):
    require(0 < a < 1 << n, (n, f, a))
    x = a
    for d in range(1, n + 1):
        x = field.field_mul(x, x, n, f)
        if x == a:
            return d
    raise ValueError('Incomplete Frobenius orbit')


@cache
def inputs(n):
    q = 1 << n
    f = FIXED.get(n) or next(v for v in range(q+1, 2*q, 2) if field.irreducible(n, v))
    require(field.irreducible(n, f), (n, f))
    cs = [1, 2]
    for slot in (2, 3):
        for counter in range(65536):
            key = f'QCB-grid-12x12-20261004|{n}|{slot}|{counter}'
            a = int.from_bytes(sha256(key.encode()).digest(), 'big') % q
            if a and a not in cs and degree(a, n, f) == n:
                cs.append(a)
                break
    require([degree(c, n, f) for c in cs] == [1, n, n, n], (n, cs))
    return f, cs


def cases():
    expected = {(n, r) for n in set(DEGREES).union(PAIRED) for r in RANKS}
    refs = {}
    for line in rows('cases.csv'):
        key = n, r = int(line['N']), int(line['r'])
        require(key in expected and key not in refs, key)
        require((int(line['f']), four(line, 'c')) == inputs(n), key)
        refs[key] = four(line, 'ref')
    require(set(refs) == expected, 'Missing timing inputs')
    return refs


def schedule():
    for rep in range(10):
        def order(cell):
            n, r = cell
            return sha256(f'serial-v1|{rep}|{n}|{r}'.encode()).digest()
        for n, r in sorted(((n, r) for n in PAIRED for r in RANKS), key=order):
            pair = ('AH', 'WHT') if (rep+n+r//2) % 2 == 0 else ('WHT', 'AH')
            for method in pair:
                yield rep, n, r, method
