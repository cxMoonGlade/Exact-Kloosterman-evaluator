"""Check Section VII-B from archived integers or regenerate selected results."""

import argparse
from collections import defaultdict
from functools import cache
import random
import subprocess

from .cases import RANKS, cases, degree, field, inputs, require, rows

WHT = (8, 12, 16, 20, 22, 24)
LARGE = (32, 48, 64)
# Degrees for the Newton interpolation include 1, 2, ..., 8 and 2, 4, ..., 16.
MODULI = {1: 3, 2: 7, 3: 13, 4: 31, 5: 61, 6: 91, 7: 185, 8: 283, 10: 1673,
          12: 4105, 14: 25187, 16: 69643, 20: 1464465, 22: 4393537, 24: 16777243,
          32: 4294967437, 48: 411704162267227, 64: 18446744073709551643}


def selected(n, curve):
    q = 1 << n
    rng = random.Random((0xE1261029 if curve else 0xA120261029) + n)
    cs = [1, 2] if curve else [1, 2, 3, q-1]
    while len(cs) < 16:
        a = rng.randrange(1, q)
        if a not in cs:
            cs.append(a)
    return cs


@cache
def root(n):
    f = MODULI[n]
    for a in range(2, 1 << n):
        z = field.field_pow(a, ((1 << n) - 1) // 3, n, f)
        if z != 1:
            require(field.field_mul(z, z, n, f) == z ^ 1, (n, z))
            return z
    raise ValueError('Missing degree-two element')


def expected_groups():
    for n in WHT[:-1]:
        cs = list(range(1, 256)) if n == 8 else selected(n, False)
        for r in ((5, 6, 7) if n == 8 else range(4, 9)):
            yield (n, r), ('wht', cs)
    for r in RANKS:
        yield (24, r), ('wht24', inputs(24)[1])
    for n in LARGE:
        for r in (2, 3):
            yield (n, r), ('elliptic', selected(n, True))
        for r in range(4, 9):
            yield (n, r), ('Newton', [1, root(n), root(n) ^ 1])


def wht(n, r, cs):
    from core.rank_cost_optimized_20260930.code.fwht import run
    return run(n, r, MODULI[n], cs)['outputs']


@cache
def newton(r, rho):
    """Use the first r signed traces to predict each of the three larger fields."""
    sign = (-1)**(r-1)
    traces, coeff = [r], [1]
    for k in range(1, r+1):
        m = k * rho
        v = wht(m, r, [1] if rho == 1 else [root(m)])[0]
        traces.append(sign * v)
        value = -sum(coeff[k-j] * traces[j] for j in range(1, k+1))
        require(value % k == 0, ('Newton coefficient', r, rho, k))
        coeff.append(value // k)
    for k in range(r+1, max(LARGE)//rho+1):
        traces.append(-sum(coeff[j] * traces[k-j] for j in range(1, r+1)))
    return {n: sign * traces[n//rho] for n in LARGE}


def point_counts(program, n, cs):
    """Submit the supplied field and polynomial-basis parameters to PARI/GP."""
    def polynomial(a, var):
        return '+'.join(f'{var}^{j}' for j in range(a.bit_length()) if a >> j & 1)
    f = MODULI[n]
    script = ['default(recover,0);', 'default(nbthreads,1);', 'setrand(1);',
              f"z=ffgen(Mod(1,2)*({polynomial(f, 'x')}),'z);",
              f'if(sum(j=0,{n},lift(polcoef(z.mod,j))*2^j)!={f},error("modulus"));',
              'u=z^0;']
    for c in cs:
        script.extend([f"a=u*({polynomial(c, 'z')});",
                       f'if(sum(j=0,{n-1},lift(polcoef(a.pol,j))*2^j)!={c},error("label"));',
                       f'print("{c} ",ellcard(ellinit([u,0*u,0*u,0*u,a*a])));'])
    result = subprocess.run([program, '-q', '-f'], input='\n'.join(script)+'\n',
                            text=True, capture_output=True, check=True)
    require(not result.stderr.strip(), result.stderr)
    pairs = [tuple(map(int, line.split())) for line in result.stdout.splitlines()]
    require([c for c, value in pairs] == cs, 'PARI/GP point-count labels')
    return dict(pairs)


def flint_references(refs):
    """Recompute the independently tabulated Table I answers using integer polynomials."""
    from flint import fmpz_poly

    def multiply(a, b, f):
        v = 0
        while b:
            if b & 1:
                v ^= a
            b >>= 1
            a <<= 1
            if a.bit_length() == f.bit_length():
                a ^= f
        return v

    for n in range(12, 17):
        f, cs = inputs(n)
        m = (1 << n) - 1
        for g in range(2, m+1):
            powers = [1]
            while len(powers) <= m:
                a = multiply(powers[-1], g, f)
                if a == 1:
                    break
                powers.append(a)
            if len(powers) == m:
                break
        require(len(set(powers)) == len(powers) == m and a == 1, (n, g))
        indices = [powers.index(c) for c in cs]
        mask = 0
        for j in range(n):
            x, t = 1 << j, 0
            for _ in range(n):
                t ^= x
                x = multiply(x, x, f)
            require(t in (0, 1), (n, j))
            mask |= t << j
        modulus = fmpz_poly([-1] + [0]*(m-1) + [1])
        p = {1: fmpz_poly([1 - 2*((v & mask).bit_count() % 2) for v in powers])}
        for r, b, c in [(2,1,1), (4,2,2), (6,4,2), (8,4,4), (12,6,6), (16,8,8)]:
            p[r] = (p[b] * p[c]) % modulus
            if r >= 4:
                require([int(p[r][i]) for i in indices] == refs[n, r], ('FLINT', n, r))
    print('FLINT matched all 100 Table I reference integers.')


def verify(refs, *, ah=False, wht_through=0, gp=None, item=None, flint=False):
    groups = defaultdict(dict)
    expected = dict(expected_groups())
    cards = {}
    for n in WHT + LARGE:
        require(field.irreducible(n, MODULI[n]), n)
    for row in rows('validation.csv'):
        n, r, f, c, rho, got, ref = (int(row[k]) for k in
                                    ('N', 'r', 'f', 'c', 'rho', 'result', 'reference'))
        key = n, r, c
        method, cs = expected[n, r]
        require(f == MODULI[n] and row['method'] == method and got == ref, key)
        require(c in cs and c not in groups[n, r] and degree(c, n, f) == rho, key)
        if method == 'elliptic':
            count = int(row['cardinality'])
            require(cards.setdefault((n, c), count) == count, key)
            k2 = count - (1 << n) - 1
            require(ref == (k2 if r == 2 else k2*k2 - (1 << n)), key)
        else:
            require(not row['cardinality'], key)
        if method == 'Newton':
            require(rho in (1, 2) and ref == newton(r, rho)[n], key)
        if method == 'wht24':
            require(inputs(n)[0] == f and refs[n, r][cs.index(c)] == ref, key)
        groups[n, r][c] = ref
    require(set(groups) == set(expected), 'Validation coverage')
    for key, (_, cs) in expected.items():
        require(set(groups[key]) == set(cs), key)
    print('VII-B  1,105 WHT, 96 from 48 stored point counts, 45 regenerated Newton predictions.')

    if flint:
        flint_references(refs)
    if gp:
        for n in LARGE:
            counts = point_counts(gp, n, selected(n, True))
            require(all(cards[n, c] == y for c, y in counts.items()), ('PARI/GP', n))
            print(f'PARI/GP recomputed {len(counts)} point counts at N={n}.', flush=True)
    if wht_through:
        for (n, r), values in groups.items():
            if n in WHT and n <= wht_through:
                require(wht(n, r, list(values)) == list(values.values()), ('WHT', n, r))
                print(f'WHT matched N={n}, r={r}.', flush=True)
    if ah or item:
        from ah_exact import Solver
        if item:
            n, r, c = item
            require((n, r) in groups and c in groups[n, r], 'No such validation item')
            groups = {(n, r): {c: groups[n, r][c]}}
        count = 0
        for (n, r), values in groups.items():
            solve = Solver(n, r, method='full')
            for c, ref in values.items():
                got = solve(MODULI[n], c)
                require(got == ref, ('AH', n, r, c, got, ref))
                count += 1
                if item:
                    print(f'N={n} r={r} f={MODULI[n]} c={c} Kl={got}')
        print(f'AH recomputed and matched {count} integers.')


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    group = parser.add_mutually_exclusive_group()
    group.add_argument('--ah', action='store_true', help='Recompute all 1,246 evaluations')
    group.add_argument('--item', nargs=3, type=int, metavar=('N', 'r', 'c'))
    parser.add_argument('--flint', action='store_true', help='Recompute the Table I references')
    parser.add_argument('--gp', metavar='PROGRAM', help='Recompute all 48 point counts')
    parser.add_argument('--wht-through', type=int, choices=WHT, default=0,
                        help='Rebuild the validation tables up to this degree')
    verify(cases(), **vars(parser.parse_args()))
