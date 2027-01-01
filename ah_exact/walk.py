"""Exact half-period walk in supplied field coordinates, including both rejection loops."""

from __future__ import annotations

from collections import Counter
from math import prod
from functools import partial
import random
from time import perf_counter_ns as now

import flint

from . import Solver


def require(value, message):
    if not value:
        raise ArithmeticError(message)


class Tape:
    """Use system randomness by default. Fixed seeds reproduce diagnostic streams."""

    def __init__(self, seed=None, trace=None):
        self.rng = random.SystemRandom() if seed is None else random.Random(seed)
        self.trace = trace
        self.bits = self.elapsed = 0

    def below(self, n):
        start = now()
        require(n > 0, "empty choice")
        width = (n-1).bit_length()
        while True:
            x = self.rng.getrandbits(width)
            self.bits += width
            if self.trace is not None:
                self.trace.append([n, x])
            if x < n:
                self.elapsed += now()-start
                return x

    def coin(self, numerator, denominator):
        require(0 <= numerator <= denominator, "invalid probability")
        return self.below(denominator) < numerator


def binary_product(x, y, f):
    """Carryless multiplication for the independent determinant checks."""
    v, q = 0, 1 << (f.bit_length()-1)
    while y:
        if y & 1:
            v ^= x
        x <<= 1
        if x & q:
            x ^= f
        y >>= 1
    return v


def determinant(h, g, N, f):
    """Construct the multiplication matrix column by column over F_2[z]/f."""
    d, q = len(g)-1, 1 << N
    column = [(h >> (N*j)) % q for j in range(d)]
    columns = []
    for _ in range(d):
        columns.append(column)
        top = column[-1]
        column = [a ^ binary_product(top, b, f) for a, b in zip([0]+column[:-1], g)]
    answer = 1
    for j in range(d):
        pivot = next((k for k in range(j, d) if columns[k][j]), None)
        if pivot is None:
            return 0
        columns[j], columns[pivot] = columns[pivot], columns[j]
        v = columns[j][j]
        answer = binary_product(answer, v, f)
        if j+1 == d:
            break
        inverse = 1
        for digit in bin(q-2)[2:]:
            inverse = binary_product(inverse, inverse, f)
            if digit == "1":
                inverse = binary_product(inverse, v, f)
        require(binary_product(inverse, v, f) == 1, "bad pivot inverse")
        for k in range(j+1, d):
            scale = binary_product(columns[k][j], inverse, f)
            for i in range(j+1, d):
                columns[k][i] ^= binary_product(columns[j][i], scale, f)
    return answer


class Fields:
    """Pack the first factor and each constant coefficient in the low bits."""

    def __init__(self, N, f, factors, delta):
        if (type(N) is not int or N < 1 or type(f) is not int or f < 0
                or f.bit_length() != N+1 or type(delta) is not int or not 0 < delta < 1 << N):
            raise ValueError("expected degree-N binary f and a nonzero base-field target")
        self.N, self.f, self.delta = N, f, delta
        self.q = 1 << N
        self.factors = tuple(tuple(g) for g in factors)
        self.degrees = tuple(len(g)-1 for g in self.factors)
        self.ell = sum(self.degrees)
        if self.ell < 2 or min(self.degrees) < 1:
            raise ValueError("positive factor degrees of total at least two required")
        modulus = flint.fmpz_mod_poly_ctx(2)([(f >> i) & 1 for i in range(N+1)])
        if not modulus.is_irreducible():
            raise ValueError("reducible f")
        self.F = flint.fq_default_ctx(modulus=modulus)
        self.poly = flint.fq_default_poly_ctx(self.F)
        self.inverse = self.base(delta).inverse()
        self.gs = []
        for g in self.factors:
            if g[-1] != 1 or any(type(v) is not int or not 0 <= v < self.q for v in g):
                raise ValueError("invalid field factor")
            poly = self.poly([self.base(v) for v in g])
            if not poly.is_irreducible():
                raise ValueError("reducible field factor")
            self.gs.append(poly)
        self.orders = tuple(1 << (N*d) for d in self.degrees)
        self.Q = 1 << (N*self.ell)

    def base(self, v):
        return flint.fq_default([(v >> i) & 1 for i in range(self.N)], self.F)

    @staticmethod
    def bits(v):
        return sum(int(b) << i for i, b in enumerate(v.to_list()))

    def unpack(self, value):
        if type(value) is not int or not 0 <= value < self.Q:
            raise ValueError("vertex outside the field product")
        result = []
        for order in self.orders:
            result.append(value % order)
            value //= order
        return tuple(result)

    def pack(self, parts):
        value = 0
        for v, order in zip(reversed(parts), reversed(self.orders), strict=True):
            if type(v) is not int or not 0 <= v < order:
                raise ValueError("coordinate outside field factor")
            value = value*order + v
        return value

    def norm(self, parts):
        result = self.F.one()
        for v, d, g in zip(parts, self.degrees, self.gs, strict=True):
            if not v:
                return 0
            # Res(g,h) = lc(h)^(deg(g)-deg(g mod h)) Res(h,g mod h) in characteristic two.
            h = self.poly([self.base((v >> (self.N*i)) % self.q) for i in range(d)])
            while h.degree() > 0:
                rem = g % h
                require(not rem.is_zero(), "unexpected common factor")
                result *= h.leading_coefficient() ** (g.degree()-rem.degree())
                g, h = h, rem
            result *= h[0] ** g.degree()
        return self.bits(result)

    def reference(self, parts):
        value = 1
        for h, g in zip(parts, self.factors, strict=True):
            value = binary_product(value, determinant(h, g, self.N, self.f), self.f)
        return value


class Walk:
    """A single setup for fixed field factors and target. No past or future parameter cache."""

    def __init__(self, N, f, factors, delta=1, *, trace=None):
        t = now()
        self.time = Counter()
        self.count = Counter()
        self.trace = trace
        self.field = F = Fields(N, f, factors, delta)
        self.q, self.Q, self.r = F.q, F.Q, F.ell-1
        s, m = N*min(F.degrees), len(F.degrees)
        self.op = "V" if m == 1 or s > F.ell else ("R" if s < F.ell else "RV")
        self.active = [d*N == s for d in F.degrees]
        self.epsilon, self.sign = (-1)**sum(self.active), (-1)**(F.ell-m)
        self.w = tuple(u-1 for u in F.orders)
        self.suffix = [(1, 1)]
        for order in reversed(F.orders):
            a, b = self.suffix[-1]
            self.suffix.append((a*order, b*(order-1)))
        self.suffix.reverse()
        q, Q, D = F.q, F.Q, self.suffix[0][1]
        self.weights = [((q-1)*Q-q*D)**2, q*q*D*(Q-1-D), q*q*D*(1+(q-2)*q**self.r)]
        require(sum(self.weights) == ((q-1)*Q)**2 and min(self.weights) >= 0, "walk weights")
        if m == 1:
            self.weights = [w//(q-1)**2 for w in self.weights]
        self.envelope = self.r**2 * q**(self.r-1)
        self.direct = N == 1 or self.r == 1
        self.time["field_setup"] = now()-t
        if self.op != "R" and not self.direct:
            self._acquire()

    def _acquire(self):
        t = now()
        solve = Solver(self.field.N, self.r, method="full")
        self._query = partial(solve, self.field.f)
        self.time["acquire"] = now() - t

    def _emit(self, *values):
        if self.trace is not None:
            self.trace.append(list(values))

    def _entry_v(self, parts):
        F, q = self.field, self.q
        zeros = [i for i, v in enumerate(parts) if not v]
        if zeros:
            wz = prod(self.w[i] for i in zeros)
            C = (self.Q if len(zeros) == len(parts) else 0)
            C -= (-1)**(len(parts)-len(zeros))*q*wz//(q-1)
            return C, 0, None
        t = now()
        norm = F.norm(parts)
        a = F.bits(F.base(norm)*F.inverse)
        self.time["norm_and_parameter"] += now()-t
        self.count["norm"] += 1
        require(a != 0, "zero unit norm")
        t = now()
        if self.direct:
            K = (-1)**self.r if F.N == 1 else (-1)**int(F.base(a).trace())
            self.time["direct"] += now()-t
        else:
            K = self._query(a)
            self.time["query"] += now()-t
            self.count["query"] += 1
        require(K*K <= self.envelope, "Kloosterman envelope")
        C = self.sign*q*K
        self._emit("unit", F.pack(parts), norm, a, K, C)
        return C, norm, K

    def _reflection(self, parts):
        return prod((2-size*(not v) if on else size*(not v))
                    for on, v, size in zip(self.active, parts, self.field.orders, strict=True))

    def amplitude(self, u, v=0):
        """Return the exact signed numerator and the unreduced denominator Q."""
        F = self.field
        F.unpack(u)
        F.unpack(v)
        h = u ^ v
        parts = F.unpack(h)
        if self.op == "R":
            return self._reflection(parts), self.Q
        C = self._entry_v(parts)[0]
        if self.op == "V":
            return C, self.Q
        return self._reflection(parts) + self.epsilon*(C-self.Q*(h == 0)), self.Q

    def _partial(self, tape):
        has_zero = has_nonzero = False
        mask = []
        for w, (Q, D) in zip(self.w, self.suffix[1:], strict=True):
            keep = Q-int(not has_zero)
            drop = w*(Q-D*int(not has_nonzero))
            zero = tape.below(keep+drop) >= keep
            has_zero |= zero
            has_nonzero |= not zero
            mask.append(zero)
        require(has_zero and has_nonzero, "wrong proper subset")
        return tuple(0 if zero else 1+tape.below(w) for w, zero in zip(self.w, mask, strict=True))

    def _draw_r(self, tape):
        return tuple(0 if not on or tape.coin((size-2)**2, size*size)
                     else 1+tape.below(size-1)
                     for size, on in zip(self.field.orders, self.active, strict=True))

    def _draw_v(self, tape):
        zero, partial, units = self.weights
        draw = tape.below(zero+partial+units)
        if draw < zero+partial:
            parts = (0,)*len(self.w) if draw < zero else self._partial(tape)
            self.count["zero" if draw < zero else "proper"] += 1
            return parts, self._entry_v(parts)
        while True:
            parts = tuple(1+tape.below(w) for w in self.w)
            row = self._entry_v(parts)
            K = row[2]
            keep = self.direct or tape.coin(K*K, self.envelope)
            self.count["unit_proposals"] += 1
            self.count["unit_rejections"] += int(not keep)
            self._emit("inner", K*K, 1 if self.direct else self.envelope, keep)
            if keep:
                return parts, row

    def sample(self, v=0, *, tape=None, verify=True):
        """Return the vertex and signed amplitude. Reuse a Tape to continue a seeded stream."""
        F = self.field
        F.unpack(v)
        tape = tape if tape is not None else Tape()
        if self.op == "R":
            h = self._draw_r(tape)
            M, norm = self._reflection(h), None
        elif self.op == "V":
            h, (M, norm, _) = self._draw_v(tape)
        else:
            while True:
                choice = tape.below(3)
                if choice == 1:
                    h, (C, norm, _) = self._draw_v(tape)
                else:
                    h = self._draw_r(tape) if choice == 0 else (0,)*len(self.w)
                    C, norm, _ = self._entry_v(h)
                R, I = self._reflection(h), self.Q*(not any(h))
                M = R+self.epsilon*(C-I)
                den = 3*(R*R+C*C+I*I)
                keep = tape.coin(M*M, den)
                self.count["outer_proposals"] += 1
                self.count["outer_rejections"] += int(not keep)
                self._emit("outer", choice, F.pack(h), R, C, I, M, den, keep)
                if keep:
                    break
        if verify and norm is not None:
            t = now()
            require(F.reference(h) == norm, "output norm disagrees with determinant")
            self.time["verify_output"] += now()-t
            self.count["verified"] += 1
        t = now()
        u = F.pack(h) ^ v
        require(F.unpack(u ^ v) == h and M != 0, "bad returned vertex")
        self._emit("return", u, M, self.Q)
        self.time["output"] += now()-t
        self.count["outputs"] += 1
        return u, M, self.Q
