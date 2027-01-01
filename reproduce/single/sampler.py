"""Rejection sampler for the single-field experiments. Initial vertex v = 0."""
import random
from time import perf_counter

from ah_exact import Solver


def require(test, message):
    if not test:
        raise ValueError(message)


class Field:
    """K = F2[z]/f and E = K[t]/h. Store the constant coefficient first."""

    def __init__(self, N, ell, f):
        import flint

        self.N, self.ell, self.f = N, ell, f
        self.q, self.Q = 1 << N, 1 << (N * ell)
        modulus = flint.fmpz_mod_poly_ctx(2)([(f >> j) & 1 for j in range(N+1)])
        require(modulus.is_irreducible(), "reducible base modulus")
        self.base = flint.fq_default_ctx(modulus=modulus, var="z")
        self.polys = flint.fq_default_poly_ctx(self.base)
        self.seed = 0xF120261029 + 1000*N + ell
        rng = random.Random(self.seed)
        for _ in range(128):
            coeff = [rng.getrandbits(N) for _ in range(ell)] + [1]
            if coeff[0] == 0:
                continue
            h = self.polys([self.element(c) for c in coeff])
            if h.is_irreducible():
                self.h, self.coeff = h, coeff
                self.tq = self.polys.gen().pow_mod(self.q, h)
                break
        else:
            raise RuntimeError("tower construction exhausted 128 candidates")

    def element(self, c):
        import flint
        return flint.fq_default([(c >> j) & 1 for j in range(self.N)], self.base)

    def unpack(self, x):
        return [(x >> (i*self.N)) & (self.q-1) for i in range(self.ell)]

    def norm(self, x):
        """Multiply the q-Frobenius conjugates, using substitution t -> t^q."""
        a = self.polys([self.element(c) for c in self.unpack(x)])
        product = self.polys.one()
        for j in range(self.ell):
            product = product.mul_mod(a, self.h)
            if j + 1 < self.ell:
                a = a.compose_mod(self.tq, self.h)
        require(product.degree() <= 0 and product.is_zero() == (x == 0), "bad norm")
        if x == 0:
            return 0
        return sum(int(b) << j for j, b in enumerate(product[0].to_list()))


class Evaluator:
    """One full construction. Each invocation returns (c, Kl_r(c), rho)."""

    def __init__(self, N, ell, f, check=False):
        self.f = f
        self.events = []
        begin = perf_counter()
        self.solve = Solver(N, ell-1, method="full", check=check, stats=self.events.append)
        self.setup_seconds = perf_counter() - begin
        info = self.events.pop()
        require(info["full_order"] and info["check"] == check, "wrong construction")
        self.precision = info["P"]
        self.times = []

    def __call__(self, c):
        begin = perf_counter()
        k = self.solve(self.f, c)
        self.times.append(perf_counter() - begin)
        info = self.events.pop()
        require(info["parameter"] == hex(c), "wrong query")
        return c, k, info["rho"]


def sample(field, evaluate, seed, count, cap, trace=None):
    """Every proposal, including a rejected one, makes a fresh evaluator call."""
    rng = random.Random(seed)
    Q, q, r = field.Q, field.q, field.ell - 1
    atom = ((Q-1)//(q-1) - 1)**2
    bound = r*r * q**(r-1)
    draws = discarded = 0

    def below(limit, purpose):
        nonlocal draws, discarded
        draws += 1
        bits = (limit-1).bit_length()
        while True:
            value = rng.getrandbits(bits)
            if trace is not None:
                trace(i, purpose, limit, value)
            if value < limit:
                return value
            discarded += 1

    outputs, calls, proposals = [], [], []
    begin = perf_counter()
    for i in range(count):
        start = len(proposals)
        if below(Q*Q, "atom") < atom:
            x = 0
        else:
            while True:
                if len(proposals) >= cap:
                    raise RuntimeError("proposal limit reached")
                x = 1 + below(Q-1, "position")
                c, k, rho = evaluate(field.norm(x))
                require(k*k <= bound, "rejection envelope violated")
                accepted = below(bound, "accept") < k*k
                proposals.append([x, c, k, rho, accepted])
                if accepted:
                    break
        outputs.append(x)
        calls.append(len(proposals) - start)
    return dict(outputs=outputs, calls=calls, proposals=proposals, draws=draws,
                discarded=discarded, loop_seconds=perf_counter() - begin)


def audit(field, proposals):
    """A separate checked construction recomputes the first and last queries."""
    checked = Evaluator(field.N, field.ell, field.f, check=True)
    endpoints = [proposals[0], proposals[-1]]
    rows = [list(checked(row[1])) for row in endpoints]
    require(rows == [row[1:4] for row in endpoints], "endpoint audit failed")
    return rows
