"""Exact signed hyper-Kloosterman sums over binary fields.

Run `make -C ah_exact` once. Then Solver(2, 2).batch(0b111, [1, 2, 3])
yields 3, -1, -1. Bit i represents the coefficient of z**i.
"""
from functools import partial

__all__ = ["Solver"]
METHODS = ("full", "prefix")


def _check_matrix_size(N, r):
    """Bound both packed products at full order, including carries and scratch."""
    M = (N * r + 1) // 2 + r
    b = ((M + r - 1) // r) * r
    width = M + b + r * (b.bit_length() - 1)
    packed = 2 * (b + 1) * ((2 * width + (b + 1).bit_length() + 63) // 64)
    ring = 4 * (N + 1) * ((2 * M + (2 * N + 2).bit_length() + 63) // 64)
    if max(packed, ring) + 16 >= (1 << 31) - 1:
        raise OverflowError("packed product exceeds the GMP limb limit")
    if max(b * 3 * r * ((width + 7) // 8), M * r * ((M + 63) // 64) * 8) >= (1 << 63) - 1:
        raise OverflowError("matrix exceeds native address range")


class Solver:
    """Construct once for (N, r), then evaluate any number of (f, c) pairs.

    full solves the structured system at full order. prefix solves a shorter
    system when its precision bound allows. Pass check=True for extra
    identities and stats=callback for one dict per stage.
    """

    def __init__(self, N, r, *, method="full", check=False, stats=None):
        if type(N) is not int or type(r) is not int or min(N, r) < 1:
            raise ValueError("N and r must be positive integers")
        if method not in METHODS:
            raise ValueError(f"unknown method {method!r}")
        if min(N, r) > 1 and N * r >= 1 << 26:
            raise OverflowError("native index range exceeded")

        from ._native import query, structured

        info = {} if stats is not None else None
        if min(N, r) > 1:
            _check_matrix_size(N, r)
        data = structured.acquire(N, r, full=method == "full", check=check, stats=info)

        self._query = partial(query.evaluate, N, r, A=data, check=check)
        self._stats = stats
        if stats is not None:
            stats(dict(stage="construction", N=N, r=r, method=method, **info))

    def __call__(self, f, c):
        """Return Kl_r(c) for a degree-N irreducible f and nonzero residue c."""
        if self._stats is None:
            return self._query(f, c)
        info = {}
        value = self._query(f, c, stats=info)
        self._stats(dict(stage="query", parameter=hex(c), **info))
        return value

    def batch(self, f, parameters):
        """Stream signed integers in input order without retaining the batch."""
        for c in parameters:
            yield self(f, c)
