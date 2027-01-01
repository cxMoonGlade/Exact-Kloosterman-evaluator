"""Generate and check the binary field and the small example."""
import itertools


_SPREAD = [sum(((i >> k) & 1) << (2 * k) for k in range(8)).to_bytes(2, "little")
           for i in range(256)]


def gf2_square(x):
    data = x.to_bytes((x.bit_length() + 7) // 8 or 1, "little")
    return int.from_bytes(b"".join(_SPREAD[b] for b in data), "little")


def gf2_mod(a, b):
    n = b.bit_length()
    while a.bit_length() >= n:
        a ^= b << (a.bit_length() - n)
    return a


def gf2_gcd(a, b):
    while b:
        a, b = b, gf2_mod(a, b)
    return a


def square_mod(x, f):
    return gf2_mod(gf2_square(x), f)


def prime_divisors(n):
    out, p = [], 2
    while p * p <= n:
        if n % p == 0:
            out.append(p)
            while n % p == 0:
                n //= p
        p += 1
    return out + ([n] if n > 1 else [])


def rabin(f, N):
    """Rabin's test: x^(2^N) = x mod f, and gcd(x^(2^(N/p)) + x, f) = 1 for primes p | N."""
    stops = {N // p: p for p in prime_divisors(N)}
    y, gcds = 2, {}
    for i in range(1, N + 1):
        y = square_mod(y, f)
        if i in stops:
            gcds[str(i)] = gf2_gcd(f, y ^ 2)
    return dict(frobenius_returns_x=(y == 2), gcd_at=gcds,
                irreducible=(y == 2 and all(v == 1 for v in gcds.values())))


def no_small_factor(f, depth=12):
    """False if f has an irreducible factor of degree at most depth."""
    y = 2
    for _ in range(depth):
        y = square_mod(y, f)
        if gf2_gcd(f, y ^ 2) != 1:
            return False
    return True


def smallest_f(N, flint):
    ctx = flint.fmpz_mod_poly_ctx(2)
    t, screened, tested = 1, 0, 0
    while True:
        t += 2
        if bin(t).count("1") % 2:          # x^N + t must have an odd number of terms
            continue
        f = (1 << N) | t
        screened += 1
        if N > 16 and not no_small_factor(f):
            continue
        tested += 1
        if ctx([(f >> i) & 1 for i in range(N + 1)]).is_irreducible():
            return f, screened, tested


def trace_bit(a, f, N):
    y, s = a, 0
    for _ in range(N):
        s ^= y
        y = square_mod(y, f)
    if s not in (0, 1) or y != a:
        raise ArithmeticError("trace is not in F_2")
    return s


def degree_over_f2(a, f, N):
    y = a
    for k in range(1, N + 1):
        y = square_mod(y, f)
        if y == a:
            return k
    raise ArithmeticError("element is not fixed by the N-th Frobenius power")


def enumerate_sum(r, c, f, N, product):
    """Kl_r(c) term by term, for small fields."""
    q = 1 << N
    inverse = {x: next(y for y in range(1, q) if product(x, y, f) == 1) for x in range(1, q)}
    trace = {x: trace_bit(x, f, N) for x in range(q)}
    total = 0
    for xs in itertools.product(range(1, q), repeat=r - 1):
        p, s = 1, 0
        for x in xs:
            p, s = product(p, x, f), s ^ x
        total += -1 if trace[s ^ product(c, inverse[p], f)] else 1
    return total
