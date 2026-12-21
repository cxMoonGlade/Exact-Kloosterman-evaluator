"""Binary arithmetic for a single exact AH query.

Bit i denotes the coefficient of X**i. No table or state survives a query.
"""
import ctypes as ct
from gmpy2 import mpz


def _euclid(a, f):
    """Return gcd(a, f) and the coefficient of a in a Bezout identity."""
    u, v = 1, 0
    while a:
        if a.bit_length() < f.bit_length():
            a, f, u, v = f, a, v, u
        j = a.bit_length() - f.bit_length()
        a ^= f << j
        u ^= v << j
    return f, v


def _reverse(a, length):
    return int(f'{a:0{length}b}'[::-1], 2)


_DIGIT = bytes(i & 1 for i in range(256))
_PARITY = bytes(48 + (i & 1) for i in range(256))
_clmul = None
_limit_bits = 0
_large_product = None


def _load_binary_kernel(lib):
    global _clmul, _limit_bits, _large_product
    lib.ah_leaf_bits.restype = ct.c_size_t
    _limit_bits = lib.ah_leaf_bits()
    _large_product = lib.ah_large_product
    _large_product.argtypes = (ct.c_char_p, ct.c_char_p, ct.c_size_t, ct.c_void_p)
    _large_product.restype = ct.c_int64
    _clmul = getattr(lib, "ah_clmul", None)
    if _clmul:
        _clmul.argtypes = (ct.c_uint64, ct.c_uint64, ct.c_int, ct.c_uint64, ct.c_uint64)
        _clmul.restype = ct.c_uint64


class Binary:
    """GF(2)[X]/f with fixed spacing for carry-free convolution."""

    def __init__(self, f):
        self.fft_calls = 0
        self.n = n = f.bit_length() - 1
        self.f = f
        self.k = ((n + 1).bit_length() + 7) // 8
        self.mask = (1 << n) - 1
        # Fixed-width long division or reciprocal by Newton doubling over F2.
        if n <= 64:
            a, inv = 1 << (2*n-1), 0
            while a.bit_length() > n:
                j = a.bit_length() - n - 1
                a ^= f << j
                inv ^= 1 << j
            self.word_inverse = inv
            if _clmul:
                return
        else:
            inv = width = 1
            h = self.expand(_reverse(f, n+1))
            while width < n:
                width = min(2*width, n)
                y = self.expand(inv)
                inv = self.product(self.expand(self.product(y, y) & ((1 << width)-1)), h) & ((1 << width)-1)
            inv = _reverse(inv, n)
        self.inverse = self.expand(inv)
        self.divisor = self.expand(f)

    def expand(self, x):
        digits = bin(x)[:1:-1].encode().translate(_DIGIT)
        if self.k > 1:
            a = bytearray(len(digits)*self.k)
            a[::self.k] = digits
            digits = a
        return mpz.from_bytes(digits, 'little')

    def product(self, a, b):
        width = (self.n + 1)*self.k
        if 8*width <= _limit_bits:
            data = (a*b).to_bytes(2*width, 'little')
        else:
            output = ct.create_string_buffer(2*width)
            calls = _large_product(a.to_bytes(width, 'little'), b.to_bytes(width, 'little'),
                                   width, output)
            if calls < 0:
                raise ArithmeticError('binary polynomial product')
            self.fft_calls += calls
            data = output.raw
        return int(data[::self.k].translate(_PARITY)[::-1], 2)

    def multiply(self, a, b):
        if self.n <= 64 and _clmul:
            return _clmul(a, b, self.n, self.f & self.mask, self.word_inverse)
        p = self.product(self.expand(a), self.expand(b))
        hi = p >> self.n
        if not hi:
            return p
        q = self.product(self.expand(hi), self.inverse) >> (self.n - 1)
        return p ^ self.product(self.expand(q), self.divisor)

    def invert(self, a):
        gcd, u = _euclid(a, self.f)
        if gcd != 1:
            raise ArithmeticError('nonunit in the residue field')
        return u

    def validate(self):
        """Rabin irreducibility test, including inseparable inputs."""
        if self.n == 1:
            return
        n = self.n
        targets = set()
        p = 2
        while p * p <= n:
            if n % p == 0:
                targets.add(self.n // p)
                while n % p == 0:
                    n //= p
            p += 1
        if n > 1:
            targets.add(self.n // n)
        y = 2
        for j in range(1, self.n + 1):
            y = self.multiply(y, y)
            if j in targets and _euclid(y ^ 2, self.f)[0] != 1:
                raise ValueError('reducible f')
        if y != 2:
            raise ValueError('reducible f')

    def minimal(self, c):
        y = c
        for d in range(1, self.n + 1):
            y = self.multiply(y, y)
            if y == c:
                break
        if y != c or self.n % d:
            raise ArithmeticError('invalid Frobenius orbit')
        if c == 2:
            return self.f
        # Berlekamp-Massey on [X^0](c^j mod f). This functional takes 1 to 1.
        u = b = a = 1
        L, delay, stream = 0, 1, 0
        for i in range(2 * d):
            stream = (stream << 1) | (u & 1)
            if (stream & a).bit_count() & 1:
                a0 = a
                a ^= b << delay
                if 2 * L <= i:
                    L, b, delay = i + 1 - L, a0, 0
            delay += 1
            u = self.multiply(u, c)
        if L != d or a.bit_length() != d + 1:
            raise ArithmeticError('incorrect minimal polynomial degree')
        return int(f'{a:b}'[::-1], 2)

    def norm_seed(self):
        """Produce beta with a normal Euclidean remainder sequence."""
        if self.n == 1:
            return 1
        derivative = (self.f >> 1) & ((1 << (self.n + (self.n & 1))) - 1) // 3
        q = self.multiply(self.multiply(2, 2) ^ 2, derivative)
        iq = self.invert(q)
        s = self.multiply(iq, iq)
        theta = self.multiply(1 << (self.n - 1), self.invert(derivative))
        t = partial = 0
        for _ in range(self.n):
            t ^= self.multiply(theta, partial)
            theta = self.multiply(theta, theta)
            partial = self.multiply(partial, partial) ^ s
        if partial or self.multiply(t, t) ^ t != s:
            raise ArithmeticError('Artin-Schreier equation')
        beta = self.multiply(q, t)
        if beta.bit_length() != self.n:
            raise ArithmeticError('non-normal Euclidean seed')
        return beta
