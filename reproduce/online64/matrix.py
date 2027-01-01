"""Matrix-only algebra checks and label conversion for the fixed 64-bit input."""

from functools import reduce
from operator import xor


N, Q, ELL, RANK, F = 8, 1 << 64, 8, 7, 0x11B
IDENTITY = bytes(int(i == j) for i in range(ELL) for j in range(ELL))
ZERO = bytes(64)


def require(condition, message):
    if not condition:
        raise ValueError(message)


def add(a, b):
    return (int.from_bytes(a, 'little') ^ int.from_bytes(b, 'little')).to_bytes(len(a), 'little')


def bits(x):
    while x:
        lo = x & -x
        yield lo.bit_length() - 1
        x ^= lo


def apply(cols, x):
    return reduce(xor, (cols[i] for i in bits(x)), 0)


def compose(cols, x):
    return apply(cols, x).to_bytes(64, 'little')


class BinarySpan:
    """Elimination tracking each pivot's coordinates in the original list."""

    def __init__(self):
        self.rows = {}

    def reduce(self, x, tag=0):
        insert = tag != 0
        while x:
            p = x.bit_length() - 1
            if p not in self.rows:
                require(insert, 'outside binary span')
                self.rows[p] = (x, tag)
                return None
            pivot, coordinates = self.rows[p]
            x ^= pivot
            tag ^= coordinates
        return tag


def multiply(x, y):
    z = 0
    while y:
        if y & 1:
            z ^= x
        x <<= 1
        if x & 256:
            x ^= F
        y >>= 1
    return z


class Algebra:
    """Matrices over the specified polynomial representation of GF(256)."""

    def __init__(self):
        self.mul = [bytes(multiply(a, b) for b in range(256)) for a in range(256)]
        self.inv = [0] + [row.index(1) for row in self.mul[1:]]
        self.trace = []
        for a in range(256):
            t = 0
            for _ in range(8):
                t ^= a
                a = self.mul[a][a]
            require(t in (0, 1), 'field trace')
            self.trace.append(t)

    def product(self, a, b):
        rows = [b[k:k+8] for k in range(0, 64, 8)]
        return b''.join(reduce(add, (row.translate(self.mul[u]) for u, row in zip(a[k:k+8], rows)))
                        for k in range(0, 64, 8))

    def basis(self, matrices):
        pivots = {}
        for v in matrices:
            for i, row in pivots.items():
                if v[i]:
                    v = add(v, row.translate(self.mul[v[i]]))
            if any(v):
                i = next(j for j, z in enumerate(v) if z)
                pivots[i] = v.translate(self.mul[self.inv[v[i]]])
                require(len(pivots) <= ELL, 'K-rank exceeds 8')
        return list(pivots.values())

    def det(self, a):
        rows = [a[k:k+8] for k in range(0, 64, 8)]
        determinant = 1
        for k in range(8):
            i = next((i for i in range(k, 8) if rows[i][k]), None)
            if i is None:
                return 0
            rows[i], rows[k] = rows[k], rows[i]  # Characteristic two.
            pivot = rows[k][k]
            determinant = self.mul[determinant][pivot]
            inv = self.inv[pivot]
            for i in range(k+1, 8):
                if rows[i][k]:
                    rows[i] = add(rows[i], rows[k].translate(self.mul[self.mul[rows[i][k]][inv]]))
        return determinant

    def pairing(self, a, b):
        value = 0
        for i in range(8):
            for j in range(8):
                value ^= self.mul[a[8*i+j]][b[8*j+i]]
        return self.trace[value]


class Decomposition:
    def __init__(self, inp):
        require(inp['f'] == F and 0 < inp['delta'] < 256 and 0 <= inp['start'] < Q, 'base field or input')
        raw = inp['matrices']
        require(len(raw) == 64 and all(len(row) == 64 and all(type(x) is int and 0 <= x < 256
                for x in row) for row in raw), '64 matrices of size 8 by 8')
        B = list(map(bytes, raw))
        A = self.A = Algebra()
        self.delta_inv = A.inv[inp['delta']]
        L = A.basis(B)
        require(len(L) == ELL, 'K-rank below 8')
        binary = BinarySpan()
        encoded = [int.from_bytes(b, 'little') for b in B]
        for i, v in enumerate(encoded):
            require(binary.reduce(v, 1 << i) is None, 'dependent input')
        # The binary span and K-span now have equal dimension over GF(2).
        binary.reduce(int.from_bytes(IDENTITY, 'little'))
        for a in L:
            for b in L:
                ab = A.product(a, b)
                require(ab == A.product(b, a), 'commutativity')
                binary.reduce(int.from_bytes(ab, 'little'))
        square, fixed = BinarySpan(), BinarySpan()
        parts = [IDENTITY]
        for i, b in enumerate(B):
            sq = int.from_bytes(A.product(b, b), 'little')
            require(square.reduce(sq, 1 << i) is None, 'singular squaring')
            mask = fixed.reduce(sq ^ encoded[i], 1 << i)
            if mask is not None:
                e = compose(encoded, mask)
                require(A.product(e, e) == e, 'idempotence')
                split = []
                for p in parts:
                    selected = A.product(p, e)
                    split.extend(v for v in (selected, add(p, selected)) if any(v))
                parts = split
        require(len(parts) == 64 - len(fixed.rows), 'idempotent count')
        require(reduce(add, parts) == IDENTITY, 'idempotent sum')
        for i, p in enumerate(parts):
            for j, t in enumerate(parts):
                require(A.product(p, t) == (p if i == j else ZERO), 'orthogonal idempotents')
        ideals = sorted((A.basis(A.product(p, a) for a in L) for p in parts), key=len)
        widths = self.widths = [N*len(row) for row in ideals]
        require(sum(widths) == 64 and len(widths) > 1 and min(widths) == ELL, 'RV support')
        self.blocks = [a.translate(A.mul[1 << j]) for ideal in ideals for a in ideal for j in range(N)]
        self.packed = [int.from_bytes(b, 'little') for b in self.blocks]
        gram = [sum(A.pairing(a, b) << j for j, b in enumerate(B)) for a in B]
        self.to_wire = [apply(gram, binary.reduce(x)) for x in self.packed]
        inverse = BinarySpan()
        for i, col in enumerate(self.to_wire):
            require(inverse.reduce(col, 1 << i) is None, 'singular trace labels')
        self.from_wire = [inverse.reduce(1 << i) for i in range(64)]
        require(all(apply(self.from_wire, c) == 1 << i for i, c in enumerate(self.to_wire)), 'wire map')

    def parameter(self, y):
        norm = self.A.det(compose(self.packed, y))
        require(norm != 0, 'unit determinant')
        return self.A.mul[self.delta_inv][norm]
