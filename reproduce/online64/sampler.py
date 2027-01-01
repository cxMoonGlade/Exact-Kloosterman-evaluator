"""Online RV sampler and exact checks using the same random tape."""

import random
from math import prod
from .matrix import Q, RANK, ELL, apply, require


class Bits:
    def __init__(self, seed):
        self.rng = random.Random(seed)
        self.words = 0

    def below(self, n):
        require(n > 0, 'empty random draw')
        if n == 1:
            return 0
        width = (n-1).bit_length()
        while True:
            x = self.rng.getrandbits(width)
            self.words += 1
            if x < n:
                return x


class Sampler:
    def __init__(self, decomposition):
        self.d = decomposition
        self.sizes = [1 << w for w in self.d.widths]
        self.shifts = [sum(self.d.widths[:i]) for i in range(len(self.sizes))]
        self.active = sum(w == ELL for w in self.d.widths)
        self.w = [qj-1 for qj in self.sizes]
        self.epsilon = (-1)**self.active
        self.Csign = (-1)**(ELL-len(self.w))
        D = prod(self.w)
        q = 256
        self.bound = RANK**2*q**(RANK-1)
        self.zero = ((q-1)*Q - q*D)**2
        self.proper = q*q*D*(Q-1-D)
        self.unit = q*q*D*(1+(q-2)*q**RANK)
        self.total = self.zero+self.proper+self.unit
        require(self.total == (q-1)**2*Q**2, 'V branch weights')
        self.suffix = [(prod(self.sizes[j+1:]), prod(self.w[j+1:])) for j in range(len(self.w))]

    def proper_zero_set(self, below):
        zero = []
        for j, (remaining, full) in enumerate(self.suffix):
            weight0 = remaining - int(not any(zero))
            weight1 = self.w[j]*(remaining - full*int(all(zero)))
            zero.append(below(weight0+weight1) >= weight0)
        require(any(zero) and not all(zero), 'proper zero set')
        return zero

    def reflection(self, below):
        y = 0
        for j in range(self.active):
            qj = self.sizes[j]
            if below(qj*qj) >= (qj-2)**2:
                y |= (1 + below(qj-1)) << self.shifts[j]
        return y

    def sample_v(self, below, query, units):
        draw = below(self.total)
        if draw < self.zero:
            return 0, None
        if draw < self.zero + self.proper:
            zero = self.proper_zero_set(below)
            return sum((1+below(w)) << t for j, (w,t) in enumerate(zip(self.w, self.shifts))
                       if not zero[j]), None
        while True:
            y = sum((1+below(w)) << t for w,t in zip(self.w, self.shifts))
            a = self.d.parameter(y)
            require(len(units) < 200_000, 'AH call cap')
            value = query(a)
            require(type(value) is int and value*value <= self.bound, 'unit weight')
            pick = below(self.bound)
            units.append([y,a,value,pick])
            if pick < value*value:
                return y, self.Csign*256*value

    def signed(self, y, cached):
        R = Q
        z = []
        for j, (w, t) in enumerate(zip(self.w, self.shifts)):
            iszero = (y >> t) & w == 0
            if iszero:
                z.append(w)
            if j < self.active:
                R = R//(w+1) * (2-(w+1)*iszero)
            elif not iszero:
                R = 0
        I = Q if not y else 0
        if z:
            require(cached is None, 'cached value for nonunit')
            C = I-(-1)**(len(self.w)-len(z))*256*(prod(z)//255)
        else:
            require(cached is not None, 'missing signed value on a unit')
            C = cached
        M = R+self.epsilon*(C-I)
        return R, C, I, M

    def run(self, start, seed, count, query):
        bits = Bits(seed)
        below = bits.below
        trials, units, outputs = [], [], []
        while len(outputs) < count:
            require(len(trials) < 1_000_000, 'outer trial cap')
            method = ('R','V','I')[below(3)]
            cached = None
            if method == 'V':
                y, cached = self.sample_v(below, query, units)
            elif method == 'R':
                y = self.reflection(below)
            else:
                y = 0
            R, C, I, M = self.signed(y, cached)
            den = 3*(R*R+C*C+I*I)
            require(0 < den and M*M <= den, 'outer weight')
            pick = below(den)
            trials.append([method, y, R, C, I, M, pick, len(units)])
            if pick < M*M:
                outputs.append(start ^ apply(self.d.to_wire, y))
        return dict(units=units, trials=trials, outputs=outputs, random_draws=bits.words)
