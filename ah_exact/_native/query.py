"""Theorem 3 query stage for AH polynomial matrices over binary fields."""
import ctypes as ct
from pathlib import Path
from time import perf_counter_ns

from operator import index

from .binary import Binary, _load_binary_kernel


class _Stats(ct.Structure):
    _fields_ = [(key, ct.c_uint64) for key in (
        'conv packed simd largest_bits packed_input_limbs matrix_calls '
        'products contractions tau strassen_nodes resultant_steps '
        'lift_ns specialization_ns flag_ns norms_ns verify_ns fft_calls largest_limbs').split()]


_lib = ct.CDLL(str(Path(__file__).with_name('exact.so')))
_load_binary_kernel(_lib)
_query = _lib.ah_query
_query.argtypes = ([ct.c_int]*4 + [ct.c_char_p]*4 +
                   [ct.c_void_p, ct.POINTER(_Stats), ct.c_int, ct.c_void_p, ct.c_size_t])
_query.restype = ct.c_int


def _binary(x, n):
    return bytes(map(int, f'{x:0{n}b}'[::-1]))


def _pack(A, r, M):
    if len(A) != r:
        raise ValueError('AH matrix size')
    w = (M + 63)//64 * 8
    m = (1 << M) - 1
    data = bytearray()
    for i, row in enumerate(A):
        if len(row) != r:
            raise ValueError('AH matrix row length')
        n = (M - i + r - 1)//r
        for coeffs in row:
            for j, x in enumerate(coeffs):
                x = index(x) & m
                if j < n:
                    data.extend(x.to_bytes(w, 'little'))
                elif x:
                    raise ValueError('coefficient outside AH support')
            if len(coeffs) < n:
                data.extend(bytes((n-len(coeffs))*w))
    if len(data) != M*r*w:
        raise ValueError('AH coefficient buffer mismatch')
    return bytes(data)


def evaluate(N, r, f, c, A=None, *, stats=None, check=False):
    """Return signed Kl_r(c), validating the binary field and query.

    A[j][i] contains coefficients in ascending order before row division.
    Omitted trailing zero coefficients are allowed. check=True also runs
    diagnostic identities and the full ordered product at precision P.
    """
    start = perf_counter_ns()
    if not all(type(x) is int and x > 0 for x in (N, r, f, c)):
        raise ValueError('positive integers expected')
    if f.bit_length() != N+1 or c.bit_length() > N:
        raise ValueError('degree or parameter out of range')
    if N == 1:
        if stats is not None:
            stats.update(branch='prime_field', rho=1)
        return (-1)**r
    F = Binary(f)
    F.validate()
    if r == 1:
        y = c
        trace = 0
        for _ in range(N):
            trace ^= y
            y = F.multiply(y, y)
        if stats is not None:
            stats.update(branch='rank_one')
        return (-1)**trace
    P = (N*r+1)//2 + 1
    M = P+r-1
    # The native implementation uses int indices and a 64-bit limb ABI.
    if max(M, N) > (1 << 28):
        raise OverflowError('native dimensions exceed safe index range')
    validated = perf_counter_ns()
    h = F.minimal(c)
    K = Binary(h)
    d = K.n
    binary = _binary(h, d+1)
    odd = int(f'{h:b}'[::-1][1::2][::-1], 2)
    inverse = _binary(K.invert(odd), d)
    beta = _binary(K.norm_seed(), d)
    prepared = perf_counter_ns()
    data = _pack(A, r, M)
    value = ct.create_string_buffer((P+63)//64*8)
    counters = _Stats()
    error = ct.create_string_buffer(256)
    packed = perf_counter_ns()
    rc = _query(N, r, d, P, binary, inverse, beta, data, value,
                ct.byref(counters), int(check), error, len(error))
    if rc:
        raise ArithmeticError(error.value.decode())
    out = int.from_bytes(value.raw, 'little')
    if out >= 1 << (P-1):
        out -= 1 << P
    if stats is not None:
        stats.update(binary_fft_calls=F.fft_calls+K.fft_calls, branch='semilinear', rho=d, P=P, M=M, checked=bool(check),
                     validation_ns=validated-start, binary_ns=prepared-validated,
                     pack_ns=packed-prepared, total_ns=perf_counter_ns()-start,
                     **{k: getattr(counters,k) for k,_ in counters._fields_})
    return out
