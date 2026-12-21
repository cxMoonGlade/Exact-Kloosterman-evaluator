"""Construct unnormalized AH coefficients for all parameters at a fixed degree and rank."""
from ctypes import CDLL, Structure, POINTER, c_ulonglong, c_double, c_int, c_char_p, c_size_t, create_string_buffer
from functools import lru_cache
from pathlib import Path


class Stats(Structure):
    _fields_ = [(k, c_ulonglong) for k in (
        "n T W scalar nodes leaves divisions strassen mul products largest_ks "
        "largest_mod coeff residuals fft_calls largest_limbs gmp_bits").split()] + [(k, c_double) for k in
        "scalars systems solve verify assembly".split()]


@lru_cache(maxsize=1)
def native():
    fn = CDLL(str(Path(__file__).with_name("libacq.so"))).acquire
    fn.argtypes = [c_int]*4 + [c_char_p, POINTER(Stats), c_char_p, c_size_t]
    fn.restype = c_int
    return fn


def acquire(N, r, *, uniform=False, full=False, check=False, stats=None):
    """Return A[row][column][degree] modulo 2**M. The direct branches use no A."""
    if type(N) is not int or type(r) is not int or min(N, r) < 1:
        raise ValueError("N and r must be positive integers")
    if min(N, r) == 1:
        if stats is not None:
            stats.update(branch="direct")
        return None
    if N*r >= 1 << 26:
        raise OverflowError("native index range exceeded")
    M = (N*r+1)//2+r
    size = (M+7)//8
    out = create_string_buffer(M*r*size)
    msg = create_string_buffer(2048)
    st = Stats()
    if native()(N, r, 2 if uniform else int(full), check, out, st, msg, len(msg)):
        raise ArithmeticError(msg.value.decode())
    if stats is not None:
        stats.update(branch="scaled-polynomial", uniform_z=bool(uniform), full_order=bool(uniform or full), check=bool(check),
                     P=M+1-r, M=M, **{k:getattr(st,k) for k,_ in Stats._fields_})
    A = [[[0] * ((M+r-1)//r) for _ in range(r)] for _ in range(r)]
    for k in range(M):
        d, j = divmod(k, r)
        for i in range(r):
            start = (k*r+i)*size
            A[j][i][d] = int.from_bytes(out[start:start+size], "little")
    return A
