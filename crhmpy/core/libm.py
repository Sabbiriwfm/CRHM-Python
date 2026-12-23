"""C library maths functions that give the same bits on every system.

CRHM calls ``exp``, ``log``, ``pow``, ``sin`` and so on from the C library. The
reference results were made on Linux with glibc on a processor with FMA.
Other C libraries (Windows, macOS) round some results differently in the last
bit, and Snobal's adaptive time step can amplify that.

On glibc this module simply uses Python's ``math`` functions. Elsewhere it
uses the Python translations below, which reproduce the FMA versions of glibc
2.39 bit for bit, including the order in which the compiler combined
multiplications and additions. They are slower than the C functions.
Set the environment variable ``CRHMPY_LIBM`` to ``python`` or ``system`` to
force one or the other.

Arguments outside the translated range (results that overflow or underflow,
subnormal numbers, infinities, NaN, very large angles) and domain errors are
passed to ``math``, so exceptions are the same in both cases.

Translated from the GNU C Library, sysdeps/ieee754/dbl-64 (e_exp.c, e_log.c,
e_pow.c, e_log10.c, s_sin.c, e_asin.c, s_atan.c), Copyright (C) 2001-2024 Free
Software Foundation, Inc., LGPL-2.1-or-later.
"""
import ctypes
import math
import os
import platform
import struct
from fractions import Fraction

from . import _libm_tables as _tab

_d2q = struct.Struct("<d").pack
_q2d = struct.Struct("<d").unpack
_i2b = struct.Struct("<q").pack
_b2i = struct.Struct("<q").unpack


def _bits(x):
    return _b2i(_d2q(x))[0]


def _dbl(i):
    return _q2d(_i2b(i))[0]


# --- fused multiply-add: a*b + c with one rounding

def _fma_exact(a, b, c):
    if not (math.isfinite(a) and math.isfinite(b) and math.isfinite(c)):
        return a * b + c
    r = Fraction(a) * Fraction(b) + Fraction(c)
    return float(r) if r else a * b + c


def _find_fma():
    candidates = []
    if hasattr(math, "fma"):                       # Python 3.13 and later
        candidates.append(math.fma)
    for name in ("ucrtbase", "libm.so.6", "libSystem.dylib"):
        try:
            f = ctypes.CDLL(name).fma
        except (OSError, AttributeError):
            continue
        f.argtypes, f.restype = [ctypes.c_double] * 3, ctypes.c_double
        candidates.append(f)
    e = 2.0 ** -52
    checks = [(1 + e, 1 + e, -1.0), (1 + e, 1 - e, -1.0), (0.1, 10.0, -1.0), (1 / 3, 3.0, -1.0),
              (1 + e, 1 + 2 ** -29, 2.0 ** -53), (-0.7, 1.3, 0.91), (1e10 / 3, 1e-10 / 7, 1e-17 / 3),
              (1 + 2.0 ** -27, 1 + 2.0 ** -27, 2.0 ** -80), (1 + 2.0 ** -27, 1 - 2.0 ** -27, 2.0 ** -53)]
    for f in candidates:
        if all(f(*c) == _fma_exact(*c) for c in checks):
            return f
    return _fma_exact


fma = _find_fma()

# --- exp

_INVLN2N, _SHIFT, _NLN2HI, _NLN2LO, _C2, _C3, _C4, _C5 = (_tab.EXP[i] for i in (0, 1, 2, 3, 4, 5, 6, 7))
_EXP_TAIL = _tab.EXP[22::2]
# 2^(i/128); the table leaves out the exponent bits that come from i
_EXP_SCALE = tuple(_dbl(_bits(v) + (i << 45)) for i, v in enumerate(_tab.EXP[23::2]))
_TINY = 2.0 ** -54


def _exp(x, _fma=fma, _ldexp=math.ldexp):
    a = abs(x)
    if not _TINY <= a < 512.0:
        return 1.0 + x if a < _TINY else math.exp(x)
    kd = _fma(_INVLN2N, x, _SHIFT) - _SHIFT
    r = _fma(kd, _NLN2LO, _fma(kd, _NLN2HI, x))
    k = int(kd)
    i = k & 127
    r2 = r * r
    t = _fma(_fma(r, _C3, _C2), r2, r + _EXP_TAIL[i])
    t = _fma(_fma(r, _C5, _C4), r2 * r2, t)
    scale = _ldexp(_EXP_SCALE[i], k >> 7)
    return _fma(scale, t, scale)


# --- log

_L_LN2HI, _L_LN2LO, _LA0, _LA1, _LA2, _LA3, _LA4 = _tab.LOG[:7]
_B0, _B1, _B2, _B3, _B4, _B5, _B6, _B7, _B8, _B9, _B10 = _tab.LOG[7:18]
_LOG_INVC, _LOG_LOGC = _tab.LOG[18::2], _tab.LOG[19::2]
_LOG_LO, _LOG_HI = 1.0 - 2.0 ** -4, 1.0 + float.fromhex("0x1.09p-4")
_LOG_OFF = 0x3fe6000000000000
_TOP = 0xfff << 52
_MIN_NORMAL = 2.0 ** -1022
_INF = math.inf


def _log(x, _fma=fma):
    if _LOG_LO <= x < _LOG_HI:
        if x == 1.0:
            return 0.0
        r = x - 1.0
        r2 = r * r
        r3 = r * r2
        p = _fma(r2, _B9, _fma(r, _B8, _B7))
        p = _fma(r3, _B10, p)
        p = _fma(p, r3, _fma(r2, _B6, _fma(r, _B5, _B4)))
        p = _fma(p, r3, _fma(r2, _B3, _fma(r, _B2, _B1)))
        rhi = _fma(-134217728.0, r, _fma(r, 134217728.0, r))
        rlo = r - rhi
        w = rhi * rhi
        hi = _fma(w, _B0, r)
        lo = _fma(w, _B0, r - hi)
        lo = _fma(_B0 * rlo, r + rhi, lo)
        return _fma(p, r3, lo) + hi
    if not _MIN_NORMAL <= x < _INF:
        return math.log(x)
    ix = _bits(x)
    tmp = ix - _LOG_OFF
    i = (tmp >> 45) & 127
    kd = float(tmp >> 52)
    r = _fma(_dbl(ix - ((tmp >> 52) << 52)), _LOG_INVC[i], -1.0)
    w = _fma(kd, _L_LN2HI, _LOG_LOGC[i])
    hi = w + r
    lo = _fma(kd, _L_LN2LO, (w - hi) + r)
    r2 = r * r
    lo = _fma(r2, _LA0, lo)
    p = _fma(_fma(r, _LA4, _LA3), r2, _fma(r, _LA2, _LA1))
    return _fma(r * r2, p, lo) + hi


# --- pow

_P_LN2HI, _P_LN2LO, _PA0, _PA1, _PA2, _PA3, _PA4, _PA5, _PA6 = _tab.POW[:9]
_POW_INVC, _POW_LOGC, _POW_LOGCTAIL = _tab.POW[9::4], _tab.POW[11::4], _tab.POW[12::4]
_POW_OFF = 0x3fe6955500000000


def _pow(x, y, _fma=fma, _ldexp=math.ldexp):
    x, y = float(x), float(y)
    if not (_MIN_NORMAL <= abs(x) < _INF and 2.0 ** -65 <= abs(y) < 2.0 ** 63):
        return math.pow(x, y)
    negative = False
    if x < 0.0:
        if y != math.floor(y):
            return math.pow(x, y)                  # domain error
        negative = math.fmod(y, 2.0) != 0.0
        x = -x
    ix = _bits(x)
    tmp = ix - _POW_OFF
    i = (tmp >> 45) & 127
    kd = float(tmp >> 52)
    r = _fma(_dbl(ix - ((tmp >> 52) << 52)), _POW_INVC[i], -1.0)
    t1 = _fma(kd, _P_LN2HI, _POW_LOGC[i])
    lo1 = _fma(kd, _P_LN2LO, _POW_LOGCTAIL[i])
    t2 = t1 + r
    lo2 = (t1 - t2) + r
    ar = _PA0 * r
    ar2 = r * ar
    ar3 = r * ar2
    hi = t2 + ar2
    lo3 = _fma(ar, r, -ar2)
    lo4 = (t2 - hi) + ar2
    p = _fma(_fma(r, _PA6, _PA5), ar2, _fma(r, _PA4, _PA3))
    p = _fma(ar2, p, _fma(r, _PA2, _PA1))
    lo = _fma(ar3, p, lo1 + lo2 + lo3 + lo4)
    log_hi = hi + lo
    log_lo = (hi - log_hi) + lo
    ehi = y * log_hi
    elo = _fma(y, log_lo, _fma(y, log_hi, -ehi))

    a = abs(ehi)
    if a < _TINY:
        res = 1.0 + ehi
        return -res if negative else res
    if not a < 512.0:
        return math.pow(-x if negative else x, y)
    kd = _fma(ehi, _INVLN2N, _SHIFT) - _SHIFT
    r = _fma(kd, _NLN2LO, _fma(kd, _NLN2HI, ehi)) + elo
    k = int(kd)
    i = k & 127
    r2 = r * r
    t = _fma(_fma(r, _C3, _C2), r2, r + _EXP_TAIL[i])
    t = _fma(_fma(r, _C5, _C4), r2 * r2, t)
    scale = _ldexp(_EXP_SCALE[i], k >> 7)
    if negative:
        scale = -scale
    return _fma(scale, t, scale)


# --- log10 (glibc has no FMA version of this one; it calls log)

_IVLN10 = 4.34294481903251816668e-01
_LOG10_2HI = 3.01029995663611771306e-01
_LOG10_2LO = 3.69423907715893078616e-13


def _log10(x):
    if not _MIN_NORMAL <= x < _INF:
        return math.log10(x)
    hx = _bits(x)
    k = (hx >> 52) - 1023
    i = 1 if k < 0 else 0
    m = _dbl((hx & 0x000fffffffffffff) | ((0x3ff - i) << 52))
    y = float(k + i)
    z = y * _LOG10_2LO + _IVLN10 * _log(m)
    return z + y * _LOG10_2HI


# --- sin and cos

_h = float.fromhex
_S1, _S2, _S3, _S4, _S5 = (_h(v) for v in ("-0x1.5555555555555p-3", "0x1.1111111110ECEp-7", "-0x1.A01A019DB08B8p-13",
                                           "0x1.71DE27B9A7ED9p-19", "-0x1.ADDFFC2FCDF59p-26"))
_SN3, _SN5 = -1.66666666666664880952546298448555E-01, 8.33333214285722277379541354343671E-03
_CS2, _CS4, _CS6 = 4.99999999999999999999950396842453E-01, -4.16666666666664434524222570944589E-02, 1.38888874007937613028114285595617E-03
_BIG = _h("0x1.8p45")
_HP0, _HP1 = _h("0x1.921FB54442D18p0"), _h("0x1.1A62633145C07p-54")
_MP1, _MP2 = _h("0x1.921FB58p0"), _h("-0x1.DDE973Cp-27")
_PP3, _PP4 = _h("-0x1.CB3B398p-55"), _h("-0x1.d747f23e32ed7p-83")
_HPINV, _TOINT = _h("0x1.45F306DC9C883p-1"), _h("0x1.8p52")
_SC = _tab.SINCOS
# the C code compares the high 32 bits of the argument
_R1, _R2, _R3 = (_dbl(v << 32) for v in (0x3feb6000, 0x400368fd, 0x419921FB))


def _do_sin(x, dx, _fma=fma):
    a = abs(x)
    if a < 0.126:
        xx = x * x
        p = _fma(_fma(_fma(_fma(_S5, xx, _S4), xx, _S3), xx, _S2), xx, _S1)
        return x + _fma(_fma(p, x, -0.5 * dx), xx, dx)
    if x <= 0.0:
        dx = -dx
    u = _BIG + a
    k = (_bits(u) & 0xffffffff) << 2
    r = a - (u - _BIG)
    xx = r * r
    s = r + _fma(r * xx, _fma(xx, _SN5, _SN3), dx)
    c = _fma(r, dx, xx * _fma(_fma(xx, _CS6, _CS4), xx, _CS2))
    sn, ssn, cs, ccs = _SC[k:k + 4]
    cor = _fma(s, cs, _fma(-c, sn, _fma(ccs, s, ssn)))
    return math.copysign(sn + cor, x)


def _do_cos(x, dx, _fma=fma):
    if x < 0.0:
        dx = -dx
    a = abs(x)
    u = _BIG + a
    k = (_bits(u) & 0xffffffff) << 2
    r = a - (u - _BIG) + dx
    xx = r * r
    s = _fma(r * xx, _fma(xx, _SN5, _SN3), r)
    c = xx * _fma(_fma(xx, _CS6, _CS4), xx, _CS2)
    sn, ssn, cs, ccs = _SC[k:k + 4]
    return cs + _fma(-s, sn, _fma(-c, cs, _fma(-s, ssn, ccs)))


def _sincos_reduced(x, n, _fma=fma):
    t = _fma(x, _HPINV, _TOINT)
    xn = t - _TOINT
    n += int(xn)
    y = _fma(-xn, _MP2, _fma(-xn, _MP1, x))
    t2 = _fma(-xn, _PP3, y)
    db = _fma(-xn, _PP3, y - t2)
    b = _fma(-xn, _PP4, t2)
    db = _fma(-xn, _PP4, t2 - b) + db
    res = _do_cos(b, db) if n & 1 else _do_sin(b, db)
    return -res if n & 2 else res


def _sin(x):
    a = abs(x)
    if a < 2.0 ** -26:
        return float(x)
    if a < _R1:
        return _do_sin(x, 0.0)
    if a < _R2:
        return math.copysign(_do_cos(_HP0 - a, _HP1), x)
    if a < _R3:
        return _sincos_reduced(x, 0)
    return math.sin(x)


def _cos(x):
    a = abs(x)
    if a < 2.0 ** -27:
        return 1.0
    if a < _R1:
        return _do_cos(x, 0.0)
    if a < _R2:
        y = _HP0 - a
        b = y + _HP1
        return _do_sin(b, (y - b) + _HP1)
    if a < _R3:
        return _sincos_reduced(x, 1)
    return math.cos(x)


# --- acos

_F1, _F2, _F3, _F4, _F5, _F6 = (1.66666666666664110590506577996662E-01, 7.50000000026122686814431784722623E-02,
                               4.46428561421059750978517350006940E-02, 3.03821268582119319911193410625235E-02,
                               2.23551211026525610742786300334557E-02, 1.81382903404565056280372531963613E-02)
_RT0, _RT1, _RT2, _RT3 = (9.99999999859990725855365213134618E-01, 4.99999999495955425917856814202739E-01,
                          3.75017500867345182581453026130850E-01, 3.12523626554518656309172508769531E-01)
_AS = _tab.ASINCOS


def _asin_poly(z):
    p = _F6
    for f in (_F5, _F4, _F3, _F2, _F1):
        p = fma(p, z, f)
    return p


def _acos(x):
    a = abs(x)
    if not a < 1.0:
        return math.acos(x)
    if a < 2.0 ** -55:
        return _HP0
    if a < 0.125:
        x2 = x * x
        r = _HP0 - x
        return r + fma(-_asin_poly(x2), x2 * x, ((_HP0 - r) - x) + _HP1)
    if a < 0.96875:
        k = _bits(a) >> 32
        if a < 0.25:
            n, m = 11 * ((k & 0xfffff) >> 15), 6
        elif a < 0.5:
            n, m = 11 * ((k & 0xfffff) >> 14) + 352, 6
        elif a < 0.75:
            n, m = 1056 + ((k & 0xfe000) >> 11) * 3, 7
        elif a < 0.921875:
            n, m = 992 + ((k & 0xfe000) >> 13) * 13, 8
        elif a < 0.953125:
            n, m = 884 + ((k & 0xfe000) >> 13) * 14, 9
        else:
            n, m = 768 + ((k & 0xfe000) >> 13) * 15, 10
        d = a - _AS[n]
        p = _AS[n + m]
        for j in range(n + m - 1, n + 1, -1):
            p = fma(p, d, _AS[j])
        t = fma(d, _AS[n + 1], fma(p, d * d, _AS[n + m + 1]))
        y = _AS[n + m + 2]
        return (_HP0 - y) + (_HP1 - t) if x > 0.0 else (_HP0 + y) + (_HP1 + t)
    z = 0.5 * (1.0 - a)
    k = _bits(z) >> 32
    t = _tab.INROOT[(k & 0x1fffff) >> 14] * _tab.POWTWO[511 - (k >> 21)]
    r = fma(-(t * t), z, 1.0)
    t = fma(fma(fma(r, _RT3, _RT2), r, _RT1), r, _RT0) * t
    c = z * t
    y = fma(-134217728.0, c, fma(c, 134217728.0, c))
    cc = fma(-y, y, z) / fma(fma(-c, 0.5 * t, 1.5), c, y)
    p = _asin_poly(z) * z * (y + cc)
    res = (_HP0 - y) + ((_HP1 - cc) - p) if x < 0.0 else y + (p + cc)
    return res + res


# --- atan

_D3, _D5, _D7, _D9, _D11, _D13 = (_dbl(v - (1 << 64) if v >> 63 else v) for v in (
    0xbfd5555555555555, 0x3fc99999999997fd, 0xbfc24924923f7603, 0x3fbc71c6e5129a3b, 0xbfb7458022b13c25, 0x3fb375f08b31cbce))
_ATAN_A, _ATAN_E = _dbl(0x3e4bb67a << 32), _dbl(0x43349ff2 << 32)
_TWO52 = 2.0 ** 52
_CIJ = _tab.ATAN


def _atan_poly(v):
    p = _D13
    for d in (_D11, _D9, _D7, _D5, _D3):
        p = fma(p, v, d)
    return p


def _atan_table(u):
    i = 7 * (int(fma(u, 256.0, _TWO52) - _TWO52) - 16)
    return _CIJ[i:i + 7]


def _atan(x):
    u = abs(x)
    if not u < _ATAN_E:
        return math.atan(x)
    if u < _ATAN_A:
        return float(x)
    if u < 0.0625:
        v = x * x
        return fma(_atan_poly(v), v * x, x)
    if u < 1.0:
        c0, c1, c2, c3, c4, c5, c6 = _atan_table(u)
        z = u - c0
        y = fma(fma(fma(fma(fma(c6, z, c5), z, c4), z, c3), z, c2), z, c1)
        return math.copysign(y, x)
    w = 1.0 / u
    t1 = w * u
    e = (1.0 - t1) - fma(w, u, -t1)
    if u < 16.0:
        c0, c1, c2, c3, c4, c5, c6 = _atan_table(w)
        z = fma(e, w, w - c0)
        y = fma(fma(fma(fma(c6, z, c5), z, c4), z, c3), z, c2)
        y = (_HP0 - c1) + fma(-z, y, _HP1)
    else:
        v = w * w
        t3 = _HP0 - w
        cor = fma(-e, w, ((_HP0 - t3) - w) + _HP1)
        y = t3 + fma(-(v * w), _atan_poly(v), cor)
    return math.copysign(y, x)


_mode = os.environ.get("CRHMPY_LIBM", "")
SYSTEM = _mode == "system" or (_mode != "python" and platform.libc_ver()[0] == "glibc")
if SYSTEM:
    exp, log, pow, log10 = math.exp, math.log, math.pow, math.log10
    sin, cos, acos, atan = math.sin, math.cos, math.acos, math.atan
else:
    exp, log, pow, log10, sin, cos, acos, atan = _exp, _log, _pow, _log10, _sin, _cos, _acos, _atan
