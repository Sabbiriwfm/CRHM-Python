"""C++ numerical conventions needed to reproduce CRHM source arithmetic.

CRHM sources mix ``double`` variables with single-precision literals such as
``0.91f``.  In C++ such a literal is promoted to ``double`` *with its float32
value* (``0.91f == 0.9100000262260437``), so a faithful translation must use the
float32-rounded value, not the decimal value.  ``f32`` performs that rounding.

Constants below are copied from upstream ``core/GlobalDll.h``,
``core/CRHM_constants.h`` and ``core/Common.h`` (crhmcode, GPL-3.0).
"""
import math

import numpy as np


def f32(x: float) -> float:
    """Value of a C++ ``float`` literal after promotion to ``double``."""
    return float(np.float32(x))


def f32div(a: float, b: float) -> float:
    """Result of a pure float/float C++ expression such as ``1.0f/7.0f``."""
    return float(np.float32(np.float32(a) / np.float32(b)))


# core/GlobalDll.h
M_PI = math.pi
DEGtoRAD = M_PI / 180.0
DEGtoRAD365 = 2 * M_PI / 365.0
CalcFreq = 288
RADxxMIN = 2.0 * M_PI / CalcFreq
MINS_int = 24.0 * 60.0 / CalcFreq

# core/CRHM_constants.h
Cs = 1.28E+06
Cp = 1005.0
Rgas = 287.0
Tm = 273.15
Ls = 2.845e6
Lv = 2.50e6
Lf = 0.334e6
kappa = 0.4
sbc = 5.67E-8      # W/m^2/K^4
SB = 4.899e-09     # MJ/m^2/d/K^4
emiss = 0.985
emiss_c = 0.96
em = 0.622


def WtoMJ_D_mul(x):
    """Expansion of the textual macro ``x*WtoMJ_D`` (``#define WtoMJ_D 86400/1E6``).

    The macro is not parenthesised, so ``x*WtoMJ_D`` is evaluated as
    ``(x*86400)/1E6`` left to right.
    """
    return x * 86400 / 1E6


def sqr(x):
    return x * x


# ---------------------------------------------------------------------------
# C library transcendental functions, element by element.
#
# NumPy's vectorised ``power``/``exp``/``log``/``sin``... use their own SIMD
# implementations, which differ from the C library (glibc) in the last bit for
# a few percent of arguments.  CRHM calls the C library per HRU, so the
# translations use these wrappers (Python's ``math`` module calls the C
# library) to reproduce it bit for bit.  Domain and range errors return what
# C returns (NaN, +-inf) instead of raising.

def _c1(f):
    def g(x):
        try:
            return f(x)
        except (ValueError, OverflowError, ZeroDivisionError):
            with np.errstate(all="ignore"):
                return float(getattr(np, _NP[f])(np.float64(x)))
    return g


def _c2(f):
    def g(x, y):
        try:
            return f(x, y)
        except (ValueError, OverflowError, ZeroDivisionError):
            with np.errstate(all="ignore"):
                return float(np.power(np.float64(x), np.float64(y)))
    return g


_NP = {math.exp: "exp", math.log: "log", math.log10: "log10", math.sin: "sin", math.cos: "cos",
       math.acos: "arccos", math.asin: "arcsin", math.atan: "arctan", math.tan: "tan"}
_V = {}


def _vec(name, f, nin):
    u = np.frompyfunc(f, nin, 1)

    def h(*args):
        if all(np.ndim(a) == 0 for a in args):
            return f(*(float(a) for a in args))
        with np.errstate(all="ignore"):
            return np.asarray(u(*args), dtype=float)
    h.__name__ = name
    return h


cexp = _vec("cexp", _c1(math.exp), 1)
clog = _vec("clog", _c1(math.log), 1)
clog10 = _vec("clog10", _c1(math.log10), 1)
csin = _vec("csin", _c1(math.sin), 1)
ccos = _vec("ccos", _c1(math.cos), 1)
cacos = _vec("cacos", _c1(math.acos), 1)
cpow = _vec("cpow", _c2(math.pow), 2)
