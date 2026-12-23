"""The Python versions of the C library functions must return the bits that glibc returns.

The digests were computed with glibc 2.39 (x86-64 with FMA) for the arguments generated here,
so this test checks every system against the C library of the reference results.
"""
import hashlib
import math
import random
import struct

import pytest

from crhmpy.core import libm

N = 4000


def _log_range(r, lo, hi):
    """Random number with a random sign and a binary exponent between lo and hi."""
    return math.ldexp(r.choice((-1.0, 1.0)) * (0.5 + 0.5 * r.random()), r.randint(lo, hi))


ARGS = {
    "exp": [lambda r: (60.0 * r.random() - 30.0,), lambda r: (1000.0 * r.random() - 500.0,),
            lambda r: (_log_range(r, -60, 3),)],
    "log": [lambda r: (abs(_log_range(r, -900, 900)),), lambda r: (0.9 + 0.2 * r.random(),),
            lambda r: (1e-9 + 50.0 * r.random(),)],
    "log10": [lambda r: (abs(_log_range(r, -900, 900)),), lambda r: (1e-9 + 60.0 * r.random(),)],
    "pow": [lambda r: (1e-9 + 2.0 * r.random(), 40.0 * r.random() - 20.0), lambda r: (200.0 + 120.0 * r.random(), 4.0),
            lambda r: (10.0, 60.0 * r.random() - 30.0), lambda r: (-1e-9 - 9.0 * r.random(), float(r.randint(-9, 9))),
            lambda r: (abs(_log_range(r, -20, 20)), 16.0 * r.random() - 8.0)],
    "sin": [lambda r: (14.0 * r.random() - 7.0,), lambda r: (2e5 * r.random() - 1e5,), lambda r: (_log_range(r, -40, 0),)],
    "cos": [lambda r: (14.0 * r.random() - 7.0,), lambda r: (2e5 * r.random() - 1e5,), lambda r: (_log_range(r, -40, 0),)],
    "acos": [lambda r: (2.0 * r.random() - 1.0,), lambda r: (_log_range(r, -60, -1),),
             lambda r: (math.copysign(1.0 - abs(_log_range(r, -50, -4)), r.random() - 0.5),)],
    "atan": [lambda r: (6.0 * r.random() - 3.0,), lambda r: (_log_range(r, -40, 56),)],
}
GLIBC = {
    "exp": "0b1b6692da7c2855",
    "log": "d8e0cf2f652e0a31",
    "log10": "5ff293954b596d8a",
    "pow": "0725290ebcf04caf",
    "sin": "15be29bfe193187b",
    "cos": "a19120f639879eaf",
    "acos": "32a625c4946820f3",
    "atan": "0b740fcb782a670b",
}


def digest(name, f):
    r = random.Random(name)
    values = [f(*make(r)) for make in ARGS[name] for _ in range(N)]
    return hashlib.sha256(struct.pack(f"<{len(values)}d", *values)).hexdigest()[:16]


@pytest.mark.parametrize("name", ARGS)
def test_same_bits_as_glibc(name):
    assert digest(name, getattr(libm, name)) == GLIBC[name]             # the one crhmpy uses here
    assert digest(name, getattr(libm, "_" + name)) == GLIBC[name]       # with FMA
    if hasattr(libm, f"_{name}_fast"):                                  # without FMA instructions
        assert digest(name, getattr(libm, f"_{name}_fast")) == GLIBC[name]


def test_fma_rounds_once():
    r = random.Random(1)
    for _ in range(3000):
        a, b = _log_range(r, -30, 30), _log_range(r, -30, 30)
        c = -a * b * (1.0 + _log_range(r, -60, -1))
        assert libm.fma(a, b, c) == libm._fma_exact(a, b, c)


@pytest.mark.parametrize("name, args, error", [("log", (0.0,), ValueError), ("log", (-1.0,), ValueError),
                                               ("pow", (-2.0, 0.5), ValueError), ("pow", (0.0, -1.0), ValueError),
                                               ("exp", (1000.0,), OverflowError), ("acos", (1.5,), ValueError)])
def test_same_errors_as_math(name, args, error):
    for f in (getattr(math, name), getattr(libm, name), getattr(libm, "_" + name),
              getattr(libm, f"_{name}_fast")):
        with pytest.raises(error):
            f(*args)


def test_special_values():
    assert libm._exp(0.0) == 1.0 and libm._exp(-math.inf) == 0.0 and libm._exp(-800.0) == 0.0
    assert libm._pow(0.0, 0.0) == 1.0 and libm._pow(0.0, 2.0) == 0.0 and libm._pow(5.0, 0.0) == 1.0
    assert [math.copysign(1.0, libm.pow(z, 3.0)) for z in (0.0, -0.0)] == [1.0, -1.0]
    assert libm._log(1.0) == 0.0 and libm._log(math.inf) == math.inf
    assert libm._acos(1.0) == 0.0 and libm._acos(-1.0) == math.pi
    assert math.isnan(libm._exp(math.nan)) and math.isnan(libm._log(math.nan)) and math.isnan(libm._pow(math.nan, 2.0))
