"""CRHM time base: Delphi-style TDateTime, julian day and step counters.

Translated from upstream ``core/StandardConverterUtility.cpp`` (EncodeDateTime,
DecodeDateTime), ``core/ClassCRHM.cpp`` (julian, getstep), ``core/ClassData.cpp``
(Encode24, interval/frequency detection) and the run loop in
``core/CRHMmain.cpp``.  Upstream uses ``mktime``/``gmtime`` with a table of
decade offsets; the reference engine must therefore be run with ``TZ=UTC``.
This module reproduces the decade-offset algorithm, including its behaviour for
years before 1970, using UTC calendar arithmetic.
"""
from __future__ import annotations

import calendar
import math
import time
from dataclasses import dataclass

# StandardConverterUtility.h: {year shift, offset, calc-wrt year, lower bound}
DECADE_OFFSETS = (
    (80, -3652, 29219, 2),
    (60, 3654, 21915, 3654),
    (60, 3654, 21915, 7306),
    (40, 10959, 14610, 10959),
    (40, 10959, 14610, 14611),
    (20, 18264, 7305, 18264),
    (20, 18264, 7305, 21916),
    (0, 25569, 0, 25569),
)


def encode_datetime(year: int, month: int, day: int, hour: int = 0, minute: int = 0) -> float:
    """StandardConverterUtility::EncodeDateTime (UTC)."""
    indx = (year - 1900) // 10 if year >= 1900 else int((year - 1900) / 10)
    if indx > 7:
        indx = 7
    shift, offset = DECADE_OFFSETS[indx][0], DECADE_OFFSETS[indx][1]
    # mktime normalises out-of-range fields; timegm does the same.
    current = calendar.timegm((year + shift, month, day, hour, minute, 0, 0, 0, 0))
    return float(current) / 86400.0 + offset


def decode_datetime(dt: float):
    """StandardConverterUtility::DecodeDateTime -> (Y, M, D, h, min)."""
    indx = 7
    if dt < 25569:
        indx = 6
        while indx >= 0:
            if not (dt < DECADE_OFFSETS[indx][3]):
                break
            indx -= 1
    fix = int(_roundl((dt - DECADE_OFFSETS[indx][1]) * 86400.0))
    t = time.gmtime(fix)
    return t.tm_year - DECADE_OFFSETS[indx][0], t.tm_mon, t.tm_mday, t.tm_hour, t.tm_min


def _roundl(x: float) -> float:
    # C roundl: half away from zero
    return math.floor(x + 0.5) if x >= 0 else -math.floor(-x + 0.5)


def encode24(y: int, m: int, d: int, h: int, minute: int) -> float:
    """ClassData::Encode24: hour 24 means 00:00 of the following day."""
    if h == 24:
        return encode_datetime(y, m, d, 0, minute) + 1
    return encode_datetime(y, m, d, h, minute)


def julian(dt: float) -> int:
    """ClassCRHM.cpp julian(DT): INT(DT - EncodeDateTime(Y-1,12,31,0,0))."""
    y = decode_datetime(dt)[0]
    return int(dt - encode_datetime(y - 1, 12, 31, 0, 0))


def frequency_from_interval(dt1: float, dt2: float) -> int:
    """ClassData.cpp: Freq = (long)(1/Interval + 0.8*Interval) with Interval capped at 1."""
    interval = dt2 - dt1
    if interval > 1.0:
        interval = 1.0
    freq = int(1.0 / interval + 0.8 * interval)
    return freq


@dataclass
class Clock:
    """Run-loop counters (CRHMmain.cpp, ClassCRHM.cpp getstep)."""
    DTstart: float  # floor of first observation time
    Freq: int
    DTmin: int
    DTmax: int
    DTindx: int = 0

    @property
    def Interval(self) -> float:
        return 1.0 / self.Freq

    @property
    def DTnow(self) -> float:
        if self.Freq == 1:
            return self.DTstart + self.Interval * self.DTindx
        return self.DTstart + self.Interval * (self.DTindx + 1)

    def getstep(self) -> int:
        return self.DTindx - self.DTmin + 1

    def julian_now(self) -> int:
        return julian(self.DTnow)

    def steps(self):
        for i in range(self.DTmin, self.DTmax):
            self.DTindx = i
            yield i

    @classmethod
    def for_run(cls, first_obs_dt: float, freq: int, start_dt: float, end_dt: float) -> "Clock":
        dtstart = math.floor(first_obs_dt)
        dtmin = int((start_dt - dtstart) * freq)
        dtmax = int((end_dt - dtstart) * freq)
        return cls(DTstart=dtstart, Freq=freq, DTmin=dtmin, DTmax=dtmax, DTindx=dtmin)


def iso(dt: float) -> str:
    y, m, d, h, mi = decode_datetime(dt)
    return f"{y:d}-{m:02d}-{d:02d}T{h:02d}:{mi:02d}"
