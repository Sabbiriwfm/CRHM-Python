import pytest
from crhmpy.core.timebase import Clock, decode_datetime, encode24, encode_datetime, julian


@pytest.mark.parametrize("ymd,dt", [((1953, 1, 1), 19360.0), ((1973, 1, 1), 26665.0),
                                    ((2000, 1, 1), 36526.0), ((1970, 1, 1), 25569.0), ((1930, 6, 15), 11124.0)])
def test_encode_matches_delphi_tdatetime(ymd, dt):
    assert encode_datetime(*ymd) == dt


def test_decode_roundtrip_hours():
    for y in (1912, 1949, 1965, 1973, 2004, 2030):
        for h in (0, 1, 13, 23):
            assert decode_datetime(encode_datetime(y, 3, 7, h, 0))[:4] == (y, 3, 7, h)


def test_encode24_is_next_midnight():
    assert encode24(1973, 1, 1, 24, 0) == encode_datetime(1973, 1, 2, 0, 0)


def test_julian_conventions():
    assert julian(encode_datetime(1973, 1, 1, 1, 0)) == 1
    assert julian(encode_datetime(1973, 12, 31, 12, 0)) == 365
    assert julian(encode_datetime(1976, 12, 31, 12, 0)) == 366
    # CRHM: 24:00 belongs to the next julian day
    assert julian(encode24(1973, 1, 1, 24, 0)) == 2


def test_clock_hourly_and_daily():
    c = Clock.for_run(encode_datetime(1973, 1, 1, 1), 24, encode_datetime(1973, 1, 1), encode_datetime(1973, 1, 3))
    steps = list(c.steps())
    assert len(steps) == 48 and c.getstep() == 48
    c.DTindx = c.DTmin
    assert decode_datetime(c.DTnow)[:4] == (1973, 1, 1, 1)
    d = Clock.for_run(encode_datetime(1973, 1, 1), 1, encode_datetime(1973, 1, 1), encode_datetime(1973, 1, 5))
    d.DTindx = d.DTmin
    assert decode_datetime(d.DTnow)[:3] == (1973, 1, 1)


def test_upstream_pre_1900_quirks_are_reproduced():
    # Values produced by compiling upstream StandardConverterUtility.cpp (TZ=UTC):
    # 1900 is mapped onto 1980 (a leap year), so dates from 1900-03-01 are one day
    # early relative to Delphi TDateTime, and 1899-12-30 encodes to -2 instead of 0.
    assert encode_datetime(1900, 3, 1, 13, 0) == pytest.approx(60.5416666667, abs=1e-9)
    assert encode_datetime(1899, 12, 30, 13, 0) == pytest.approx(-1.4583333333, abs=1e-9)
    assert encode_datetime(1952, 2, 29, 13, 0) == pytest.approx(19053.5416666667, abs=1e-9)
