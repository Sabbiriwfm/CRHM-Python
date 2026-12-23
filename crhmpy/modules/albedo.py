"""Translation of the CRHM ``albedo`` module.

Upstream: ``modules/coremodules/Classalbedo.cpp`` ("08/11/11"), crhmcode
72c845a9 (GPL-3.0). Estimates snow albedo during winter and the melt period
(Gray & Landine).

Reproduced as written upstream: the southern-hemisphere winter test
``jday > 117 || jday < 185`` is always true; the tolerance ``0.25 - 1e-5`` on
daily snowfall; integer ``winter``/``meltflag``/``newsnowcnt`` counters.
"""
from __future__ import annotations

import numpy as np

from .base import Context, Module, ParamDecl


class Albedo(Module):
    name = "albedo"
    upstream = "modules/coremodules/Classalbedo.cpp"
    upstream_version = "08/11/11"
    params = (
        ParamDecl("Albedo_bare", 0.17, 0.0, 1.0, "()"),
        ParamDecl("Albedo_snow", 0.85, 0.0, 1.0, "()"),
        ParamDecl("hru_lat", 51.317, -90.0, 90.0, "(deg)"),
    )
    outputs = ("Albedo", "meltflag", "winter", "net_snowD", "newsnowcnt")

    def init(self, ctx: Context) -> None:
        n = ctx.nhru
        st, p = ctx.state, self.p
        SWE = st["SWE"]
        st["Albedo"] = np.where(SWE > 5.0, p["Albedo_snow"], p["Albedo_bare"]).astype(float)
        st["winter"] = np.where(SWE > 5.0, 1.0, 0.0)
        st["net_snowD"] = np.zeros(n)
        st["meltflag"] = np.zeros(n)
        st["newsnowcnt"] = np.zeros(n)

    def run(self, ctx: Context) -> None:
        st, p = ctx.state, self.p
        F = ctx.Freq
        nstep = ctx.getstep() % F
        net_snow, net_snowD = st["net_snow"], st["net_snowD"]
        n = ctx.nhru
        for hh in range(n):
            if nstep == 1 or F == 1:
                net_snowD[hh] = net_snow[hh]
            else:
                net_snowD[hh] += net_snow[hh]
        if not (nstep == 0 or F == 1):
            return
        jday = ctx.clock.julian_now()
        A, winter, meltflag, cnt = st["Albedo"], st["winter"], st["meltflag"], st["newsnowcnt"]
        SWE = st["SWE"]
        bare, snow = p["Albedo_bare"], p["Albedo_snow"]
        for hh in range(n):
            south = p["hru_lat"][hh] < 0.0
            if (((not south) and (jday > 300 or jday < 2)) or (south and (jday > 117 or jday < 185))) \
                    and SWE[hh] > 5.0:
                winter[hh] = 1
                A[hh] = snow[hh]
        tmax, tmin, QdroD = st["hru_tmax"], st["hru_tmin"], st["QdroD"]
        newsnow = st["hru_newsnow"]
        for hh in range(n):
            meltflag[hh] = 0
            if newsnow[hh] > 0:
                cnt[hh] = 0
            else:
                cnt[hh] = cnt[hh] + 1
            if SWE[hh] <= 0.0:
                A[hh] = bare[hh]
                winter[hh] = 0
                meltflag[hh] = 0
                continue
            DR = 0.071
            if SWE[hh] > 60.0 and A[hh] > 0.65:
                DR = 0.015
            if SWE[hh] > 60.0 and A[hh] < 0.65:
                DR = 0.001
            epsilon = 1e-5
            if net_snowD[hh] > (0.25 - epsilon):
                A[hh] = A[hh] + net_snowD[hh] * 0.1 * 2.0
                if A[hh] > snow[hh]:
                    A[hh] = snow[hh]
                continue
            Qnc = -0.371 + 5.22 * QdroD[hh] * (1 - A[hh])
            if tmax[hh] < -6.0 and Qnc < 1.0:
                winter[hh] = 1
            if A[hh] <= bare[hh]:
                winter[hh] = 0
            if winter[hh] == 1:
                if cnt[hh] < 3:
                    A[hh] = A[hh] - 0.05
                    continue
                MT = -0.064 * jday + 6.69
                if tmin[hh] > -4.0 or (Qnc > 1.0 and tmax[hh] > 0.0) or (tmax[hh] > MT and Qnc > -0.5):
                    A[hh] = A[hh] - DR
                    if A[hh] < bare[hh]:
                        A[hh] = bare[hh]
                    meltflag[hh] = 1
                elif A[hh] > 0.65:
                    A[hh] = A[hh] - 0.006
            else:
                A[hh] = A[hh] - 0.02
                if A[hh] < bare[hh]:
                    A[hh] = bare[hh]
                meltflag[hh] = 1
