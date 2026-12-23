"""Snow accumulation, blowing snow and energy-budget snowmelt modules.

Translated from crhmcode 72c845a9 (GPL-3.0):

* ``NO_pbsm`` - ``modules/coremodules/ClassNO_pbsm.cpp`` ("11/20/17"):
  accumulates ``net_snow`` into ``SWE``; no transport, no sublimation.
* ``pbsm``    - ``modules/coremodules/Classpbsm.cpp`` ("11/20/17"),
  variations 0-3: Prairie Blowing Snow Model (Pomeroy and Li 1999),
  with ``Pbsm``, ``Sum``, ``ProbabilityThresholdNew`` and ``SWEfromDepth``
  from ``core/GlobalDll.h``, and the drift redistribution between HRUs
  (``distrib``).
* ``ebsm``    - ``modules/coremodules/Classebsm.cpp`` ("01/18/16"),
  variations 0-3: daily energy-budget snowmelt for the Canadian Prairies.

The code of all three modules is identical in modern crhmcode a41bf5af
(licence header only), so both compatibility modes use it.

Arithmetic follows the C++ expression by expression: left-to-right
evaluation, ``float`` literals with their float32 values (``f32``), ``long``
parameters (``N_S``, ``inhibit_*``) truncated, per-HRU C library
``exp/log/pow``.

Upstream behaviour reproduced on purpose:

* pbsm and NO_pbsm write the **parameter** ``inhibit_evap`` (``SWE > 0``).
  CRHM merges identical parameters of different modules into one shared
  parameter (``CRHMmain::SqueezeParams``), so other modules (CanopyClearing,
  evap, Soil...) see the change; the engine reproduces the merge.
* In pbsm the probability wind ``Uten_Prob`` uses
  ``min(0, Ustar - Ustn)``, which is never positive, so with standing
  vegetation (``E_StubHt > 0.01``) the probability loops do not run.
* In the drift redistribution the variable ``transport`` keeps its value from
  an earlier HRU or group when the last HRU of a group is full.
"""
from __future__ import annotations

import math

import numpy as np

from ..core import libm
from ..core.cxx import f32, sqr
from .base import Context, Module, ParamDecl
from .canopy import _div, _log, _pow, depth_of_snow
from .obs import estar_s

ORG, V1, V2, V3 = 0, 1, 2, 3

# core/Common/PBSM_constants.h
P_rho = 1.23
P_Qstar = 120.0
P_M = 18.01
P_R = 8313.0
P_LATH = 2.838E6
P_DICE = 900.0
P_ZD = 0.3
P_XD = 300.0
P_g = 9.80
P_Beta = 170.0
P_C1 = 2.8
P_C2 = 1.6
P_C3 = 4.2
P_KARMAN = 0.4
P_KARMAN2 = 0.16

_f1295 = f32(1.295)
_f1633 = f32(163.3)
_f206e5 = f32(2.06e-5)
_f175 = f32(1.75)
_f61115 = f32(611.15)
_f22452 = f32(22.452)
_f003697 = f32(0.03697)
_f002264 = f32(0.02264)
_f005628 = f32(0.05628)
_fm0544 = f32(-0.544)
_fm155 = f32(-1.55)
_f162926 = f32(162.926)
_f12 = f32(1.2)
_f000613 = f32(0.00613)
_fm0258 = f32(-0.258)
_f30em6 = f32(30E-6)
_f11e7 = f32(1.1e7)
_f18 = f32(1.8)
_f00106 = f32(0.0106)
_f136 = f32(1.36)
_f188em5 = f32(1.88e-5)
_f179 = f32(1.79)
_f0606 = f32(0.606)
_f1333 = f32(1.333)


def swe_from_depth(d: float) -> float:
    """SWEfromDepth (GlobalDll.h): SWE (mm) from snow depth (m)."""
    if d > 0.6:
        return 4.5608 * d * 100.0 - 128.06
    if d > 0.0205:
        return 2.39 * d * 100.0 + 2.05
    return d


def probability_threshold_new(SWE, t, Uten_Prob, Snow, SnowAge, DrySnow, Freq):
    """ProbabilityThresholdNew (GlobalDll.h).

    Returns (Probability, Threshold, SnowAge, DrySnow)."""
    Wind = 0.0
    Probability = 0.0
    Threshold = 0.0
    if SWE <= 0.0:
        DrySnow = 0
        SnowAge = 0.0
        Threshold = 9.43 + 0.18 * t + 0.0033 * sqr(t)
    elif Snow != 0 and t < 0.0:
        DrySnow = 1
        SnowAge = 24.0 / Freq
        Mean = 0.365 * t + 0.00706 * sqr(t) + 0.91 * _log(SnowAge) + 11.0
        Variance = 0.145 * t + 0.00196 * sqr(t) + 4.23
        while Wind <= Uten_Prob and Uten_Prob >= 3.0:
            Wind = Wind + 0.1
            c = (-sqr(Wind - Mean)) / (2.0 * sqr(Variance))
            Probability = Probability + (1.0 / (Variance * 2.5055)) * (libm.exp(c)) * 0.1
        Threshold = 9.43 + 0.18 * t + 0.0033 * sqr(t)
    elif t < 0.0 and DrySnow:
        SnowAge = SnowAge + 24.0 / Freq
        Mean = 0.365 * t + 0.00706 * sqr(t) + 0.91 * _log(SnowAge) + 11.0
        Variance = 0.145 * t + 0.00196 * sqr(t) + 4.23
        while Wind <= Uten_Prob and Uten_Prob >= 3.0:
            Wind = Wind + 0.1
            c = (-sqr(Wind - Mean)) / (2.0 * sqr(Variance))
            Probability = Probability + (1.0 / (Variance * 2.5055)) * (libm.exp(c)) * 0.1
        Threshold = 9.43 + 0.18 * t + 0.0033 * sqr(t)
    elif t >= 0.0 or not DrySnow:
        DrySnow = 0
        SnowAge = 0.0
        Mean = 21.0
        Variance = 7.0
        while Wind <= Uten_Prob and Uten_Prob > 7.0:
            Wind = Wind + 0.1
            c = (-sqr(Wind - Mean)) / (2.0 * sqr(Variance))
            Probability = Probability + (1.0 / (Variance * 2.5055)) * (libm.exp(c)) * 0.1
        Threshold = 9.9
    return Probability, Threshold, SnowAge, DrySnow


def _sum(TQsalt, TQsusp, SBsum, SBsalt, Interval):
    """Sum (GlobalDll.h): interval drift (kg/m-width) and sublimation (mm)."""
    if (SBsum + SBsalt) >= 0.0:
        SublH = 0.0
    else:
        SublH = (SBsum + SBsalt) * (-1E+3)
    DriftH = TQsalt + TQsusp
    SublH = SublH * Interval * 3600 * 24 / 1000.0
    DriftH = DriftH * Interval * 3600 * 24
    return DriftH, SublH


def pbsm_kernel(E_StubHt, Uthr, t, u, rh, Fetch, N_S, A_S, Interval):
    """Pbsm (GlobalDll.h): blowing-snow transport and sublimation for one HRU.

    ``N_S`` is a C++ ``long``.  Returns (DriftH, SublH)."""
    Zstb = 0.005 * N_S * A_S * E_StubHt * 100.0
    Lambda = N_S * A_S * E_StubHt
    Sigma = (math.pi * A_S) / (4.0 * E_StubHt)
    TQsalt = 0.0
    TQsum = 0.0
    SBsalt = 0.0
    SBsum = 0.0
    Temp = t + 273.0
    if Temp < 0.0 or u < 1.0 or rh < 0.01:
        return 0.0, 0.0
    if rh >= 1.0:
        rh = rh / 100.0
    Lamb = 0.000076843 * Temp + 0.003130762
    Diff = _f206e5 * libm.pow(Temp / 273.0, _f175)
    B = P_LATH * P_M / (P_R * Temp) - 1.0
    Es = _f61115 * libm.exp(_f22452 * (Temp - 273.0) / Temp)
    SvDens = (Es * P_M) / (P_R * Temp)
    Sigma2 = rh - 1.0
    if u > Uthr:
        Usthr = _f003697 * Uthr
        Ustar = _f002264 * libm.pow(u, _f1295)
        if E_StubHt > 0.0001:
            RauTerm = 1.0 / ((1.0 - Sigma * Lambda) * (1.0 + P_Beta * Lambda))
        else:
            RauTerm = 1.0
        Hsalt = P_C2 / (2.0 * P_g) * sqr(Ustar)
        Nsalt = 2.0 * P_rho / (P_C2 * P_C3 * Ustar) * (RauTerm - sqr(Usthr) / sqr(Ustar))
        if Nsalt <= 0.0:
            return _sum(TQsalt, TQsum, SBsum, SBsalt, Interval)
        TQsalt = P_C1 * P_rho * Usthr / (P_g * P_C3 * Ustar) * (sqr(Ustar) * RauTerm - sqr(Usthr))
        Mpr = 100E-6
        Htran = 0.9 * math.pi * sqr(Mpr) * P_Qstar
        Alpha = 5.0
        SigmaZ = Sigma2 * (1.019 + 0.027 * _log(Hsalt))
        if SigmaZ > -0.01:
            SigmaZ = -0.01
        Vsalt = 0.6325 * Ustar + 2.3 * Usthr
        Reyn = (2.0 * Mpr * Vsalt) / 1.88E-5
        Nuss = 1.79 + 0.606 * math.sqrt(Reyn)
        A = Lamb * Temp * Nuss
        C = 1.0 / (Diff * SvDens * Nuss)
        DmDt = ((2.0 * math.pi * Mpr * SigmaZ) - (Htran * B / A)) / ((P_LATH * B / A) + C)
        Mpm = 4.0 / 3.0 * math.pi * P_DICE * Mpr * sqr(Mpr) * (1.0 + 3.0 / Alpha + 2.0 / sqr(Alpha))
        Vs = DmDt / Mpm
        SBsalt = Vs * Nsalt * Hsalt
        Zr = 0.05628 * Ustar
        Alpha = 15.0
        Inc = 0.0001
        TQsum = 0.0
        SBsum = 0.0
        p_ref = _pow(_f005628 * Ustar, _fm0544)
        Z = Zr + Inc
        while Z <= 0.15:
            Nz = 0.8 * libm.exp(-1.55 * (p_ref - _pow(Z, _fm0544)))
            if Nz <= Nsalt:
                break
            Z = Z + Inc
        Lb = Z + Inc
        Z = Lb
        Inc = 0.001
        Bd = 1.0
        Bound = P_ZD + (P_KARMAN2 * (Fetch - P_XD) * _pow(_log(Bd * _f162926 / sqr(Ustar))
                                                         * _log(P_ZD * _f162926 / sqr(Ustar)), -0.5))
        while abs(Bound - Bd) > 0.001:
            Bd = Bound
            Bound = P_ZD + (P_KARMAN2 * (Fetch - P_XD) * _pow(_log(Bd * _f162926 / sqr(Ustar))
                                                             * _log(P_ZD * _f162926 / sqr(Ustar)), -0.5))
        restart = True
        while restart:                       # label Twenty
            restart = False
            H = Z + Inc
            while H <= Bound:
                Nh = 0.8 * libm.exp(_fm155 * (p_ref - _pow(H, _fm0544)))
                Nz = Nh
                UstarZ = Ustar * _pow(_f12 / (_f12 + Nz), 0.5)
                Uz = (UstarZ / P_KARMAN) * _log(H / ((_f000613 * sqr(Ustar)) + Zstb))
                if Uz > 0:
                    Mpr = 4.6e-5 * _pow(H, _fm0258)
                    if H >= 5.0:
                        Mpr = _f30em6
                    Htran = 0.9 * math.pi * sqr(Mpr) * P_Qstar
                    Alpha = 4.08 + 12.6 * H
                    if H >= 1.5:
                        Alpha = 25.0
                    SigmaZ = Sigma2 * (1.019 + 0.027 * _log(H))
                    if SigmaZ > -0.01:
                        SigmaZ = -0.01
                    Omega = _f11e7 * _pow(Mpr, _f18)
                    Vsusp = Omega + _f00106 * _pow(Uz, _f136)
                    Reyn = (2.0 * Mpr * Vsusp) / _f188em5
                    Nuss = _f179 + _f0606 * math.sqrt(Reyn)
                    A = Lamb * Temp * Nuss
                    C = 1.0 / (Diff * SvDens * Nuss)
                    DmDt = ((2.0 * math.pi * Mpr * SigmaZ) - (Htran * B / A)) / ((P_LATH * B / A) + C)
                    Mpm = _f1333 * math.pi * P_DICE * sqr(Mpr) * Mpr * (1.0 + 3.0 / Alpha + 2.0 / sqr(Alpha))
                    Vs = DmDt / Mpm
                    Sbz = Vs * Nz * Inc
                    SBsum = SBsum + Sbz
                    Qz = Nz * Uz * Inc
                    if H >= 5.0:
                        Qz = 0.0
                    TQsum = TQsum + Qz
                    if Nz >= 1e-5:
                        if (H - Inc) >= 0.5 and H < 0.6:
                            Inc = 0.1
                            Z = 0.5
                            restart = True
                            break
                    else:
                        return _sum(TQsalt, TQsum, SBsum, SBsalt, Interval)
                else:
                    return _sum(0.0, 0.0, 0.0, 0.0, Interval)
                H = H + Inc
    return _sum(TQsalt, TQsum, SBsum, SBsalt, Interval)


class NoPbsm(Module):
    name = "NO_pbsm"
    upstream = "modules/coremodules/ClassNO_pbsm.cpp"
    upstream_version = "11/20/17"
    params = (
        ParamDecl("basin_area", 3, 1e-6, 1e9, "(km^2)", dim="basin"),
        ParamDecl("hru_area", 1, 1e-6, 1e9, "(km^2)"),
        ParamDecl("inhibit_evap", 0, 0, 1, "()", integer=True),
    )
    outputs = ("SWE", "cumSno", "snowdepth")

    def init(self, ctx: Context) -> None:
        for k in self.outputs:
            ctx.state[k] = np.zeros(ctx.nhru)

    def run(self, ctx: Context) -> None:
        st = ctx.state
        SWE, cumSno, depth = st["SWE"], st["cumSno"], st["snowdepth"]
        net_snow = st["net_snow"]
        inhibit = self.p["inhibit_evap"]
        for hh in range(ctx.nhru):
            if net_snow[hh] > 0.0:
                SWE[hh] = SWE[hh] + net_snow[hh]
                cumSno[hh] = cumSno[hh] + net_snow[hh]
            if SWE[hh] > 0.0:
                inhibit[hh] = 1
                depth[hh] = depth_of_snow(SWE[hh])
            else:
                inhibit[hh] = 0
                depth[hh] = 0


class Pbsm(Module):
    name = "pbsm"
    upstream = "modules/coremodules/Classpbsm.cpp"
    upstream_version = "11/20/17"
    variations = (0, 1, 2, 3)
    params = (
        ParamDecl("fetch", 1000.0, 300.0, 10000.0, "(m)"),
        ParamDecl("Ht", 0.1, 0.001, 100.0, "(m)", default_values=(0.1, 0.25, 1.0)),
        ParamDecl("distrib", 0.0, -10.0, 10.0, "()", default_values=(0.0, 1.0)),
        ParamDecl("N_S", 320, 1, 500, "(1/m^2)", integer=True),
        ParamDecl("A_S", 0.003, 0.0, 2.0, "(m)"),
        ParamDecl("basin_area", 3, 1e-6, 1e9, "(km^2)", dim="basin"),
        ParamDecl("hru_area", 1, 1e-6, 1e9, "(km^2)"),
        ParamDecl("inhibit_evap", 0, 0, 1, "()", integer=True),
        ParamDecl("inhibit_bs", 0, 0, 1, "()", integer=True),
        ParamDecl("inhibit_subl", 0, 0, 1, "()", integer=True),
    )
    params_v23 = (
        ParamDecl("u_D", 1.0, 0.5, 2.0, "()"),
        ParamDecl("Drift_offset", 0.0, 0.0, 100.0, "()"),
        ParamDecl("Drift_slope", 1.0, 0.5, 2.0, "()"),
        ParamDecl("Subl_offset", 0.0, 0.0, 100.0, "()"),
        ParamDecl("Subl_slope", 1.0, 0.5, 2.0, "()"),
    )
    outputs = ("SWE", "Subl", "Drift", "DriftH", "SublH", "cumSubl", "cumDrift", "cumDriftIn",
               "DrySnow", "SnowAge", "cumSno", "Prob", "snowdepth", "rain_on_snow", "cumrain_on_snow")
    basin_outputs = ("BasinSnowLoss", "cumBasinSnowLoss", "cumBasinSnowGain")

    def __init__(self, variation=0, param_values=None, compat="historical"):
        if variation in (V2, V3):
            self.params = self.params + self.params_v23
        super().__init__(variation, param_values, compat)

    def init(self, ctx: Context) -> None:
        n = ctx.nhru
        st, p = ctx.state, self.p
        for k in self.outputs:
            st[k] = np.zeros(n)
        for k in self.basin_outputs:
            st[k] = np.zeros(1)
        self.SWE_Init = np.zeros(n)
        Ht, distrib = p["Ht"], p["distrib"]
        for hh in range(n):
            if hh > 0 and Ht[hh] < Ht[hh - 1] and distrib[hh - 1] > 0:
                ctx.warn(f"'{self.name} (pbsm)' vegetation heights not in ascending order.")
        self.hru_basin = [p["hru_area"][hh] / p["basin_area"][0] for hh in range(n)]

    def run(self, ctx: Context) -> None:
        st, p = ctx.state, self.p
        n = ctx.nhru
        F = ctx.Freq
        Interval = 1.0 / F
        var = self.variation
        SWE = st["SWE"]
        net_snow, net_rain = st["net_snow"], st["net_rain"]
        hru_t, hru_rh, newsnow = st["hru_t"], st["hru_rh"], st["hru_newsnow"]
        u_src = st["hru_u"] if var in (ORG, V2) else st["hru_Uadjust"]
        Drift, Subl, DriftH, SublH, Prob = st["Drift"], st["Subl"], st["DriftH"], st["SublH"], st["Prob"]
        cumSno, cumDrift, cumSubl, cumDriftIn = st["cumSno"], st["cumDrift"], st["cumSubl"], st["cumDriftIn"]
        SnowAge, DrySnow = st["SnowAge"], st["DrySnow"]
        ros, cumros = st["rain_on_snow"], st["cumrain_on_snow"]
        Ht, N_S, A_S, fetch, distrib = p["Ht"], p["N_S"], p["A_S"], p["fetch"], p["distrib"]
        inhibit_bs, inhibit_subl = p["inhibit_bs"], p["inhibit_subl"]
        hb = self.hru_basin
        transport = 0.0
        if ctx.getstep() == 1:
            self.SWE_Init[:] = SWE

        for hh in range(n):
            if net_snow[hh] > 0.0:
                SWE[hh] = SWE[hh] + net_snow[hh]
                cumSno[hh] = cumSno[hh] + net_snow[hh]
            hru_u_ = float(u_src[hh])
            if var in (V2, V3):
                hru_u_ = p["u_D"][hh] * hru_u_
            Drift[hh] = 0.0
            Subl[hh] = 0.0
            DriftH[hh] = 0.0
            SublH[hh] = 0.0
            Prob[hh] = 0.0
            if SWE[hh] > 0.0 and net_rain[hh] > 0.0:
                ros[hh] = net_rain[hh]
                cumros[hh] += net_rain[hh]
            if SWE[hh] > 0.0 and not inhibit_bs[hh]:
                E_StubHt = Ht[hh] - depth_of_snow(SWE[hh])
                if E_StubHt < 0.0001:
                    E_StubHt = 0.0001
                Ustar = 0.02264 * _pow(hru_u_, _f1295)
                nS = float(int(N_S[hh]))
                if E_StubHt > 0.01:
                    Znod = (sqr(Ustar) / _f1633) + 0.5 * nS * E_StubHt * A_S[hh]
                    Lambda = nS * A_S[hh] * E_StubHt
                    Ustn = Ustar * math.sqrt((P_Beta * Lambda) / (1.0 + P_Beta * Lambda))
                    Uten_Prob = (_log(10.0 / Znod)) / P_KARMAN * min(0.0, Ustar - Ustn)
                else:
                    Uten_Prob = hru_u_
                pr, Ut, SnowAge[hh], dry = probability_threshold_new(
                    SWE[hh], hru_t[hh], Uten_Prob, int(newsnow[hh]), SnowAge[hh], int(DrySnow[hh]), F)
                DrySnow[hh] = dry
                Prob[hh] = pr
                if Prob[hh] > 0.001:
                    Ut = Ut * 0.8
                    DriftH[hh], SublH[hh] = pbsm_kernel(E_StubHt, Ut, hru_t[hh], hru_u_, hru_rh[hh], fetch[hh],
                                                        nS, A_S[hh], Interval)
                    if var in (V2, V3):
                        DriftH[hh] = p["Drift_offset"][hh] + DriftH[hh] * p["Drift_slope"][hh]
                        SublH[hh] = p["Subl_offset"][hh] + SublH[hh] * p["Subl_slope"][hh]
                    Drift[hh] = DriftH[hh] * Prob[hh] / fetch[hh]
                    if not inhibit_subl[hh]:
                        Subl[hh] = SublH[hh] * Prob[hh]
                    if Drift[hh] + Subl[hh] > SWE[hh]:
                        Subl[hh] = SWE[hh] * Subl[hh] / (Subl[hh] + Drift[hh])
                        Drift[hh] = SWE[hh] - Subl[hh]
                    cumDrift[hh] = cumDrift[hh] + Drift[hh]
                    cumSubl[hh] = cumSubl[hh] + Subl[hh]
                    SWE[hh] = SWE[hh] - Subl[hh] - Drift[hh]

        # distribute drift
        BSL, cumBSL, cumBSG = st["BasinSnowLoss"], st["cumBasinSnowLoss"], st["cumBasinSnowGain"]
        if distrib[0] > 0.0:
            Drft = Drift[0] * distrib[0]
            SWE[0] += Drft
            cumDriftIn[0] += Drft
            cumBSG[0] += Drft * hb[0]
        BSL[0] = 0.0
        LastN = 0
        if not inhibit_bs[0] and n == 1:
            BSL[0] = Drift[0]
            cumBSL[0] += BSL[0]
        for nn in range(LastN, n):
            if distrib[nn] >= 0.0 and nn + 1 < n:
                continue
            SumDrift = 0.0
            for hhh in range(LastN, nn):
                SumDrift += Drift[hhh] * hb[hhh]
            if SumDrift > 0.0:
                for hh in range(LastN + 1, nn + 1):
                    SWE_Max = swe_from_depth(Ht[hh])
                    if hh == nn:
                        if distrib[nn] > 0:
                            In = SumDrift / hb[hh]
                            if SWE_Max > SWE[hh] + In:
                                SWE[hh] += In
                                cumDriftIn[hh] += In
                                transport = 0.0
                            elif SWE_Max > SWE[hh]:
                                cumDriftIn[hh] += (SWE_Max - SWE[hh])
                                transport -= (In - (SWE_Max - SWE[hh])) * hb[hh]
                                SWE[hh] += SWE_Max - SWE[hh]
                            else:
                                transport = SumDrift
                        elif distrib[nn] < 0:
                            SWE[hh] += SumDrift / hb[hh]
                            cumDriftIn[hh] += SumDrift / hb[hh]
                            transport = 0.0
                        else:
                            transport = SumDrift
                        BSL[0] += (transport + Drift[hh] * hb[hh])
                        cumBSL[0] += (transport + Drift[hh] * hb[hh])
                    elif SWE_Max > SWE[hh] and distrib[hh] > 0.0:
                        total = 0.0
                        for jj in range(hh, nn + 1):
                            total += abs(distrib[jj])
                        transport = SumDrift * abs(distrib[hh]) / total / hb[hh]
                        if SWE_Max > SWE[hh] + transport:
                            SWE[hh] += transport
                        else:
                            transport = SWE_Max - SWE[hh]
                            SWE[hh] = SWE_Max
                        SumDrift -= transport * hb[hh]
                        cumDriftIn[hh] += transport
            LastN = nn + 1

        inhibit = p["inhibit_evap"]
        depth = st["snowdepth"]
        for hh in range(n):
            if SWE[hh] > 0.0:
                inhibit[hh] = 1
                depth[hh] = depth_of_snow(SWE[hh])
            else:
                inhibit[hh] = 0
                depth[hh] = 0.0


class Ebsm(Module):
    name = "ebsm"
    upstream = "modules/coremodules/Classebsm.cpp"
    upstream_version = "01/18/16"
    variations = (0, 1, 2, 3)
    params = (
        ParamDecl("delay_melt", 0, 0, 366, "()", integer=True),
        ParamDecl("Qe_subl_from_SWE", 0, 0, 1, "()", integer=True),
        ParamDecl("basin_area", 3, 1e-6, 1e9, "(km^2)", dim="basin"),
        ParamDecl("hru_area", 1, 1e-6, 1e9, "(km^2)"),
    )
    params_v0 = (
        ParamDecl("tfactor", 0.0, 0.0, 10.0, "(mm/d*C)"),
        ParamDecl("nfactor", 0.0, 0.0, 10.0, "(mm*m^2/MJ)"),
        ParamDecl("Use_QnD", 0, 0, 1, "()", integer=True),
    )
    outputs = ("snowmeltD", "cumsnowmelt", "LW_ebsm", "u_ebsm", "Qmelt", "Qn_ebsm", "Qh_ebsm", "Qe_ebsm",
               "Qe_subl", "cumQe_subl", "Qp_ebsm", "LWmax", "net_rainD")

    def __init__(self, variation=0, param_values=None, compat="historical"):
        if variation == ORG:
            self.params = self.params + self.params_v0
        super().__init__(variation, param_values, compat)

    def init(self, ctx: Context) -> None:
        n = ctx.nhru
        st = ctx.state
        for k in self.outputs:
            st[k] = np.zeros(n)
        if self.variation in (V1, V2):
            st["Qnsn_Acc"] = np.zeros(n)
        obsset = ctx.obsset
        self.has_QnD = self.variation in (ORG, V3) and obsset is not None and "QnD" in obsset
        if self.variation == V2 and (obsset is None or "Qnsn" not in obsset):
            raise ValueError("Observation: 'Qnsn', not in Data file. Requested by 'ebsm'")
        if self.variation == V3 and not self.has_QnD:
            raise ValueError("Observation: 'QnD', not in Data file. Requested by 'ebsm'")
        if self.variation == ORG:
            for hh in range(n):
                if self.p["nfactor"][hh] != 0.0 and not self.has_QnD:
                    raise ValueError("ebsm: nfactor > 0.0 with observation 'QnD' not defined!")

    def run(self, ctx: Context) -> None:
        st, p = ctx.state, self.p
        n = ctx.nhru
        F = ctx.Freq
        var = self.variation
        nstep = ctx.getstep() % F
        net_rain, net_rainD = st["net_rain"], st["net_rainD"]
        Qnsn = ctx.obs["Qnsn"](ctx) if var == V2 else None
        QnD = ctx.obs["QnD"](ctx) if self.has_QnD else None
        for hh in range(n):
            if nstep == 1 or F == 1:
                net_rainD[hh] = net_rain[hh]
                if var == V1:
                    st["Qnsn_Acc"][hh] = st["Qnsn_Var"][hh]
                elif var == V2:
                    st["Qnsn_Acc"][hh] = Qnsn[hh]
            else:
                net_rainD[hh] += net_rain[hh]
                if var == V1:
                    st["Qnsn_Acc"][hh] += st["Qnsn_Var"][hh]
                elif var == V2:
                    st["Qnsn_Acc"][hh] += Qnsn[hh]
        if not (nstep == 0 or F == 1):
            return
        SWE = st["SWE"]
        snowmeltD, cumsnowmelt = st["snowmeltD"], st["cumsnowmelt"]
        LW, u = st["LW_ebsm"], st["u_ebsm"]
        Qmelt, Qn, Qh, Qe = st["Qmelt"], st["Qn_ebsm"], st["Qh_ebsm"], st["Qe_ebsm"]
        Qe_subl, cumQe_subl, Qp, LWmax = st["Qe_subl"], st["cumQe_subl"], st["Qp_ebsm"], st["LWmax"]
        tmean, tmax, tmin = st["hru_tmean"], st["hru_tmax"], st["hru_tmin"]
        umean, rhmean = st["hru_umean"], st["hru_rhmean"]
        meltflag = st["meltflag"]
        jday = ctx.clock.julian_now()
        for hh in range(n):
            snowmeltD[hh] = 0.0
            Qmelt[hh] = 0.0
            Qn[hh] = 0.0
            Qh[hh] = 0.0
            Qe[hh] = 0.0
            Qe_subl[hh] = 0.0
            Qp[hh] = 0.0
            if SWE[hh] <= 0.0:
                LW[hh] = 0.0
                u[hh] = 0.0
            elif var == ORG and (p["tfactor"][hh] > 0.0 or p["nfactor"][hh] > 0.0) and meltflag[hh] == 1:
                if p["delay_melt"][hh] <= jday:
                    if QnD is not None:
                        if QnD[hh] > 0.0:
                            Qn[hh] = QnD[hh] * p["nfactor"][hh]
                    Qh[hh] = tmax[hh] * p["tfactor"][hh]
                    Qmelt[hh] = Qn[hh] + Qh[hh]
                    snowmeltD[hh] = Qmelt[hh]
                    if snowmeltD[hh] <= 0.0:
                        snowmeltD[hh] = 0.0
                    else:
                        if SWE[hh] > snowmeltD[hh]:
                            SWE[hh] = SWE[hh] - snowmeltD[hh]
                        else:
                            snowmeltD[hh] = SWE[hh]
                            SWE[hh] = 0.0
                        cumsnowmelt[hh] = cumsnowmelt[hh] + snowmeltD[hh]
            elif meltflag[hh] == 1 and p["delay_melt"][hh] <= jday:
                eamean = estar_s(tmean[hh]) * rhmean[hh] / 100.0
                if var == ORG:
                    if QnD is not None and p["Use_QnD"][hh]:
                        if QnD[hh] > 0.0:
                            Qn[hh] = QnD[hh]
                    else:
                        Qn[hh] = -0.53 + 0.47 * (st["QdroD"][hh] + st["QdfoD"][hh]) * \
                            (0.52 + _div(0.52 * st["hru_SunAct"][hh], st["SunMax"][hh])) * (1.0 - st["Albedo"][hh])
                elif var in (V1, V2):
                    Qn[hh] = st["Qnsn_Acc"][hh] * 0.0864 / F
                elif var == V3:
                    Qn[hh] = QnD[hh]
                Qh[hh] = -0.92 + 0.076 * umean[hh] + 0.19 * tmax[hh]
                Qe[hh] = 0.08 * (0.18 + 0.098 * umean[hh]) * (6.11 - eamean * 10.0)
                Qe_subl[hh] = Qe[hh] / 2.83
                if p["Qe_subl_from_SWE"][hh]:
                    if Qe_subl[hh] > SWE[hh]:
                        Qe_subl[hh] = SWE[hh]
                    cumQe_subl[hh] += Qe_subl[hh]
                    SWE[hh] = SWE[hh] - Qe_subl[hh]
                if net_rainD[hh] > 0.0:
                    Qp[hh] = net_rainD[hh] * tmean[hh] * 4.2 / 1000.0
                else:
                    Qp[hh] = 0.0
                if p["Qe_subl_from_SWE"][hh]:
                    Qmelt[hh] = Qn[hh] + Qh[hh] + Qp[hh]
                else:
                    Qmelt[hh] = Qn[hh] + Qh[hh] + Qe[hh] + Qp[hh]
                u[hh] = u[hh] + Qmelt[hh]
                LWmax[hh] = SWE[hh] * 0.05
                t_minus = tmin[hh]
                if t_minus > 0.0:
                    t_minus = 0.0
                umin = SWE[hh] * (2.115 + 0.00779 * t_minus) * t_minus / 1000.0
                if umin > u[hh]:
                    u[hh] = umin
                if u[hh] > 0.0:
                    melt = u[hh] / 316.8 * 1000.0
                    if melt + LW[hh] > LWmax[hh]:
                        snowmeltD[hh] = melt - (LWmax[hh] - LW[hh])
                        if snowmeltD[hh] > SWE[hh]:
                            snowmeltD[hh] = SWE[hh] + LW[hh]
                            SWE[hh] = 0.0
                            LW[hh] = 0.0
                        elif SWE[hh] > melt:
                            SWE[hh] = SWE[hh] - melt
                            LW[hh] = LWmax[hh]
                        else:
                            snowmeltD[hh] = SWE[hh] + LW[hh]
                            SWE[hh] = 0.0
                            LW[hh] = 0.0
                        cumsnowmelt[hh] = cumsnowmelt[hh] + snowmeltD[hh]
                    else:
                        LW[hh] = LW[hh] + melt
                        SWE[hh] = SWE[hh] - melt
                        snowmeltD[hh] = 0.0
                    u[hh] = 0.0
                else:
                    Qmelt[hh] = 0.0
                    snowmeltD[hh] = 0.0
                    if u[hh] < 0.0:
                        ref = -u[hh] / 333.5 * 1000.0
                        if LW[hh] > ref:
                            u[hh] = 0.0
                            SWE[hh] = SWE[hh] + ref
                            LW[hh] = LW[hh] - ref
                        else:
                            u[hh] = u[hh] + LW[hh] * 333.5 / 1000.0
                            SWE[hh] = SWE[hh] + LW[hh]
                            LW[hh] = 0.0
            else:
                if tmin[hh] < 0.0:
                    u[hh] = SWE[hh] * (2.115 + 0.00779 * tmin[hh]) * tmin[hh] / 1000.0
                if LW[hh] > 0.0:
                    u[hh] = u[hh] + LW[hh] * 333.5 / 1000.0
                    SWE[hh] = SWE[hh] + LW[hh]
                LW[hh] = 0.0
