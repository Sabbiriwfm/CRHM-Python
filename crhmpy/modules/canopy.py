"""Canopy and interception modules.

Translated from crhmcode 72c845a9 (GPL-3.0):

* ``intcp``          - ``modules/coremodules/ClassIntcp.cpp`` ("02/24/15")
* ``CanopyClearing`` - ``modules/coremodules/ClassCRHMCanopyClearing.cpp`` ("04/05/19"),
  variations 0-4, with ``Common::DepthofSnow`` and ``Common::Qs``.

Arithmetic follows the C++ expression by expression (left-to-right
evaluation, ``float`` literals as their float32 values, integer division in
``24*7*24/Global::Freq``), per HRU with the C library ``exp/log/pow``.

Upstream behaviour reproduced on purpose (see docs/MODULE_STATUS.md):

* ``Cc`` (canopy coverage) is used in the snow-interception branch *before* it
  is computed in the same step, i.e. the previous step's value (0 at start);
* ``Common::Qs(Pa, T1)`` is called with the temperature in kelvin in the
  snow-surface temperature (``Ts``) calculation;
* ``u_FHt`` uses ``log((Ht - 2/3*Zwind)/0.123*Zwind)`` exactly as written.

Compatibility modes: ``"historical"`` (72c845a9, default) and ``"modern"``
(a41bf5af): the modern code drops the gamma-distribution term from the ice
sphere mass ``Mpm``, replaces the unloading coefficient ``0.678/(4032/Freq)``
by ``-ln(0.678)/(168*Freq/24)`` and adds output ``pot_subl_cpy``.
"""
from __future__ import annotations

import math

import numpy as np

from ..core import cxx, libm
from ..core.cxx import f32, sqr
from .base import Context, Module, ParamDecl


def _div(a: float, b: float) -> float:
    """IEEE-754 double division (C++ semantics for 0 and inf)."""
    with np.errstate(divide="ignore", invalid="ignore"):
        return float(np.float64(a) / np.float64(b))


def _log(x: float) -> float:
    if x > 0.0:
        return libm.log(x)
    with np.errstate(divide="ignore", invalid="ignore"):
        return float(np.log(np.float64(x)))


def _pow(x: float, y: float) -> float:
    try:
        return libm.pow(x, y)
    except (ValueError, ZeroDivisionError, OverflowError):
        with np.errstate(all="ignore"):
            return float(np.power(np.float64(x), np.float64(y)))


def depth_of_snow(SWE: float) -> float:
    """Common::DepthofSnow - snow depth (m) from SWE (mm)."""
    if SWE > 2.05:
        if SWE <= 145.45:
            d = (SWE - 2.05) / 2.39
        else:
            d = (SWE + 128.06) / 4.5608
    else:
        d = 0.0
    return d / 100.0


def Qs(P: float, tc: float) -> float:
    """Common::Qs - saturation specific humidity (kg/kg); P in kPa."""
    if tc >= 0:
        es = 0.611213 * libm.exp(17.5043 * tc / (241.3 + tc))
    else:
        es = 0.611213 * libm.exp(22.4422 * tc / (272.186 + tc))
    return 0.622 * es / P


def pressure_kpa(elev: float) -> float:
    """101.3f*pow((293.0f-0.0065f*hru_elev)/293.0f, 5.26f)."""
    return f32(101.3) * libm.pow((293.0 - f32(0.0065) * elev) / 293.0, f32(5.26))


class Intcp(Module):
    """Open-environment substitute for a canopy: renames precipitation."""
    name = "intcp"
    upstream = "modules/coremodules/ClassIntcp.cpp"
    upstream_version = "02/24/15"
    params = (ParamDecl("basin_area", 3.0, 1e-6, 1e9, "(km^2)", dim="basin"),
              ParamDecl("hru_area", 1.0, 1e-6, 1e9, "(km^2)"))
    outputs = ("net_rain", "cumnet_rain", "net_snow", "cumnet_snow", "net_p", "intcp_evap")

    def init(self, ctx: Context) -> None:
        for k in self.outputs:
            ctx.state[k] = np.zeros(ctx.nhru)

    def run(self, ctx: Context) -> None:
        st = ctx.state
        st["net_p"] = st["hru_p"].copy()
        st["net_snow"] = st["hru_snow"].copy()
        st["net_rain"] = st["hru_rain"].copy()
        st["cumnet_rain"] = st["cumnet_rain"] + st["net_rain"]
        st["cumnet_snow"] = st["cumnet_snow"] + st["net_snow"]
        st["intcp_evap"] = np.zeros(ctx.nhru)


# PBSM_constants.h
_M = 18.01
_R = 8313.0
_DICE = 900.0


class CanopyClearing(Module):
    """All-season canopy/clearing module (Hedstrom & Pomeroy; Parviainen & Pomeroy; sparse Rutter)."""
    name = "CanopyClearing"
    upstream = "modules/coremodules/ClassCRHMCanopyClearing.cpp"
    upstream_version = "04/05/19"
    variations = (0, 1, 2, 3, 4)
    params = (
        ParamDecl("inhibit_evap", 0, 0, 1, "()", integer=True),
        ParamDecl("basin_area", 3.0, 1e-6, 1e9, "(km^2)", dim="basin"),
        ParamDecl("hru_area", 1.0, 1e-6, 1e9, "(km^2)"),
        ParamDecl("hru_elev", 637.0, 0.0, 100000.0, "(m)"),
        ParamDecl("Ht", 0.1, 0.001, 100.0, "(m)", default_values=(0.1, 0.25, 1.0)),
        ParamDecl("Zref", 1.5, 0.01, 100.0, "(m)"),
        ParamDecl("Zwind", 10.0, 0.01, 100.0, "(m)"),
        ParamDecl("Z0snow", 0.01, 0.0001, 0.01, "(m)"),
        ParamDecl("LAI", 2.2, 0.1, 20.0, "()"),
        ParamDecl("Sbar", 6.6, 0.0, 100.0, "(kg/m^2)"),
        ParamDecl("Zvent", 0.75, 0.0, 1.0, "()"),
        ParamDecl("unload_t", 1.0, -10.0, 20.0, "(C)"),
        ParamDecl("unload_t_water", 4.0, -10.0, 20.0, "(C)"),
        ParamDecl("CanopyClearing", 0, 0, 1, "()", integer=True),
        ParamDecl("Alpha_c", 0.1, 0.05, 0.2, "()"),
        ParamDecl("B_canopy", 0.038, 0.0, 0.2, "()"),
    )
    outputs = ("Ts", "Qnsn", "Qnsn_Var", "Qsisn", "Qsisn_Var", "Qlisn", "Qlisn_Var", "Qlosn",
               "k", "Tauc", "ra", "drip_cpy", "direct_rain", "net_rain", "cum_net_rain", "Subl_Cpy",
               "cum_Subl_Cpy", "Pevap", "rain_load", "Snow_load", "direct_snow", "SUnload",
               "SUnload_H2O", "cum_SUnload_H2O", "cum_SUnload", "net_snow", "cum_net_snow", "net_p",
               "u_FHt", "Cc", "intcp_evap", "cum_intcp_evap")

    def init(self, ctx: Context) -> None:
        n = ctx.nhru
        for k in self.outputs:
            ctx.state[k] = np.zeros(n)
        if self.compat == "modern":
            ctx.state["pot_subl_cpy"] = np.zeros(n)
        self.Pa = [pressure_kpa(e) for e in self.p["hru_elev"]]
        for h in range(n):
            if self.p["Ht"][h] > self.p["Zwind"][h]:
                ctx.warn(f"'{self.name} (CanopyClearing)' Vegetation height greater than wind reference "
                         "height, i.e. (Ht > Zwind)!")

    # Priestley-Taylor helpers (class methods in C++)
    @staticmethod
    def _delta(t):
        if t > 0.0:
            return 2504.0 * libm.exp(17.27 * t / (t + 237.3)) / sqr(t + 237.3)
        return 3549.0 * libm.exp(21.88 * t / (t + 265.5)) / sqr(t + 265.5)

    @staticmethod
    def _lambda(t):
        return 2.501 - 0.002361 * t

    @classmethod
    def _gamma(cls, Pa, t):
        return 0.00163 * Pa / cls._lambda(t)

    def run(self, ctx: Context) -> None:
        st, p = ctx.state, self.p
        F = ctx.Freq
        Interval = 1.0 / F
        v = self.variation
        Tm, sbc, emiss, emiss_c = cxx.Tm, cxx.sbc, cxx.emiss, cxx.emiss_c
        Rgas, kappa, Ls, Cp = cxx.Rgas, cxx.kappa, cxx.Ls, cxx.Cp
        if v in (0, 1):
            Qsi = ctx.obs["Qsi"](ctx)
        if v in (0, 2):
            Qli = ctx.obs["Qli"](ctx)
        o = {k: st[k] for k in self.outputs + (("pot_subl_cpy",) if self.compat == "modern" else ())}
        hru_t, hru_u, hru_rh = st["hru_t"], st["hru_u"], st["hru_rh"]
        hru_snow, hru_rain, hru_evap = st["hru_snow"], st["hru_rain"], st["hru_evap"]
        SolAng, Albedo, SWE = st["SolAng"], st["Albedo"], st["SWE"]
        one_m_vf_f = f32(1.0)
        for hh in range(ctx.nhru):
            if v == 0:
                Qsi_, Qli_ = Qsi[hh], Qli[hh]
            elif v == 1:
                Qsi_, Qli_ = Qsi[hh], st["QliVt_Var"][hh]
            elif v == 2:
                Qsi_, Qli_ = st["QsiS_Var"][hh], Qli[hh]
            elif v == 3:
                Qsi_, Qli_ = st["QsiS_Var"][hh], st["QliVt_Var"][hh]
            else:
                Qsi_, Qli_ = st["QsiA_Var"][hh], st["QliVt_Var"][hh]
            Qsi_, Qli_ = float(Qsi_), float(Qli_)
            for k in ("net_rain", "direct_rain", "drip_cpy", "intcp_evap", "net_snow", "direct_snow",
                      "SUnload", "SUnload_H2O", "Subl_Cpy"):
                o[k][hh] = 0.0
            t = float(hru_t[hh])
            T1 = t + Tm
            Ht, LAI = p["Ht"][hh], p["LAI"][hh]
            canopy = int(p["CanopyClearing"][hh]) == 0
            if canopy:
                Exposure = Ht - depth_of_snow(SWE[hh])
                if Exposure < 0.0:
                    Exposure = 0.0
                LAI_ = LAI * Exposure / Ht
                Vf = 0.45 - 0.29 * libm.log(LAI)
                Vf_ = Vf + (1.0 - Vf) * libm.sin((Ht - Exposure) / Ht * (math.pi / 2))
                if SolAng[hh] > 0.001:
                    o["k"][hh] = 1.081 * SolAng[hh] * libm.cos(SolAng[hh]) / libm.sin(SolAng[hh])
                    o["Tauc"][hh] = libm.exp(-o["k"][hh] * LAI_)
                else:
                    o["k"][hh] = 0.0
                    o["Tauc"][hh] = 0.0
                Kstar_H = Qsi_ * (1.0 - p["Alpha_c"][hh] - o["Tauc"][hh] * (1.0 - Albedo[hh]))
                o["Qlisn"][hh] = (Qli_ * Vf_ + (one_m_vf_f - Vf_) * emiss_c * sbc * libm.pow(T1, 4.0)
                                  + p["B_canopy"][hh] * Kstar_H)
                o["Qlisn_Var"][hh] = o["Qlisn"][hh]
                o["Qsisn"][hh] = Qsi_ * o["Tauc"][hh]
                o["Qsisn_Var"][hh] = o["Qsisn"][hh]
            else:
                o["Qlisn"][hh] = Qli_
                o["Qlisn_Var"][hh] = Qli_
                o["Qsisn"][hh] = Qsi_
                o["Qsisn_Var"][hh] = Qsi_
            Pa = self.Pa[hh]
            rho = Pa * 1000 / (Rgas * T1)
            U1 = hru_u[hh]
            o["ra"][hh] = _div((libm.log(p["Zref"][hh] / p["Z0snow"][hh])
                                * libm.log(p["Zwind"][hh] / p["Z0snow"][hh])) / sqr(kappa), U1)
            ra = o["ra"][hh]
            qs = Qs(Pa, T1)                       # upstream passes kelvin here
            deltaX = 0.622 * Ls * qs / (Rgas * sqr(T1))
            q = (hru_rh[hh] / 100) * qs
            Ts = T1 + _div(emiss * (Qli_ - sbc * libm.pow(T1, 4.0)) + _div(Ls * (q - qs) * rho, ra),
                           4 * emiss * sbc * libm.pow(T1, 3.0) + _div((Cp + Ls * deltaX) * rho, ra))
            Ts -= Tm
            if Ts > 0.0 or SWE[hh] <= 0.0:
                Ts = 0.0
            o["Ts"][hh] = Ts
            o["Qlosn"][hh] = emiss * sbc * libm.pow(Ts + Tm, 4.0)
            o["Qnsn"][hh] = o["Qlisn"][hh] - o["Qlosn"][hh] + o["Qsisn"][hh] * (1.0 - Albedo[hh])
            o["Qnsn_Var"][hh] = o["Qnsn"][hh]

            if canopy:
                if o["Snow_load"][hh] > 0.0 or hru_snow[hh] > 0.0:
                    self._snow(ctx, o, hh, t, Qsi_, Interval, F)
            else:
                o["net_snow"][hh] = hru_snow[hh]
                o["net_rain"][hh] = hru_rain[hh]

            if canopy:
                Cc = 0.29 * libm.log(LAI) + 0.55
                if Cc <= 0.0:
                    Cc = 0.0
                o["Cc"][hh] = Cc
                smax = Cc * LAI * 0.2
                if hru_rain[hh] > 0.0:
                    o["direct_rain"][hh] = hru_rain[hh] * (1 - Cc)
                    if o["rain_load"][hh] + hru_rain[hh] * Cc > smax:
                        o["drip_cpy"][hh] += (o["rain_load"][hh] + hru_rain[hh] * Cc - smax)
                        o["rain_load"][hh] = smax
                    else:
                        o["rain_load"][hh] += hru_rain[hh] * Cc
                if o["rain_load"][hh] > 0.0:
                    if int(p["inhibit_evap"][hh]) == 0:
                        if o["rain_load"][hh] >= hru_evap[hh] * Cc:
                            o["intcp_evap"][hh] = hru_evap[hh] * Cc
                            o["rain_load"][hh] -= hru_evap[hh] * Cc
                        else:
                            o["intcp_evap"][hh] = o["rain_load"][hh]
                            o["rain_load"][hh] = 0.0
                    else:
                        Q = Qsi_ * 86400 / F / 1e6 / self._lambda(t)
                        if Qsi_ > 0.0:
                            o["Pevap"][hh] = 1.26 * self._delta(t) * Q / (self._delta(t) + self._gamma(Pa, t))
                        else:
                            o["Pevap"][hh] = 0.0
                        if o["rain_load"][hh] >= o["Pevap"][hh] * Cc:
                            o["intcp_evap"][hh] = o["Pevap"][hh] * Cc
                            o["rain_load"][hh] -= o["Pevap"][hh] * Cc
                        else:
                            o["intcp_evap"][hh] = o["rain_load"][hh]
                            o["rain_load"][hh] = 0.0
                o["net_rain"][hh] = o["direct_rain"][hh] + o["drip_cpy"][hh]
                o["cum_intcp_evap"][hh] += o["intcp_evap"][hh]
                o["cum_Subl_Cpy"][hh] += o["Subl_Cpy"][hh]
            o["net_p"][hh] = o["net_rain"][hh] + o["net_snow"][hh]
            o["cum_net_rain"][hh] += o["net_rain"][hh]
            o["cum_net_snow"][hh] += o["net_snow"][hh]

    def _snow(self, ctx, o, hh, t, Qsi_, Interval, F):
        p, st = self.p, ctx.state
        hru_snow = st["hru_snow"][hh]
        hru_u = st["hru_u"][hh]
        Sbar, LAI, Ht, Zwind = p["Sbar"][hh], p["LAI"][hh], p["Ht"][hh], p["Zwind"][hh]
        if not Sbar >= 0.0:
            o["direct_snow"][hh] += hru_snow
            o["net_snow"][hh] = o["direct_snow"][hh]
            return
        RhoS = 67.92 + 51.25 * libm.exp(t / 2.59)
        LStar = Sbar * (0.27 + 46.0 / RhoS) * LAI
        if o["Snow_load"][hh] > LStar:
            o["direct_snow"][hh] = o["Snow_load"][hh] - LStar
            o["Snow_load"][hh] = LStar
        if Ht - 2.0 / 3.0 * Zwind > 0.0:
            o["u_FHt"][hh] = (hru_u * libm.log((Ht - 2.0 / 3.0 * Zwind) / 0.123 * Zwind)
                              / _log((Zwind - 2.0 / 3.0 * Zwind) / 0.123 * Zwind))
        else:
            o["u_FHt"][hh] = 0.0
        I1 = 0.0
        if hru_snow > 0.0 and LStar > 0.0:
            if abs(hru_snow / LStar) < 50.0:
                if o["u_FHt"][hh] <= 1.0:
                    I1 = (LStar - o["Snow_load"][hh]) * (1.0 - libm.exp(-o["Cc"][hh] * hru_snow / LStar))
                else:
                    I1 = (LStar - o["Snow_load"][hh]) * (1.0 - libm.exp(-hru_snow / LStar))
                if I1 <= 0:
                    I1 = 0
                o["Snow_load"][hh] += I1
            o["direct_snow"][hh] += (hru_snow - I1)
        gamma = 1.15
        AlbedoIce = 0.8
        Radius = 5.0e-4
        KinVisc = 1.88e-5
        ks = 0.0114
        Fract = 0.37
        ci = 2.102e-3
        Hs = 2.838e6
        xi2 = 1 - p["Zvent"][hh]
        windExt2 = (gamma * LAI * xi2)
        uVent = o["u_FHt"][hh] * libm.exp(-1 * windExt2)
        f273 = 273.0
        Es = f32(611.15) * libm.exp(f32(22.452) * t / (t + f273))
        SvDens = Es * _M / (_R * (t + f273))
        Lamb = 6.3e-4 * (t + 273.0) + 0.0673
        Nr = 2.0 * Radius * uVent / KinVisc
        Nu = 1.79 + 0.606 * math.sqrt(Nr)
        SStar = math.pi * sqr(Radius) * (1.0 - AlbedoIce) * Qsi_
        A1 = Lamb * (t + 273) * Nu
        B1 = Hs * _M / (_R * (t + f273)) - 1.0
        J = B1 / A1
        Sigma2 = st["hru_rh"][hh] / 100 - 1
        D = 2.06e-5 * libm.pow((t + f273) / f273, -1.75)
        C1 = 1.0 / (D * SvDens * Nu)
        Alpha = 5.0
        if self.compat == "modern":       # 18Mar2022: gamma-distribution correction removed
            Mpm = 4.0 / 3.0 * math.pi * _DICE * Radius * Radius * Radius
        else:
            Mpm = 4.0 / 3.0 * math.pi * _DICE * Radius * Radius * Radius * (1.0 + 3.0 / Alpha + 2.0 / sqr(Alpha))
        Vs = (2.0 * math.pi * Radius * Sigma2 - SStar * J) / (Hs * J + C1) / Mpm
        if self.compat == "modern":
            o["pot_subl_cpy"][hh] = Vs
        ratio = _div(o["Snow_load"][hh], LStar)
        if ratio <= 0.0:
            Ce = 0.07
        else:
            Ce = ks * _pow(ratio, -Fract)
        Vi = Vs * Ce
        o["Subl_Cpy"][hh] = -o["Snow_load"][hh] * Vi * Interval * 24 * 3600
        if o["Subl_Cpy"][hh] > o["Snow_load"][hh]:
            o["Subl_Cpy"][hh] = o["Snow_load"][hh]
            o["Snow_load"][hh] = 0.0
        else:
            o["Snow_load"][hh] -= o["Subl_Cpy"][hh]
            if o["Snow_load"][hh] < 0.0:
                o["Snow_load"][hh] = 0.0
        IceBulbT = t - (Vi * Hs / 1e6 / ci)
        Six_Hour_Divisor = F / 4.0
        if self.compat == "modern":       # 21Mar2022: unloading rate coefficient U
            c = -1 * libm.log(0.678) / ((24 * 7 * F) // 24)
        else:
            c = 0.678 / ((24 * 7 * 24) // F)      # integer division in C++
        if IceBulbT >= p["unload_t_water"][hh]:
            o["drip_cpy"][hh] = o["Snow_load"][hh] / Six_Hour_Divisor
            o["SUnload_H2O"][hh] = o["drip_cpy"][hh]
            o["Snow_load"][hh] -= o["SUnload_H2O"][hh]
            o["cum_SUnload_H2O"][hh] += o["SUnload_H2O"][hh]
        elif IceBulbT >= p["unload_t"][hh]:
            o["SUnload"][hh] = o["Snow_load"][hh] / Six_Hour_Divisor
            o["Snow_load"][hh] -= o["SUnload"][hh]
            o["cum_SUnload"][hh] += o["SUnload"][hh]
        elif IceBulbT < p["unload_t"][hh]:
            o["SUnload"][hh] = o["Snow_load"][hh] * c
            if o["SUnload"][hh] > o["Snow_load"][hh]:
                o["SUnload"][hh] = o["Snow_load"][hh]
                o["Snow_load"][hh] = 0.0
            else:
                o["Snow_load"][hh] -= o["SUnload"][hh]
            o["cum_SUnload"][hh] += o["SUnload"][hh]
        o["net_snow"][hh] = o["direct_snow"][hh] + o["SUnload"][hh]
