"""Blowing snow with solute (N, P...) transport: WQ_pbsm and WQ_pbsmSnobal.

Translated from crhmcode 72c845a9 (GPL-3.0):

* ``WQ_pbsm``       - ``modules/waterquality/ClassWQ_pbsm.cpp`` ("01/21/19", PROTO)
* ``WQ_pbsmSnobal`` - ``modules/waterquality/ClassWQ_pbsmSnobal.cpp`` ("04/26/19", PROTO)

The code of both modules is identical in modern crhmcode a41bf5af.

Solutes are carried in ``numsubstances = 7`` layers (``WQ_CRHM.h``).  Both
modules run the *whole* blowing-snow step once per substance: before the
first pass they ``Save()`` their state, and every later pass starts each HRU
with ``Restore(hh)``.  The translation reproduces this, including the upstream
defects that it exposes (they are listed so that results are not mistaken for
physically meaningful snow budgets):

WQ_pbsm
  * ``Save()`` copies ``SWE`` and then ``SWE_Init`` into the same buffer
    ``SWE_0``, so passes 2-7 start from ``SWE_Init`` (the SWE at the first
    step) instead of the current SWE.  The SWE that WQ_pbsm leaves behind is
    therefore that step's snowfall minus transport, plus ``SWE_Init``: the
    snowpack does not accumulate across steps.
  * When transport plus sublimation exceed SWE, SWE is not reduced (the
    subtraction is in the ``else`` branch).
  * Basin totals (``BasinSnowGain``, ``cumBasinSnowGain``, ``BasinSnowLoss``,
    ``cumBasinSnowLoss``) are not restored between passes, so cumulative basin
    gain/loss is accumulated seven times per step.
  * ``BasinSnowGain_mWQ`` is assigned from ``SWE_conc_lay[Sub][hh]`` with
    ``hh == nhru`` (one element past the end of the array): undefined.  The
    translation stores NaN there and the variable is not compared.
  * A partly-filled HRU adds ``transport`` to ``cumDriftIn`` twice.

WQ_pbsmSnobal
  * ``Subl`` and ``hru_subl`` are declared with the same pointer; CRHM binds
    the pointer to the second declaration, so ``Subl`` stays 0 and
    ``hru_subl`` holds the sublimation.  ``cumDrift`` is declared but never
    updated (``cumDriftOut`` is).
  * ``cumSubl_mWQ`` accumulates the sublimation *mass of water* (``Subl``),
    not solute; ``BasinSnowLoss_mWQ`` is never reset (cumulative);
    ``cumBasinSnowLoss`` accumulates the running ``BasinSnowLoss`` of the
    step.

Both modules declare ``transport`` (and WQ_pbsmSnobal ``transport_mWQ``)
without an initial value, as pbsmSnobal does (see ``snobal.py``); the
translation starts them at 0.0 and counts reads before assignment.

CRHM's ``BASIN``-dimensioned variables are allocated with ``nhru`` elements
(``ClassVar``: ``dim = Grpdim`` for every dimension but ``NOBS``), so the
per-HRU ``Restore`` of basin variables is in bounds; only element 0 is an
output.
"""
from __future__ import annotations

import math

import numpy as np

from ..core.cxx import sqr
from .base import Context, Module, ParamDecl
from .canopy import _log, _pow, depth_of_snow
from .obs import estar_s
from .snobal import _cdiv
from .snow import P_Beta, P_KARMAN, _f1295, _f1633, pbsm_kernel, probability_threshold_new, swe_from_depth

ORG, V1, V2, V3 = 0, 1, 2, 3
NSUB = 7      # numsubstances (modules/waterquality/WQ_CRHM.h)


def _layers(name, default, lo, hi, units):
    return ParamDecl(name, default, lo, hi, units, layers=NSUB)


class _WQBase(Module):
    variations = (0, 1, 2, 3)
    hydro: tuple = ()        # 1-D NHRU variables
    basin: tuple = ()        # BASIN variables (nhru elements upstream, element 0 is output)
    lay_n: tuple = ()        # NDEFN (NSUB, nhru)
    lay_b: tuple = ()        # NDEF (NSUB, nhru), element [Sub][0] used

    def __init__(self, variation=0, param_values=None, compat="historical"):
        if variation in (V2, V3):
            self.params = self.params + self.params_v23
        super().__init__(variation, param_values, compat)

    @property
    def outputs(self):
        return self.hydro + self.basin

    def _alloc(self, ctx: Context):
        n = ctx.nhru
        st = ctx.state
        for k in self.hydro:
            st[k] = np.zeros(n)
        self.B = {k: np.zeros(n) for k in self.basin}
        for k in self.basin:
            st[k] = self.B[k][:1]                    # output view of element 0
        for k in self.lay_n + self.lay_b:
            st[k] = np.zeros((NSUB, n))
        self.uninitialised_transport_reads = 0


class WQPbsm(_WQBase):
    name = "WQ_pbsm"
    upstream = "modules/waterquality/ClassWQ_pbsm.cpp"
    upstream_version = "01/21/19"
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
        _layers("rain_conc", 0, 0, 1000, "(mg/l)"),
        _layers("snow_conc", 0, 0, 1000, "(mg/l)"),
        _layers("atmos_mWQ", 0, 0, 10, "(mg/int)"),
    )
    params_v23 = (
        ParamDecl("u_D", 1.0, 0.5, 2.0, "()"),
        ParamDecl("Drift_offset", 0.0, 0.0, 100.0, "()"),
        ParamDecl("Drift_slope", 1.0, 0.5, 2.0, "()"),
        ParamDecl("Subl_offset", 0.0, 0.0, 100.0, "()"),
        ParamDecl("Subl_slope", 1.0, 0.5, 2.0, "()"),
    )
    hydro = ("SWE", "SWE_max", "Subl", "Drift_in", "Drift_out", "DriftH", "SublH", "cumSubl", "cumDriftOut",
             "cumDriftIn", "hru_basin", "DrySnow", "SnowAge", "cumSno", "Prob", "snowdepth", "SWE_Init")
    basin = ("BasinSnowLoss", "BasinSnowGain", "cumBasinSnowLoss", "cumBasinSnowGain")
    lay_n = ("SWE_conc", "Subl_conc", "Drift_in_conc", "Drift_out_conc", "cumSubl_mWQ", "cumDriftOut_mWQ",
             "cumDriftIn_mWQ", "cumSno_mWQ")
    lay_b = ("BasinSnowLoss_mWQ", "BasinSnowGain_mWQ", "cumBasinSnowLoss_mWQ", "cumBasinSnowGain_mWQ")
    _saved = ("DrySnow", "SnowAge", "SWE", "cumSno", "DriftH", "SublH", "Prob", "Drift_in", "cumDriftIn",
              "Drift_out", "cumDriftOut", "Subl", "cumSubl")

    def init(self, ctx: Context) -> None:
        self._alloc(ctx)
        st, p = ctx.state, self.p
        n = ctx.nhru
        Ht, distrib = p["Ht"], p["distrib"]
        for hh in range(n):
            if hh > 0 and Ht[hh] < Ht[hh - 1] and distrib[hh - 1] > 0:
                ctx.warn(f"'{self.name} (pbsm)' vegetation heights not in ascending order.")
            st["hru_basin"][hh] = p["hru_area"][hh] / p["basin_area"][0]
        self.S0 = {k: np.zeros(n) for k in self._saved}

    def _save(self, st):
        for k in self._saved:
            self.S0[k][:] = st[k]
        self.S0["SWE"][:] = st["SWE_Init"]        # copy_array(SWE_Init, SWE_0) overwrites SWE_0

    def _restore(self, st, hh):
        for k in self._saved:
            st[k][hh] = self.S0[k][hh]

    def run(self, ctx: Context) -> None:
        st, p = ctx.state, self.p
        n = ctx.nhru
        F = ctx.Freq
        Interval = 1.0 / F
        var = self.variation
        SWE, SWE_max = st["SWE"], st["SWE_max"]
        net_snow, hru_t, hru_rh, hru_newsnow = st["net_snow"], st["hru_t"], st["hru_rh"], st["hru_newsnow"]
        u_src = st["hru_u"] if var in (ORG, V2) else st["hru_Uadjust"]
        Subl, Drift_in, Drift_out = st["Subl"], st["Drift_in"], st["Drift_out"]
        DriftH, SublH, Prob = st["DriftH"], st["SublH"], st["Prob"]
        cumSubl, cumDriftOut, cumDriftIn, cumSno = st["cumSubl"], st["cumDriftOut"], st["cumDriftIn"], st["cumSno"]
        SnowAge, DrySnow, hb = st["SnowAge"], st["DrySnow"], st["hru_basin"]
        SWE_conc, Subl_conc = st["SWE_conc"], st["Subl_conc"]
        Din_c, Dout_c = st["Drift_in_conc"], st["Drift_out_conc"]
        cumSubl_m, cumDOut_m, cumDIn_m, cumSno_m = (st["cumSubl_mWQ"], st["cumDriftOut_mWQ"],
                                                    st["cumDriftIn_mWQ"], st["cumSno_mWQ"])
        BSL_m, BSG_m, cBSL_m, cBSG_m = (st["BasinSnowLoss_mWQ"], st["BasinSnowGain_mWQ"],
                                        st["cumBasinSnowLoss_mWQ"], st["cumBasinSnowGain_mWQ"])
        B = self.B
        BSL, BSG, cBSL, cBSG = B["BasinSnowLoss"], B["BasinSnowGain"], B["cumBasinSnowLoss"], B["cumBasinSnowGain"]
        atmos = p["atmos_mWQ"]
        Ht, N_S, A_S, fetch, distrib = p["Ht"], p["N_S"], p["A_S"], p["fetch"], p["distrib"]
        inhibit_bs, inhibit_subl, inhibit = p["inhibit_bs"], p["inhibit_subl"], p["inhibit_evap"]
        transport, t_set = 0.0, False
        step = ctx.getstep()

        for Sub in range(NSUB):
            if step == 1:
                st["SWE_Init"][:] = SWE
            if Sub == 0:
                self._save(st)
            for hh in range(n):
                if Sub != 0:
                    self._restore(st, hh)
                if net_snow[hh] > 0.0:
                    SWE_conc[Sub, hh] = ((SWE_conc[Sub, hh] * SWE[hh] + atmos[Sub, hh] * net_snow[hh])
                                         / (SWE[hh] + net_snow[hh]))
                    SWE[hh] = SWE[hh] + net_snow[hh]
                    cumSno[hh] = cumSno[hh] + net_snow[hh]
                    cumSno_m[Sub, hh] += net_snow[hh] * atmos[Sub, hh]
                hru_u_ = float(u_src[hh])
                if var in (V2, V3):
                    hru_u_ = p["u_D"][hh] * hru_u_
                Drift_in[hh] = 0.0
                Din_c[:, hh] = 0.0
                Drift_out[hh] = 0.0
                Dout_c[:, hh] = 0.0
                Subl[hh] = 0.0
                Subl_conc[:, hh] = 0.0
                DriftH[hh] = 0.0
                SublH[hh] = 0.0
                Prob[hh] = 0.0
                if SWE[hh] > 0.0:
                    SWE_conc[Sub, hh] = (SWE_conc[Sub, hh] * SWE[hh] + atmos[Sub, hh]) / SWE[hh]
                else:
                    SWE_conc[Sub, hh] = 0.0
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
                        SWE[hh], hru_t[hh], Uten_Prob, int(hru_newsnow[hh]), SnowAge[hh], int(DrySnow[hh]), F)
                    DrySnow[hh] = dry
                    Prob[hh] = pr
                    if Prob[hh] > 0.001:
                        Ut = Ut * 0.8
                        DriftH[hh], SublH[hh] = pbsm_kernel(E_StubHt, Ut, hru_t[hh], hru_u_, hru_rh[hh], fetch[hh],
                                                            nS, A_S[hh], Interval)
                        if var in (V2, V3):
                            DriftH[hh] = p["Drift_offset"][hh] + DriftH[hh] * p["Drift_slope"][hh]
                            SublH[hh] = p["Subl_offset"][hh] + SublH[hh] * p["Subl_slope"][hh]
                        Drift_out[hh] = DriftH[hh] * Prob[hh] / fetch[hh]
                        if not inhibit_subl[hh]:
                            Subl[hh] = SublH[hh] * Prob[hh]
                        if Drift_out[hh] + Subl[hh] > SWE[hh]:
                            Subl[hh] = SWE[hh] * Subl[hh] / (Subl[hh] + Drift_out[hh])
                            Drift_out[hh] = SWE[hh] - Subl[hh]
                        else:
                            SWE[hh] = SWE[hh] - Subl[hh] - Drift_out[hh]
                        Dout_c[Sub, hh] = SWE_conc[Sub, hh]
                        Subl_conc[Sub, hh] = SWE_conc[Sub, hh]
                        cumDriftOut[hh] = cumDriftOut[hh] + Drift_out[hh]
                        cumDOut_m[Sub, hh] += Dout_c[Sub, hh] * Drift_out[hh]
                        cumSubl[hh] = cumSubl[hh] + Subl[hh]
                        cumSubl_m[Sub, hh] += Subl_conc[Sub, hh] * Subl[hh]

            if distrib[0] > 0.0 and Drift_out[0] > 0.0:
                Drft = Drift_out[0] * distrib[0]
                SWE_conc[Sub, 0] = (SWE_conc[Sub, 0] * SWE[0] + SWE_conc[Sub, 0] * Drft) / (SWE[0] + Drft)
                SWE[0] += Drft
                cumDriftIn[0] += Drft
                BSG[0] = Drft * hb[0]
                BSG_m[Sub, 0] = math.nan        # SWE_conc_lay[Sub][nhru]: read past the end (undefined)
                cBSG[0] += BSG[0]
                cumDIn_m[Sub, 0] += Drft * SWE_conc[Sub, 0]
                cBSG_m[Sub, 0] += BSG[0] * SWE_conc[Sub, 0]
            BSL[0] = 0.0
            LastN = 0
            if not inhibit_bs[0] and n == 1:
                BSL[0] = Drift_out[0]
                BSL_m[Sub, 0] = BSL[0] * SWE_conc[Sub, 0]
                cBSL[0] += BSL[0]
                cBSL_m[Sub, 0] += BSL_m[Sub, 0]
            for nn in range(LastN, n):
                if distrib[nn] >= 0.0 and nn + 1 < n:
                    continue
                SumDrift = 0.0
                SumDrift_conc = 0.0
                for hhh in range(LastN, nn):
                    SumDrift_conc = SumDrift * SumDrift_conc + Drift_out[hhh] * hb[hhh] * Dout_c[Sub, hhh]
                    SumDrift += Drift_out[hhh] * hb[hhh]
                    if SumDrift > 0.0:
                        SumDrift_conc /= SumDrift
                    else:
                        SumDrift_conc = 0.0
                if SumDrift > 0.0:
                    for hh in range(LastN + 1, nn + 1):
                        SWE_max[hh] = swe_from_depth(Ht[hh])
                        if hh == nn:
                            if distrib[nn] > 0:
                                In = SumDrift / hb[hh]
                                Din_c[Sub, hh] = SumDrift_conc
                                if SWE_max[hh] > SWE[hh] + In:
                                    Drift_in[hh] = In
                                    SWE_conc[Sub, hh] = ((SWE_conc[Sub, hh] * SWE[hh] + SumDrift_conc * In)
                                                         / (SWE[hh] + In))
                                    SWE[hh] += In
                                    cumDriftIn[hh] += In
                                    cumDIn_m[Sub, hh] += SumDrift_conc * In
                                    transport, t_set = 0.0, True
                                elif SWE_max[hh] > SWE[hh]:
                                    used = SWE_max[hh] - SWE[hh]
                                    Drift_in[hh] = used
                                    Din_c[Sub, hh] = SumDrift_conc
                                    cumDriftIn[hh] += Drift_in[hh]
                                    if not t_set:
                                        self.uninitialised_transport_reads += 1
                                    transport -= (In - used) * hb[hh]
                                    t_set = True
                                    SWE[hh] += used
                                    SWE_conc[Sub, hh] = ((SWE_conc[Sub, hh] * SWE[hh] + SumDrift_conc * used)
                                                         / (SWE[hh] + used))
                                    cumDIn_m[Sub, hh] += SumDrift_conc * used
                                else:
                                    transport, t_set = SumDrift, True
                            elif distrib[nn] < 0:
                                used = SumDrift / hb[hh]
                                SWE_conc[Sub, hh] = ((SWE_conc[Sub, hh] * SWE[hh] + SumDrift_conc * used)
                                                     / (SWE[hh] + used))
                                Drift_in[hh] = used
                                Din_c[Sub, hh] = SumDrift_conc
                                SWE[hh] += SumDrift / hb[hh]
                                cumDriftIn[hh] += Drift_in[hh]
                                cumDIn_m[Sub, hh] += SumDrift / hb[hh] * SumDrift_conc
                                transport, t_set = 0.0, True
                            else:
                                transport, t_set = SumDrift, True
                            BSL[0] += (transport + Drift_out[hh] * hb[hh])
                            BSL_m[Sub, 0] = SumDrift_conc
                            cBSL[0] += (transport + Drift_out[hh] * hb[hh])
                            cBSL_m[Sub, 0] += (transport * SumDrift_conc
                                               + Drift_out[hh] * Dout_c[Sub, hh] * hb[hh])
                        elif SWE_max[hh] > SWE[hh] and distrib[hh] > 0.0:
                            total = 0.0
                            for jj in range(hh, nn + 1):
                                total += abs(distrib[jj])
                            transport = SumDrift * abs(distrib[hh]) / total / hb[hh]
                            t_set = True
                            if SWE_max[hh] > SWE[hh] + transport:
                                SWE_conc[Sub, hh] = ((SWE_conc[Sub, hh] * SWE[hh] + SumDrift_conc * transport)
                                                     / (SWE[hh] + transport))
                                Drift_in[hh] = transport
                                Din_c[Sub, hh] = SumDrift_conc
                                cumDriftIn[hh] += Drift_in[hh]
                                SWE[hh] += transport
                            else:
                                transport = SWE_max[hh] - SWE[hh]
                                SWE_conc[Sub, hh] = ((SWE_conc[Sub, hh] * SWE[hh] + SumDrift_conc * transport)
                                                     / (SWE[hh] + transport))
                                Drift_in[hh] = transport
                                Din_c[Sub, hh] = SumDrift_conc
                                cumDriftIn[hh] += Drift_in[hh]
                                SWE[hh] = SWE_max[hh]
                            SumDrift_conc = SumDrift * SumDrift_conc - transport * hb[hh] * SumDrift_conc
                            SumDrift -= transport * hb[hh]
                            cumDriftIn[hh] += transport
                            cumDIn_m[Sub, hh] += transport * SumDrift_conc
                            SumDrift_conc = _cdiv(SumDrift_conc, SumDrift)
                LastN = nn + 1
            for hh in range(n):
                if SWE[hh] > 0.0:
                    inhibit[hh] = 1
                    st["snowdepth"][hh] = depth_of_snow(SWE[hh])
                else:
                    inhibit[hh] = 0
                    st["snowdepth"][hh] = 0.0
                    SWE_conc[Sub, hh] = 0.0


class WQPbsmSnobal(_WQBase):
    name = "WQ_pbsmSnobal"
    upstream = "modules/waterquality/ClassWQ_pbsmSnobal.cpp"
    upstream_version = "04/26/19"
    params = WQPbsm.params
    params_v23 = (
        ParamDecl("u_D", 1.0, 0.5, 2.0, "()"),
        ParamDecl("Drift_offset", 0.0, -100.0, 100.0, "()"),
        ParamDecl("Drift_slope", 1.0, 0.5, 2.0, "()"),
        ParamDecl("Subl_offset", 0.0, -100.0, 100.0, "()"),
        ParamDecl("Subl_slope", 1.0, 0.5, 2.0, "()"),
    )
    hydro = ("SWE_max", "Subl", "cumDriftOut", "Drift_out", "hru_subl", "hru_drift", "Drift_in", "DriftH",
             "SublH", "cumSubl", "cumDrift", "cumDriftIn", "hru_basin", "DrySnow", "SnowAge", "cumSno",
             "Prob", "snowdepth", "SWE_Init")
    basin = ("BasinSnowLoss", "BasinSnowGain", "cumBasinSnowLoss", "cumBasinSnowGain")
    lay_n = ("SWE_conc", "Subl_conc", "cumDriftOut_mWQ", "Drift_out_conc", "Drift_in_conc", "cumSubl_mWQ",
             "cumDriftIn_mWQ", "cumSno_mWQ")
    lay_b = ("BasinSnowLoss_mWQ", "BasinSnowGain_mWQ", "cumBasinSnowLoss_mWQ", "cumBasinSnowGain_mWQ")
    _saved = ("DrySnow", "SnowAge", "SWE", "SWE_Init", "cumSno", "Drift_in", "cumDriftIn", "Drift_out",
              "cumDriftOut", "hru_subl", "cumSubl")

    def init(self, ctx: Context) -> None:
        self._alloc(ctx)
        st, p = ctx.state, self.p
        n = ctx.nhru
        for k in ("SWE", "z_s", "rho"):             # SWE: declputvar, z_s/rho: declgetvar (SnobalCRHM)
            st.setdefault(k, np.zeros(n))
        Ht, distrib = p["Ht"], p["distrib"]
        for hh in range(n):
            st["hru_basin"][hh] = p["hru_area"][hh] / p["basin_area"][0]
            if hh > 0 and Ht[hh] < Ht[hh - 1] and distrib[hh - 1] > 0:
                ctx.warn(f"'{self.name} (pbsmSnobal)' vegetation heights not in ascending order.")
        self.S0 = {k: np.zeros(n) for k in self._saved}
        self.B0 = {k: np.zeros(n) for k in self.basin}

    def _save(self, st):
        for k in self._saved:
            self.S0[k][:] = st[k]
        for k in self.basin:                         # copy_basin: element 0 only
            self.B0[k][0] = self.B[k][0]

    def _restore(self, st, hh):
        for k in self.basin:
            self.B[k][hh] = self.B0[k][hh]
        for k in self._saved:
            st[k][hh] = self.S0[k][hh]

    def run(self, ctx: Context) -> None:
        st, p = ctx.state, self.p
        n = ctx.nhru
        F = ctx.Freq
        Interval = 1.0 / F
        var = self.variation
        SWE, z_s, rho, SWE_max = st["SWE"], st["z_s"], st["rho"], st["SWE_max"]
        net_snow, hru_t, hru_ea = st["net_snow"], st["hru_t"], st["hru_ea"]
        u_src = st["hru_u"] if var in (ORG, V2) else st["hru_Uadjust"]
        Subl, Drift, Drift_in, Drift_out = st["hru_subl"], st["hru_drift"], st["Drift_in"], st["Drift_out"]
        DriftH, SublH, Prob = st["DriftH"], st["SublH"], st["Prob"]
        cumSubl, cumDriftOut, cumDriftIn = st["cumSubl"], st["cumDriftOut"], st["cumDriftIn"]
        SnowAge, DrySnow, hb = st["SnowAge"], st["DrySnow"], st["hru_basin"]
        SWE_conc, Subl_conc = st["SWE_conc"], st["Subl_conc"]
        Din_c, Dout_c = st["Drift_in_conc"], st["Drift_out_conc"]
        cumSubl_m, cumDOut_m, cumDIn_m = st["cumSubl_mWQ"], st["cumDriftOut_mWQ"], st["cumDriftIn_mWQ"]
        BSL_m, cBSL_m = st["BasinSnowLoss_mWQ"], st["cumBasinSnowLoss_mWQ"]
        B = self.B
        BSL, cBSL, cBSG = B["BasinSnowLoss"], B["cumBasinSnowLoss"], B["cumBasinSnowGain"]
        atmos, snow_conc = p["atmos_mWQ"], p["snow_conc"]
        Ht, N_S, A_S, fetch, distrib = p["Ht"], p["N_S"], p["A_S"], p["fetch"], p["distrib"]
        inhibit_bs, inhibit_subl, inhibit = p["inhibit_bs"], p["inhibit_subl"], p["inhibit_evap"]
        transport, transport_mWQ, t_set = 0.0, 0.0, False
        step = ctx.getstep()

        for Sub in range(NSUB):
            if step == 1:
                st["SWE_Init"][:] = SWE
            if Sub == 0:
                self._save(st)
            for hh in range(n):
                if Sub != 0:
                    self._restore(st, hh)
                hru_u_ = float(u_src[hh])
                if var in (V2, V3):
                    hru_u_ = p["u_D"][hh] * hru_u_
                Drift_in[hh] = 0.0
                Din_c[:, hh] = 0.0
                Drift_out[hh] = 0.0
                Dout_c[:, hh] = 0.0
                Subl[hh] = 0.0
                Subl_conc[:, hh] = 0.0
                Drift[hh] = 0.0
                DriftH[hh] = 0.0
                SublH[hh] = 0.0
                Prob[hh] = 0.0
                if SWE[hh] > 0.0:
                    SWE_conc[Sub, hh] = (((SWE[hh] - net_snow[hh]) * SWE_conc[Sub, hh]
                                          + snow_conc[Sub, hh] * net_snow[hh] + atmos[Sub, hh]) / SWE[hh])
                else:
                    SWE_conc[Sub, hh] = 0.0
                if SWE[hh] > 0.0 and not inhibit_bs[hh]:
                    E_StubHt = Ht[hh] - z_s[hh]
                    if E_StubHt < 0.0001:
                        E_StubHt = 0.0001
                    Ustar = 0.02264 * _pow(hru_u_, _f1295)
                    nS = float(int(N_S[hh]))
                    if E_StubHt > 0.01:
                        Znod = (sqr(Ustar) / _f1633) + 0.5 * nS * E_StubHt * A_S[hh]
                        Lambda = nS * A_S[hh] * E_StubHt
                        Ustn = Ustar * math.sqrt((P_Beta * Lambda) / (1.0 + P_Beta * Lambda))
                        Uten_Prob = (_log(10.0 / Znod)) / P_KARMAN * math.sqrt(Ustar - Ustn)
                    else:
                        Uten_Prob = hru_u_
                    newsnow = 1 if net_snow[hh] != 0.0 else 0
                    pr, Ut, SnowAge[hh], dry = probability_threshold_new(
                        SWE[hh], hru_t[hh], Uten_Prob, newsnow, SnowAge[hh], int(DrySnow[hh]), F)
                    DrySnow[hh] = dry
                    Prob[hh] = pr
                    if Prob[hh] > 0.001:
                        Ut = Ut * 0.8
                        RH = hru_ea[hh] / estar_s(float(hru_t[hh]))
                        DriftH[hh], SublH[hh] = pbsm_kernel(E_StubHt, Ut, hru_t[hh], hru_u_, RH, fetch[hh],
                                                            nS, A_S[hh], Interval)
                        if var in (V2, V3):
                            DriftH[hh] = p["Drift_offset"][hh] + DriftH[hh] * p["Drift_slope"][hh]
                            SublH[hh] = p["Subl_offset"][hh] + SublH[hh] * p["Subl_slope"][hh]
                        Drift_out[hh] = DriftH[hh] * Prob[hh] / fetch[hh]
                        Dout_c[Sub, hh] = SWE_conc[Sub, hh]
                        if not inhibit_subl[hh]:
                            Subl[hh] = SublH[hh] * Prob[hh]
                        if Drift_out[hh] + Subl[hh] > SWE[hh]:
                            if Drift_out[hh] >= SWE[hh]:
                                Drift_out[hh] = SWE[hh]
                                Subl[hh] = 0.0
                            else:
                                Subl[hh] = SWE[hh] - Drift_out[hh]
                        cumDOut_m[Sub, hh] += Dout_c[Sub, hh] * Drift_out[hh]
                        cumDriftOut[hh] += Drift_out[hh]
                        cumSubl[hh] += Subl[hh]
                        cumSubl_m[Sub, hh] += Subl[hh]

            if distrib[0] > 0.0:
                Drft = Drift_out[0] * distrib[0]
                SWE_conc[Sub, 0] = SWE_conc[Sub, 0] * SWE[0] + Dout_c[Sub, 0] * Drft
                SWE[0] += Drft
                SWE_conc[Sub, 0] = _cdiv(SWE_conc[Sub, 0], SWE[0])
                cumDriftIn[0] += Drft
                cumDIn_m[Sub, 0] += Dout_c[Sub, 0] * Drft
                cBSG[0] += Drft * hb[0]
            BSL[0] = 0.0
            LastN = 0
            if not inhibit_bs[0] and n == 1:
                BSL[0] = Drift_out[0]
                BSL_m[Sub, 0] += Dout_c[Sub, 0] * Drift_out[0]
                cBSL[0] += BSL[0]
                cBSL_m[Sub, 0] += BSL_m[Sub, 0]
            for nn in range(LastN, n):
                if distrib[nn] >= 0.0 and nn + 1 < n:
                    continue
                SumDrift = 0.0
                SumDrift_mWQ = 0.0
                for hhh in range(LastN, nn):
                    SumDrift += Drift_out[hhh] * hb[hhh]
                    SumDrift_mWQ += Drift_out[hhh] * hb[hhh] * Dout_c[Sub, hhh]
                if SumDrift > 0.0:
                    for hh in range(LastN + 1, nn + 1):
                        if Ht[hh] > z_s[hh]:
                            SWE_max[hh] = SWE[hh] + rho[hh] * (Ht[hh] - z_s[hh])
                        else:
                            SWE_max[hh] = SWE[hh]
                        if SWE_max[hh] <= 0.0:
                            SWE_max[hh] = Ht[hh]
                        if hh == nn:
                            if distrib[nn] > 0:
                                In = SumDrift / hb[hh]
                                if SWE_max[hh] > SWE[hh] + In:
                                    Drift_in[hh] = In
                                    Din_c[Sub, hh] = SumDrift_mWQ / hb[hh] / In
                                    cumDriftIn[hh] += Drift_in[hh]
                                    cumDIn_m[Sub, hh] += SumDrift_mWQ / hb[hh]
                                    transport, transport_mWQ, t_set = 0.0, 0.0, True
                                elif SWE_max[hh] > SWE[hh]:
                                    Drift_in[hh] = SWE_max[hh] - SWE[hh]
                                    used = Drift_in[hh] / In
                                    Din_c[Sub, hh] = SumDrift_mWQ * used / Drift_in[hh]
                                    cumDriftIn[hh] += Drift_in[hh]
                                    cumDIn_m[Sub, hh] += SumDrift_mWQ * used
                                    if not t_set:
                                        self.uninitialised_transport_reads += 1
                                    transport -= (In - (SWE_max[hh] - SWE[hh])) * hb[hh]
                                    transport_mWQ -= SumDrift_mWQ * (1.0 - used) * hb[hh]
                                    t_set = True
                                else:
                                    transport, transport_mWQ, t_set = SumDrift, SumDrift_mWQ, True
                            elif distrib[nn] < 0:
                                In = SumDrift / hb[hh]
                                Drift_in[hh] = SumDrift / hb[hh]
                                Din_c[Sub, hh] = SumDrift_mWQ / hb[hh] / In
                                cumDriftIn[hh] += Drift_in[hh]
                                cumDIn_m[Sub, hh] += SumDrift_mWQ / hb[hh]
                                transport, transport_mWQ, t_set = 0.0, 0.0, True
                            else:
                                transport, transport_mWQ, t_set = SumDrift, SumDrift_mWQ, True
                            BSL[0] += (transport + Drift_out[hh] * hb[hh])
                            BSL_m[Sub, 0] += (transport_mWQ + Dout_c[Sub, hh] * Drift_out[hh] * hb[hh])
                            cBSL[0] += BSL[0]
                            cBSL_m[Sub, 0] += BSL_m[Sub, 0]
                        elif SWE_max[hh] > SWE[hh] and distrib[hh] > 0.0:
                            total = 0.0
                            for jj in range(hh, nn + 1):
                                total += abs(distrib[jj])
                            transport = SumDrift * abs(distrib[hh]) / total / hb[hh]
                            transport_mWQ = SumDrift_mWQ * abs(distrib[hh]) / total / hb[hh]
                            t_set = True
                            if SWE_max[hh] > SWE[hh] + transport:
                                Drift_in[hh] += transport
                            elif SWE_max[hh] > SWE[hh]:
                                transport = SWE_max[hh] - SWE[hh]
                                Drift_in[hh] += transport
                            else:
                                transport = 0.0
                                transport_mWQ = 0.0
                            SumDrift -= transport * hb[hh]
                            SumDrift_mWQ -= transport_mWQ * hb[hh]
                            cumDriftIn[hh] += transport
                            cumDIn_m[Sub, hh] += transport_mWQ
                    LastN = nn + 1  # inside "if SumDrift > 0" as in ClassWQ_pbsmSnobal::run
            for hh in range(n):
                Drift[hh] = Drift_in[hh] - Drift_out[hh]
                if SWE[hh] > 0.0:
                    inhibit[hh] = 1
                    st["snowdepth"][hh] = depth_of_snow(SWE[hh])
                else:
                    inhibit[hh] = 0
                    st["snowdepth"][hh] = 0.0
