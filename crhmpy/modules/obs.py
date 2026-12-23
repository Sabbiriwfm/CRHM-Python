"""Translation of the CRHM ``obs`` module.

Upstream: ``modules/coremodules/ClassObs.cpp`` (``Classobs``, registered
"07/05/06" / project line ``obs CRHM 04/17/18``) together with the observation
corrections it attaches to observation variables in
``core/ClassModule/ClassModule.cpp`` (``addtoreadlist``/``addtofunctlist``) and
``core/ClassCRHM/ClassVar.cpp`` (``do_t``, ``do_t_Clim``, ``do_p``, ``do_p_Clim``,
``do_ppt``, ``do_ppt_Clim``, ``do_t_day``, ``do_t_day_Clim``, ``do_rh_day``,
``do_rh_day_Clim``), crhmcode commit 72c845a9 (GPL-3.0).

Compatibility modes (``compat``): ``"historical"`` (default, 72c845a9) and
``"modern"`` (a41bf5af), which differ in three places only: the mixed-phase
rain fraction ``(Use - tmax_allsnow)`` instead of ``(tmax_allrain - Use)``;
wind caps for catch correction (8 m/s for Nipher only, 9.5 m/s Smith-Alter,
written back to ``hru_u``); and ``catchadjust = 4`` (Kochendorfer 2017b).

Variations: 0 (interval observations), 1 (daily t_max/t_min, daily data only),
2 (rain and snow observations).

Processing order reproduced from the C++ run loop:

1. at the start of each day (``DTindx % Freq == 0``), in declaration order:
   ``Tday`` = INTVL(t) then ``do_t_day``; ``RHday`` = INTVL(rh) then ``do_rh_day``
   (which also writes ``EAday``); ``Umean`` = AVG(u); ``pptD`` = FIRST(ppt) then
   ``do_ppt``.  ``EAday`` is *not* read from an ``ea`` observation when ``rh`` exists
   (``Global::RH_EA_obs`` is 0, so ``addtofunctlist`` is skipped for ``ea``).
2. every interval: ``u``, ``ppt``, ``p`` (and ``t_max``/``t_min`` for #1,
   ``obs_snow``/``obs_rain`` for #2) are read; ``p`` gets ``do_p``,
   ``t_max``/``t_min`` get ``do_t``;
3. ``Classobs::run``.

Upstream quirks reproduced on purpose (documented in docs/MODULE_STATUS.md):

* a daily-function correction (``do_t_day``, ``do_ppt``...) is applied even on
  days when its file has no data (``GoodDay`` false), i.e. to the previous
  day's values again;
* ``ppt_daily_distrib = 0`` adds the daily total only when
  ``getstep() % Freq == 1``, which never happens for daily data (Freq = 1);
* ``do_t_day_Clim`` stores the lapse-corrected (not the observed) temperature
  as ``t_obs`` before adding the warming offset.
"""
from __future__ import annotations

import math

import numpy as np

from ..core import cxx
from ..core.cxx import f32, sqr
from .base import Context, Module, ParamDecl, UnsupportedModuleError

ORG, V1, V2 = 0, 1, 2


def estar(t):
    """Common::estar - saturation vapour pressure (kPa)."""
    t = np.asarray(t, float)
    with np.errstate(over="ignore", invalid="ignore"):
        return np.where(t > 0.0, 0.611 * cxx.cexp(17.27 * t / (t + 237.3)),
                        0.611 * cxx.cexp(21.88 * t / (t + 265.5)))


def estar_s(t: float) -> float:
    if t > 0.0:
        return 0.611 * math.exp(17.27 * t / (t + 237.3))
    return 0.611 * math.exp(21.88 * t / (t + 265.5))


def ice_bulb(Tc: float, RH: float, Pa: float) -> float:
    """Common::Ice_Bulb - ice bulb temperature (C); Pa in kPa, RH in %."""
    Tm = cxx.Tm
    Tk = Tc + Tm
    D = 0.0000206 * math.pow(Tk / Tm, 1.75)
    RHO = Pa * 1000.0 / (cxx.Rgas * Tk)
    qt = cxx.em / (Pa * 1000.0) * 611.213 * math.exp(22.4422 * Tc / (Tm + Tc))
    lamda = 0.000076843 * Tk + 0.003130762
    L = cxx.Lv if Tc > 0.0 else cxx.Ls
    delta = cxx.em * L * qt / (cxx.Rgas * sqr(Tk))
    return Tc - L * (1.0 - RH / 100.0) * qt / (cxx.Cp + L * delta) * (RHO * cxx.Cp * D / lamda)


def harder_ratio(t: float, rh: float) -> float:
    """Rain fraction of Classobs::Harder (Harder & Pomeroy hydrometeor temperature)."""
    Tm = cxx.Tm
    Tk = t + Tm
    D = 0.0000206 * math.pow(Tk / Tm, 1.75)
    lamda = 0.000063 * Tk + 0.00673
    pta = 18.01528 * ((rh / 100.0) * 0.611 * math.exp((17.3 * t) / (237.3 + t))) / (0.00831441 * (t + Tm)) / 1000.0
    if t > 0.0:
        L = 1000 * (2501.0 - (2.361 * t))
    else:
        L = 1000.0 * (2834.1 - 0.29 * t - 0.004 * t * t)
    Ti1 = 250.0
    crit = 9999.0

    def g(T):
        return (-T + Tk + (L * D / lamda) * (pta - (18.01528 * (0.611 * math.exp((17.3 * (T - Tm)) / (237.3 + (T - Tm))))
                                                     / (0.00831441 * T) / 1000)))
    while crit > 0.0001:
        T1 = Ti1 + 0.001 * Ti1
        T2 = Ti1 - 0.001 * Ti1
        a, b, c = g(Ti1), g(T1), g(T2)
        Ti2 = Ti1 - (a / ((b - c) / (0.002 * Ti1)))
        crit1 = Ti1 - Ti2
        crit = -crit1 if crit1 < 0.0 else crit1
        Ti1 = Ti2
    icebulb = Ti1 - Tm
    if icebulb < -10.0:
        return 0.0
    return 1.0 / (1.0 + 2.50286 * math.pow(0.125006, icebulb))


class Obs(Module):
    name = "obs"
    upstream = "modules/coremodules/ClassObs.cpp"
    upstream_version = "04/17/18"
    variations = (ORG, V1, V2)
    params = (
        ParamDecl("HRU_OBS", 1, 1, 100, "()", layers=5, series=True, integer=True),
        ParamDecl("obs_elev", 0.0, 0.0, 100000.0, "(m)", layers=2),
        ParamDecl("hru_elev", 0.0, 0.0, 100000.0, "(m)"),
        ParamDecl("lapse_rate", 0.75, 0.0, 2.0, "(C/100m)"),
        ParamDecl("precip_elev_adj", 0.0, -1.0, 1.0, "(1/100m)"),
        ParamDecl("ElevChng_flag", 0, 0, 1, "()", integer=True),
        ParamDecl("ClimChng_flag", 0, 0, 1, "()", integer=True),
        ParamDecl("ClimChng_t", 0.0, -50.0, 50.0, "(C)"),
        ParamDecl("ClimChng_precip", 1.0, 0.0, 10.0, "()"),
        ParamDecl("basin_area", 3.0, 1e-6, 1e9, "(km^2)", dim="basin"),
        ParamDecl("hru_area", 1.0, 1e-6, 1e9, "(km^2)"),
        # VARIATION_0 + VARIATION_1
        ParamDecl("catchadjust", 0, 0, 4, "()", integer=True),   # 4 (Kochendorfer) exists in modern only
        ParamDecl("ppt_daily_distrib", 1, 0, 1, "()", integer=True),
        ParamDecl("snow_rain_determination", 0, 0, 2, "()", integer=True),
        ParamDecl("tmax_allrain", 4.0, -10.0, 10.0, "(C)"),
        ParamDecl("tmax_allsnow", 0.0, -10.0, 10.0, "(C)"),
    )
    outputs = ("hru_t", "hru_rh", "hru_ea", "hru_estar", "hru_u", "hru_p", "hru_rain", "Pa",
               "cumhru_rain", "hru_snow", "cumhru_snow", "cumhru_snow_meas", "hru_tmax", "hru_tmin",
               "hru_tmean", "hru_eamean", "hru_umean", "hru_rhmean", "hru_newsnow")

    # ------------------------------------------------------------------
    def init(self, ctx: Context) -> None:
        obsset = ctx.obsset
        if obsset is None:
            raise UnsupportedModuleError("obs: no observation files")
        n, F = ctx.nhru, ctx.Freq
        p = self.p
        self.hru_obs = p["HRU_OBS"].astype(int)           # (5, nhru)
        self.obs_elev = p["obs_elev"]                      # (2, nhru)
        self.has = {k: (k in obsset) for k in ("t", "rh", "ea", "u", "p", "ppt", "t_max", "t_min",
                                               "obs_snow", "obs_rain")}
        if not self.has["t"]:
            raise ValueError("Observation not found obs: t")
        if not self.has["u"]:
            raise ValueError("Observation: 'u', not in Data file. Requested by 'obs'")
        if self.has["rh"]:
            self.RH_EA_obs = 0
        elif self.has["ea"]:
            raise ValueError("The obs module is using the observation ea instead of RH. This is not yet "
                             "implemented (upstream TERMINATE). Use the filter '$rh rh(t, ea)'.")
        else:
            raise ValueError("No psychrometric data.  Both relative humidity (rh) and vapour pressure "
                             "(ea) observations not available.")
        if not self.has["p"] and not self.has["ppt"] and self.variation != V2:
            raise ValueError("No precipitation data.  Both p and ppt not available!")
        if self.variation == V1:
            if F != 1:
                raise ValueError("obs#1 (using daily maximun/minimum temperatures) only works with daily data")
            for k in ("t_max", "t_min"):
                if not self.has[k]:
                    raise ValueError(f"Observation: '{k}', not in Data file. Requested by 'obs'")
        if self.variation == V2:
            for k in ("obs_snow", "obs_rain"):
                if not self.has[k]:
                    raise ValueError(f"Observation: '{k}', not in Data file. Requested by 'obs'")
        if self.compat == "historical" and np.any(p["catchadjust"] > 3):
            raise ValueError("obs: catchadjust = 4 (Kochendorfer 2017) exists only in the modern engine; "
                             "use compat='modern'")
        self.clim_t = bool(np.any(p["ClimChng_t"] != 0.0))           # AnyOne(Warming_t, nhru, 0.0)
        self.clim_p = bool(np.any(p["ClimChng_precip"] != 1.0))      # AnyOne(Warming_p, nhru, 1.0)
        st = ctx.state
        for k in self.outputs:
            st[k] = np.zeros(n)
        st["hru_newsnow"] = np.zeros(n)
        # NFREQ arrays shared with other modules (Tday, RHday, EAday, t_obs)
        st["tday_intvls"] = np.zeros((F, n))
        st["rhday_intvls"] = np.zeros((F, n))
        st["eaday_intvls"] = np.zeros((F, n))
        st["t_obs"] = np.zeros((F, n))
        self.umean = np.zeros(n)
        self.pptD = np.zeros(n)
        elev = p["hru_elev"]
        # 101.3f*pow((293.0f-0.0065f*hru_elev)/293.0f, 5.26f); libm pow per HRU (bit-exact)
        st["Pa"] = np.array([f32(101.3) * math.pow((293.0 - f32(0.0065) * e) / 293.0, f32(5.26)) for e in elev])

    # ------------------------------------------------------------------
    def day_functions(self, ctx: Context) -> None:
        """ReadObs FunctListN for module obs (only at DTindx % Freq == 0)."""
        obsset, clk = ctx.obsset, ctx.clock
        D = clk.DTindx
        F = ctx.Freq
        p = self.p
        st = ctx.state
        src_t = obsset.var_source["t"]
        lapse, elev = p["lapse_rate"], p["hru_elev"]
        # Tday: INTVL(t) then do_t_day / do_t_day_Clim
        if src_t.GoodDay:
            st["tday_intvls"][:] = obsset.function("INTVL", "t", D, self.hru_obs[0], F)
        tday, tobs = st["tday_intvls"], st["t_obs"]
        Fix = lapse * (elev - self.obs_elev[0]) / 100.0
        for tt in range(F):
            tobs[tt] = tday[tt]
            tday[tt] = tday[tt] - Fix
        if self.clim_t:
            for tt in range(F):
                tobs[tt] = tday[tt]
                tday[tt] = tday[tt] + p["ClimChng_t"]
        # RHday: INTVL(rh) then do_rh_day / do_rh_day_Clim (writes EAday)
        if obsset.var_source["rh"].GoodDay:
            st["rhday_intvls"][:] = obsset.function("INTVL", "rh", D, self.hru_obs[0], F)
        self._rh_pass(st, p["ElevChng_flag"])
        if self.clim_t:
            self._rh_pass(st, p["ClimChng_flag"])
        # Umean: AVG(u)
        if obsset.var_source["u"].GoodDay:
            self.umean = obsset.function("AVG", "u", D, self.hru_obs[2], F)
        # pptD: FIRST(ppt) then do_ppt / do_ppt_Clim
        if self.has["ppt"]:
            if obsset.var_source["ppt"].GoodDay:
                self.pptD = obsset.function("FIRST", "ppt", D, self.hru_obs[1], F)
            self.pptD = self.pptD * (1.0 + (elev - self.obs_elev[1]) / 100.0 * p["precip_elev_adj"])
            if self.clim_p:
                self.pptD = self.pptD * p["ClimChng_precip"]

    @staticmethod
    def _rh_pass(st, flag):
        tday, rh, ea, tobs = st["tday_intvls"], st["rhday_intvls"], st["eaday_intvls"], st["t_obs"]
        F, n = tday.shape
        for ii in range(n):
            for tt in range(F):
                t = tday[tt, ii]
                if flag[ii]:
                    ea[tt, ii] = estar_s(t) * rh[tt, ii] / 100.0
                    if tobs[tt, ii] > t:
                        New_es = estar_s(t)
                        if ea[tt, ii] > New_es:
                            ea[tt, ii] = New_es
                            rh[tt, ii] = 100.0
                        else:
                            rh[tt, ii] = ea[tt, ii] / New_es * 100.0
                else:
                    ea[tt, ii] = estar_s(t) * rh[tt, ii] / 100.0

    def _read(self, ctx, name, row):
        return ctx.obsset.read(name, ctx.clock.DTindx, self.hru_obs[row])

    # ------------------------------------------------------------------
    def run(self, ctx: Context) -> None:
        st, p = ctx.state, self.p
        F = ctx.Freq
        n = ctx.nhru
        nstep = ctx.getstep() % F
        tt = ctx.clock.DTindx % F
        elev = p["hru_elev"]
        # interval reads (ReadListN) with their corrections
        u = self._read(ctx, "u", 2)
        P = None
        if self.has["p"]:
            P = self._read(ctx, "p", 1) * (1.0 + (elev - self.obs_elev[1]) / 100.0 * p["precip_elev_adj"])
            if self.clim_p:
                P = P * p["ClimChng_precip"]
        if self.variation == V1:
            Fix = p["lapse_rate"] * (elev - self.obs_elev[0]) / 100.0
            t_max = self._read(ctx, "t_max", 0) - Fix
            t_min = self._read(ctx, "t_min", 0) - Fix
            if self.clim_t:
                t_max = t_max + p["ClimChng_t"]
                t_min = t_min + p["ClimChng_t"]
        if self.variation == V2:
            obs_snow = self._read(ctx, "obs_snow", 3)
            obs_rain = self._read(ctx, "obs_rain", 3)

        tday, rhday, eaday = st["tday_intvls"], st["rhday_intvls"], st["eaday_intvls"]
        hru_t, hru_rh, hru_ea = st["hru_t"], st["hru_rh"], st["hru_ea"]
        hru_p, hru_rain, hru_snow = st["hru_p"], st["hru_rain"], st["hru_snow"]
        newsnow = st["hru_newsnow"]
        Pa = st["Pa"]
        catch, distrib = p["catchadjust"], p["ppt_daily_distrib"]
        srd, t_allrain, t_allsnow = p["snow_rain_determination"], p["tmax_allrain"], p["tmax_allsnow"]
        for hh in range(n):
            hru_t[hh] = tday[tt, hh]
            hru_rh[hh] = rhday[tt, hh]
            hru_ea[hh] = eaday[tt, hh]
            st["hru_estar"][hh] = estar_s(hru_t[hh])
            st["hru_u"][hh] = max(u[hh], 5.0e-2)
            if nstep == 1 or F == 1:
                st["hru_umean"][hh] = self.umean[hh]
                if self.variation in (ORG, V2):
                    Tmean, Tmax, Tmin, RHmean, EAmean = 0.0, -999.0, 999.0, 0.0, 0.0
                    for k in range(F):
                        x = tday[k, hh]
                        Tmean += x
                        if x > Tmax:
                            Tmax = x
                        if x < Tmin:
                            Tmin = x
                        RHmean += rhday[k, hh]
                        EAmean += eaday[k, hh]
                    st["hru_tmean"][hh] = Tmean / F
                    st["hru_tmax"][hh] = Tmax
                    st["hru_tmin"][hh] = Tmin
                    st["hru_eamean"][hh] = EAmean / F
                    st["hru_rhmean"][hh] = RHmean / F
                else:
                    st["hru_tmax"][hh] = t_max[hh]
                    st["hru_tmin"][hh] = t_min[hh]
                    st["hru_tmean"][hh] = (st["hru_tmax"][hh] + st["hru_tmin"][hh]) / 2.0
                    st["hru_eamean"][hh] = hru_ea[hh]
                    st["hru_rhmean"][hh] = hru_rh[hh]
            umean = st["hru_umean"][hh]
            modern = self.compat == "modern"
            if not modern and umean > 8.0:
                umean = 8.0
            if self.variation != V2:
                c = int(catch[hh])
                if c == 1:
                    if modern and umean > 8.0:
                        umean = 8.0
                    catchratio = 0.01 * (-0.387 * sqr(umean) - 2.022 * umean + 100.0)
                    if catchratio < 0.3:
                        catchratio = 0.3
                elif c == 2:
                    catchratio = 1.01 * math.exp(-0.09 * umean)
                    if catchratio > 1.0:
                        catchratio = 1.0
                elif c == 3 and not modern:
                    if P is not None:
                        catchratio = 1.18 * math.exp(-0.18 * st["hru_u"][hh])
                    if self.has["ppt"]:
                        catchratio = math.exp(-0.2 * umean)
                    if catchratio > 1.0:
                        catchratio = 1.0
                elif c == 3:
                    # modern a41bf5af: unbraced nested ifs - only the caps are conditional,
                    # both assignments always run and the second one wins
                    if P is not None and st["hru_u"][hh] > 9.5:
                        st["hru_u"][hh] = 9.5
                    catchratio = 1.18 * math.exp(-0.18 * st["hru_u"][hh])
                    if self.has["ppt"] and umean > 9.5:
                        umean = 9.5
                    catchratio = math.exp(-0.2 * umean)
                    if catchratio > 1.0:
                        catchratio = 1.0
                elif c == 4:      # modern only: Kochendorfer 2017b single-Alter
                    if st["hru_u"][hh] > 7.2:
                        st["hru_u"][hh] = 7.2
                    catchratio = 0.728 * math.exp(-0.23 * st["hru_u"][hh]) + 0.336
                    if catchratio > 1.0:
                        catchratio = 1.0
                else:
                    catchratio = 1.0
                hru_p[hh] = P[hh] if P is not None else 0.0
                if self.has["ppt"]:
                    if not distrib[hh] and t_allsnow[hh] >= st["hru_tmax"][hh]:
                        if ctx.getstep() % F == 1:
                            hru_p[hh] += self.pptD[hh]
                        else:
                            hru_p[hh] += 0.0
                    else:
                        hru_p[hh] += self.pptD[hh] / F
                hru_snow[hh] = 0.0
                hru_rain[hh] = 0.0
                newsnow[hh] = 0
                if int(srd[hh]) == 2:
                    ratio = harder_ratio(hru_t[hh], hru_rh[hh])
                    if hru_p[hh] > 0.0:
                        hru_rain[hh] = hru_p[hh] * ratio
                    hru_snow[hh] = hru_p[hh] * (1.0 - ratio)
                    if hru_snow[hh] > 0.0:
                        st["cumhru_snow_meas"][hh] += hru_snow[hh]
                        hru_snow[hh] /= catchratio
                        newsnow[hh] = 1
                        if hru_rain[hh] > 0.0:
                            hru_p[hh] = hru_rain[hh] + hru_snow[hh]
                        else:
                            hru_p[hh] = hru_snow[hh]
                else:
                    if srd[hh]:
                        Use = ice_bulb(hru_t[hh], hru_rh[hh], Pa[hh])
                    else:
                        Use = hru_t[hh]
                    if hru_p[hh] > 0.0:
                        if Use >= t_allrain[hh]:
                            hru_rain[hh] = hru_p[hh]
                        elif Use <= t_allsnow[hh]:
                            st["cumhru_snow_meas"][hh] += hru_p[hh]
                            hru_snow[hh] = hru_p[hh] / catchratio
                            hru_p[hh] = hru_snow[hh]
                            newsnow[hh] = 1
                        else:
                            if modern:
                                hru_rain[hh] = hru_p[hh] * (Use - t_allsnow[hh]) / (t_allrain[hh] - t_allsnow[hh])
                            else:   # historical: rain fraction increases as it gets colder
                                hru_rain[hh] = hru_p[hh] * (t_allrain[hh] - Use) / (t_allrain[hh] - t_allsnow[hh])
                            st["cumhru_snow_meas"][hh] += (hru_p[hh] - hru_rain[hh])
                            hru_snow[hh] = (hru_p[hh] - hru_rain[hh]) / catchratio
                            hru_p[hh] = hru_rain[hh] + hru_snow[hh]
                            newsnow[hh] = 1
            else:
                hru_rain[hh] = obs_rain[hh]
                hru_snow[hh] = obs_snow[hh]
                hru_p[hh] = hru_rain[hh] + hru_snow[hh]
                newsnow[hh] = 1 if hru_snow[hh] > 0.0 else 0
                st["cumhru_snow_meas"][hh] += hru_snow[hh]
            st["cumhru_rain"][hh] += hru_rain[hh]
            st["cumhru_snow"][hh] += hru_snow[hh]
