"""Radiation modules translated from CRHM C++ (crhmcode, GPL-3.0).

* ``global``  -> upstream ``modules/ClassGlobal.cpp`` (Classglobal, 12/19/19)
* ``calcsun`` -> upstream ``modules/Classcalcsun.cpp`` (Classcalcsun, 10/01/13)
* ``longVt``  -> upstream ``modules/ClassLongVt.cpp`` (ClassLongVt, 04/04/22)
* ``netall``  -> upstream ``modules/Classnetall.cpp`` (Classnetall, 03/04/25)

The translations keep the upstream evaluation order and the float32 value of
every ``f``-suffixed literal (see ``crhmpy.core.cxx``).  Comments of the form
``# C++:`` quote the original expression where the order matters.

Known upstream behaviour preserved on purpose (not "fixed"):
* ``Classglobal::air_mass`` computes ``Z = acos(czen)`` in radians but uses it
  in ``96.07995 - Z``, a Kasten-Young style expression whose constant is in
  degrees.  The Python port reproduces the upstream arithmetic.
* ``netall`` uses ``-0.85`` (double) in the daily loop and ``-0.85f`` in the
  interval calculation.
"""
from __future__ import annotations

import numpy as np

from ..core import cxx
from ..core.cxx import f32, f32div, sqr
from .base import Context, Module, ParamDecl

# ----------------------------------------------------------------- literals
_c050572 = f32(0.50572)
_c9607995 = f32(96.07995)
_cm16364 = f32(-1.6364)
_c2247 = f32(2.247)
_c2104 = f32(2.104)
_c1576 = f32(1.576)
_c1279 = f32(1.279)
_c00065 = f32(0.0065)
_c5256 = f32(5.256)
_c091 = f32(0.91)


def _air_mass(czen: np.ndarray) -> np.ndarray:
    """Classglobal::air_mass, vectorised (branches evaluated with masks)."""
    with np.errstate(invalid="ignore", divide="ignore"):
        Z = cxx.cacos(czen)
        oam = np.abs(1.0 / (czen + _c050572 * cxx.cpow(_c9607995 - Z, _cm16364)))
        out = oam.copy()
        m1 = (oam >= 2.9) & (oam < 16.38)
        if m1.any():
            diff = cxx.cpow(10.0, _c2247 * cxx.clog10(oam[m1]) - _c2104)
            out[m1] = oam[m1] - diff
        m2 = (oam >= 16.38) & (oam <= 114.6)
        if m2.any():
            diff = cxx.cpow(10.0, _c1576 * cxx.clog10(oam[m2]) - _c1279)
            out[m2] = oam[m2] - diff
        m3 = ~(oam < 2.9) & ~m1 & ~m2
        out[m3] = 30.0
    return out


class Global(Module):
    name = "global"
    upstream = "modules/ClassGlobal.cpp"
    upstream_version = "12/19/19"
    params = (
        ParamDecl("hru_lat", 51.317, -90.0, 90.0, "deg"),
        ParamDecl("hru_elev", 637.0, 0.0, 100000.0, "m"),
        ParamDecl("hru_GSL", 0.0, -90.0, 90.0, "deg"),
        ParamDecl("hru_ASL", 0.0, -360.0, 360.0, "deg"),
        ParamDecl("Time_Offset", 0.0, -12.0, 12.0, "h"),
    )
    outputs = ("QdroD", "QdroDext", "QdfoD", "Qdro", "Qdfo", "Qdflat", "QdflatE", "QdflatD",
               "SolAng", "SunMax", "cosxs", "cosxsflat",
               "pQdro", "pQdfo", "pQdflat", "pQdflatE", "pSol", "pCosxs", "pCosxs0")

    def init(self, ctx: Context) -> None:
        integer, remainder = divmod(cxx.CalcFreq, ctx.Freq)
        if remainder != 0 or integer < 1:
            raise ValueError('"288/(first observation frequency)" must be an integer > one!')
        self._cache = {}
        n = ctx.nhru
        for k in ("QdroD", "QdroDext", "QdfoD", "QdflatD", "SunMax", "Qdro", "Qdfo", "Qdflat",
                  "QdflatE", "SolAng", "cosxs", "cosxsflat"):
            ctx.state[k] = np.zeros(n)
        for k in ("pQdro", "pQdfo", "pQdflat", "pQdflatE", "pSol", "pCosxs", "pCosxs0"):
            ctx.state[k] = np.zeros((ctx.Freq, n))

    def _compute_day(self, Day: int, Freq: int):
        p = self.p
        n = p["hru_lat"].shape[0]
        DEGtoRAD = cxx.DEGtoRAD
        Trans = 0.818
        Dec = cxx.csin((Day - 81) * cxx.DEGtoRAD365) * 0.40928
        Rad_vec = .01676 * cxx.ccos(cxx.M_PI - 0.017262 * (Day - 3)) + 1.0
        Sol = 0.0819 / (Rad_vec * Rad_vec)
        Clat = cxx.ccos(p["hru_lat"] * DEGtoRAD)
        Slat = cxx.csin(p["hru_lat"] * DEGtoRAD)
        Cdec = cxx.ccos(Dec)
        Sdec = cxx.csin(Dec)
        SunMax = np.zeros(n)
        QdroD = np.zeros(n); QdroDext = np.zeros(n); QdfoD = np.zeros(n); QdflatD = np.zeros(n)
        S = {k: np.zeros(n) for k in ("Id", "Diff", "Sol", "cosxs", "cosxs0", "Ext", "Flatd", "Flatf")}
        x = -cxx.ccos(p["hru_ASL"] * DEGtoRAD) * cxx.csin(p["hru_GSL"] * DEGtoRAD)
        y = cxx.csin(p["hru_ASL"] * DEGtoRAD) * cxx.csin(p["hru_GSL"] * DEGtoRAD)
        z = cxx.ccos(p["hru_GSL"] * DEGtoRAD)
        t1 = (x * Slat + z * Clat) * Cdec
        t2 = (-x * Clat + z * Slat) * Sdec
        t10 = Clat * Cdec
        t20 = Slat * Sdec
        Hr_Ang = -cxx.M_PI * (1.0 + p["Time_Offset"] / 12.0)
        elev_corr = cxx.cpow((288.0 - _c00065 * p["hru_elev"]) / 288.0, _c5256)
        slope_diff = sqr(cxx.ccos(p["hru_GSL"] / 2.0 * DEGtoRAD))
        per = cxx.CalcFreq // Freq
        out = {k: np.zeros((Freq, n)) for k in ("pQdro", "pQdfo", "pQdflat", "pQdflatE", "pSol",
                                                 "pCosxs", "pCosxs0")}
        msol = cxx.MINS_int * Sol
        with np.errstate(invalid="ignore"):
            for jj in range(cxx.CalcFreq):
                cosH = cxx.ccos(Hr_Ang)
                Czen = Cdec * Clat * cosH + Sdec * Slat
                pos = Czen > 0.0
                diffuse = np.zeros(n)
                if pos.any():
                    # C++: Sum_Sol = Sum_Sol + M_PI/2.0f - acos(Czen)
                    S["Sol"] = np.where(pos, S["Sol"] + cxx.M_PI / 2.0 - cxx.cacos(Czen), S["Sol"])
                    SunMax = np.where(pos, SunMax + cxx.MINS_int, SunMax)
                    It = msol * Czen
                    cosxs0 = t10 * cosH
                    cosxs0 = cosxs0 + t20
                    m0 = pos & (cosxs0 > 0.0)
                    Oam = None
                    if m0.any():
                        Oam = _air_mass(Czen) * elev_corr
                        S["cosxs0"] = np.where(m0, S["cosxs0"] + cosxs0, S["cosxs0"])
                        Id = msol * cosxs0
                        S["Ext"] = np.where(m0, S["Ext"] + Id, S["Ext"])
                        Id = Id * cxx.cpow(Trans, Oam)
                        d0 = 0.5 * (_c091 * It - Id)
                        diffuse = np.where(m0, d0, 0.0)
                        S["Flatf"] = np.where(m0, S["Flatf"] + d0, S["Flatf"])
                        S["Flatd"] = np.where(m0, S["Flatd"] + Id, S["Flatd"])
                    cosxsL = -y * cxx.csin(Hr_Ang) * Cdec + t1 * cosH
                    cosxsL = cosxsL + t2
                    mL = pos & (cosxsL > 0.0)
                    if mL.any():
                        if Oam is None:
                            Oam = _air_mass(Czen) * elev_corr
                        S["cosxs"] = np.where(mL, S["cosxs"] + cosxsL, S["cosxs"])
                        IdL = msol * cosxsL
                        IdL = IdL * cxx.cpow(Trans, Oam)
                        S["Id"] = np.where(mL, S["Id"] + IdL, S["Id"])
                    diffuse = diffuse * slope_diff
                    S["Diff"] = np.where(pos, S["Diff"] + diffuse, S["Diff"])
                if not ((jj + 1) % per):
                    kk = jj // per
                    out["pQdro"][kk] = S["Id"]
                    out["pQdfo"][kk] = S["Diff"]
                    out["pQdflat"][kk] = S["Flatd"] + S["Flatf"]
                    out["pQdflatE"][kk] = S["Ext"]
                    out["pSol"][kk] = S["Sol"] / per
                    out["pCosxs"][kk] = S["cosxs"] / per
                    out["pCosxs0"][kk] = S["cosxs0"] / per
                    QdroD = QdroD + S["Id"]
                    QdroDext = QdroDext + S["Ext"]
                    QdfoD = QdfoD + S["Diff"]
                    QdflatD = QdflatD + (S["Flatd"] + S["Flatf"])
                    for k in S:
                        S[k] = np.zeros(n)
                Hr_Ang = Hr_Ang + cxx.RADxxMIN
        out.update(SunMax=SunMax / 60.0, QdroD=QdroD, QdroDext=QdroDext, QdfoD=QdfoD, QdflatD=QdflatD)
        return out

    def run(self, ctx: Context) -> None:
        st = ctx.state
        Freq = ctx.Freq
        Period = (ctx.getstep() - 1) % Freq
        if Period == 0 or ctx.getstep() == 1:
            Day = ctx.clock.julian_now()
            if Freq <= 1:
                Day -= 1
            day = self._cache.get(Day)
            if day is None:
                day = self._cache[Day] = self._compute_day(Day, Freq)
            for k, v in day.items():
                st[k] = v.copy()
        st["Qdro"] = st["pQdro"][Period] * 1E6 / 86400 * Freq
        st["Qdfo"] = st["pQdfo"][Period] * 1E6 / 86400 * Freq
        st["Qdflat"] = st["pQdflat"][Period] * 1E6 / 86400 * Freq
        st["QdflatE"] = st["pQdflatE"][Period] * 1E6 / 86400 * Freq
        st["SolAng"] = st["pSol"][Period].copy()
        st["cosxs"] = st["pCosxs"][Period].copy()
        st["cosxsflat"] = st["pCosxs0"][Period].copy()


class Calcsun(Module):
    """VARIATION_ORG=0 (SunAct, else Qsi), 1 (Qsi), 2 (QsiD_Obs), 3 (QsiD_Var)."""
    name = "calcsun"
    upstream = "modules/Classcalcsun.cpp"
    upstream_version = "10/01/13"
    variations = (0, 1, 2, 3)
    outputs = ("hru_SunAct",)
    obs_functions = (((0, 1), "Qsi", "Qsitot", "DTOT"),)

    def init(self, ctx: Context) -> None:
        ctx.state["hru_SunAct"] = np.zeros(ctx.nhru)
        has = ctx.obs.__contains__
        if self.variation == 0 and not has("SunAct"):
            ctx.warn(f"'{self.name} (calcsun)' sunshine hours observation missing. Using Qsi instead.")
            if not has("Qsitot"):
                raise ValueError("'calcsun' Qsi interval observation missing.")
        if self.variation == 1 and not has("Qsitot"):
            raise ValueError("'calcsun' Qsi interval observation missing.")
        if self.variation == 2 and not has("QsiD_Obs"):
            raise ValueError("'calcsun' QsiD_Obs daily observation missing.")

    def run(self, ctx: Context) -> None:
        Freq = ctx.Freq
        nstep = ctx.getstep() % Freq
        if not (nstep == 1 or Freq == 1):
            return
        st = ctx.state
        QdfoD, QdflatD, SunMax = st["QdfoD"], st["QdflatD"], st["SunMax"]
        v = self.variation
        if v == 0 and "SunAct" in ctx.obs:
            st["hru_SunAct"] = np.array(ctx.obs["SunAct"](ctx), float)
            return
        if v in (0, 1):
            Temp = ctx.obs["Qsitot"](ctx) * 86400 / 1E6 / Freq - QdfoD
        elif v == 2:
            Temp = ctx.obs["QsiD_Obs"](ctx) * 86400 / 1E6 - QdfoD
        else:
            Temp = st["QsiD_Var"] * 86400 / 1E6 - QdfoD
        # C++ tests Temp != -9999 (set only when SunAct used); always true here.
        denom = QdflatD - QdfoD
        with np.errstate(divide="ignore", invalid="ignore"):
            Ratio = np.where((Temp <= 0.0) | (denom <= 0.0), 0.0, np.minimum(Temp / denom, 1.0))
        st["hru_SunAct"] = Ratio * SunMax


class LongVt(Module):
    """VARIATION_ORG=0 (Qsi daily avg), 1 (QsiDObs), 2 (QsiD_Var), 3 (Qli obs)."""
    name = "longVt"
    upstream = "modules/ClassLongVt.cpp"
    upstream_version = "04/04/22"
    variations = (0, 1, 2, 3)
    params = (
        ParamDecl("Vt", 0.3, 0.0, 1.0),
        ParamDecl("epsilon_s", 0.98, 0.0, 1.0),
    )
    outputs = ("tau", "Qli_Var", "QliVt_Var", "Qli")
    obs_functions = (((0,), "Qsi", "QsiDavg", "AVG"),)

    _c124 = f32(1.24)
    _c10 = f32(10.0)
    _c17 = f32div(1.0, 7.0)    # C++: 1.0f/7.0f evaluated in float
    _c044 = f32(0.44)
    _c018 = f32(0.18)

    def init(self, ctx: Context) -> None:
        for k in ("tau", "Qli_Var", "QliVt_Var"):
            ctx.state[k] = np.zeros(ctx.nhru)
        if self.variation != 3:
            ctx.state["Qli"] = np.zeros(ctx.nhru)
        if self.variation == 0 and "QsiDavg" not in ctx.obs:
            raise ValueError("'longVt' using Qsi observation to calculate tau. "
                             "Qsi appears to be a declared obs instead of read from a file.")

    def run(self, ctx: Context) -> None:
        st = ctx.state
        Freq = ctx.Freq
        nstep = ctx.getstep() % Freq
        if nstep == 1 or Freq == 1:
            QdroDext = st["QdroDext"]
            ok = QdroDext >= 0.001
            tau = st["tau"]
            v = self.variation
            src = None
            if v == 0:
                src = ctx.obs["QsiDavg"](ctx)
            elif v == 1:
                src = ctx.obs["QsiDObs"](ctx)
            elif v == 2:
                src = st["QsiD_Var"]
            with np.errstate(divide="ignore", invalid="ignore"):
                if src is not None:
                    tau = np.where(ok, src * 86400 / 1E6 / QdroDext, 0.8)
                else:
                    tau = np.where(ok, tau, 0.8)
            st["tau"] = tau
        t, ea, rh = st["hru_t"], st["hru_ea"], st["hru_rh"]
        Tm, sbc = cxx.Tm, cxx.sbc
        if self.variation != 3:
            Qli_Var = (self._c124 * cxx.cpow((ea * self._c10) / (t + Tm), self._c17)
                       * (1.0 + self._c044 * rh / 100.0 - self._c018 * st["tau"])
                       * sbc * cxx.cpow(t + Tm, 4.0))
        else:
            Qli_Var = np.array(ctx.obs["Qli"](ctx), float)
        st["Qli_Var"] = Qli_Var
        Vt, eps = self.p["Vt"], self.p["epsilon_s"]
        st["QliVt_Var"] = (1.0 - Vt) * Qli_Var + Vt * eps * sbc * cxx.cpow(t + Tm, 4.0)
        if self.variation != 3:
            st["Qli"] = st["QliVt_Var"].copy()


class Netall(Module):
    name = "netall"
    upstream = "modules/Classnetall.cpp"
    upstream_version = "03/04/25"
    outputs = ("net", "Rn", "netD", "RnD", "RnD_POS", "cum_net")

    _m085f = f32(-0.85)
    _c273 = f32(273.0)
    _cm039 = f32(-0.39)
    _c0093 = f32(0.093)
    _c026 = f32(0.26)
    _c081 = f32(0.81)
    _c0024 = f32(0.024)
    _c0974 = f32(0.974)
    _c135 = f32(1.35)
    _c268 = f32(2.68)
    _c22 = f32(2.2)
    _c385 = f32(3.85)
    _c2501 = f32(2.501)
    _c0002361 = f32(0.002361)

    def init(self, ctx: Context) -> None:
        for k in self.outputs:
            ctx.state[k] = np.zeros(ctx.nhru)

    def run(self, ctx: Context) -> None:
        st = ctx.state
        Freq = ctx.Freq
        SB = cxx.SB
        S, Smax, Alb = st["hru_SunAct"], st["SunMax"], st["Albedo"]
        pos_max = Smax > 0.0
        with np.errstate(divide="ignore", invalid="ignore"):
            r = S / Smax
        nstep = ctx.getstep() % Freq
        if nstep == 1 or Freq == 1:
            netD = np.zeros_like(S); RnD = np.zeros_like(S); RnD_POS = np.zeros_like(S)
            tday, eaday = st["tday_intvls"], st["eaday_intvls"]
            for ff in range(Freq):
                with np.errstate(invalid="ignore"):
                    nl = (-0.85 + 0.97 * SB * cxx.cpow(tday[ff] + self._c273, 4.0)
                          * (self._cm039 + self._c0093 * np.sqrt(eaday[ff]))
                          * (self._c026 + self._c081 * r))
                    netlong = np.where(pos_max, nl, -0.85)
                    sw = ((self._c0024 + self._c0974 * cxx.cpow(r, self._c135)) * st["pQdro"][ff]
                          + (self._c268 + self._c22 * r - self._c385 * sqr(r)) * st["pQdfo"][ff])
                shortw = np.where((S > 0.0) & pos_max, sw,
                                  self._c0024 * st["pQdro"][ff] + self._c268 * st["pQdfo"][ff])
                Net = shortw * (1.0 - Alb) + netlong / Freq
                netD = netD + Net
                Net = Net / (self._c2501 - self._c0002361 * tday[ff])
                RnD = RnD + Net
                RnD_POS = np.where(Net > 0.0, RnD_POS + Net, RnD_POS)
            st["netD"], st["RnD"], st["RnD_POS"] = netD, RnD, RnD_POS
        t, ea = st["hru_t"], st["hru_ea"]
        with np.errstate(invalid="ignore"):
            nl = (self._m085f + 0.97 * SB * cxx.cpow(t + self._c273, 4.0)
                  * (self._cm039 + self._c0093 * np.sqrt(ea))
                  * (self._c026 + self._c081 * r))
            netlong = np.where(pos_max, nl, -0.85)
            sw = ((self._c0024 + self._c0974 * cxx.cpow(r, self._c135)) * st["Qdro"] * 86400 / 1E6
                  + (self._c268 + self._c22 * r - self._c385 * sqr(r)) * st["Qdfo"] * 86400 / 1E6)
        shortw = np.where((S > 0.0) & pos_max, sw,
                          (self._c0024 * st["Qdro"] + self._c268 * st["Qdfo"]) * 86400 / 1E6)
        net = (shortw * (1.0 - Alb) + netlong) / Freq
        st["net"] = net
        st["Rn"] = net / (self._c2501 - self._c0002361 * t)
        st["cum_net"] = st["cum_net"] + net


class Basin(Module):
    """Classbasin (modules/coremodules/ClassBasin.cpp, "02/24/12").

    Declares the basin geometry parameters.  ``init`` replaces ``basin_area``
    by the sum of ``hru_area`` when the two differ by more than 0.1 %
    (``const_cast`` write; through ``SqueezeParams`` every module sharing
    ``basin_area`` sees the new value).  Identical in modern crhmcode.
    """
    name = "basin"
    upstream = "modules/coremodules/ClassBasin.cpp"
    upstream_version = "02/24/12"
    params = (
        ParamDecl("basin_area", 3, 1e-6, 1e9, "(km^2)", dim="basin"),
        ParamDecl("hru_area", 1, 1e-6, 1e9, "(km^2)"),
        ParamDecl("hru_lat", 51.317, -90.0, 90.0, "(deg)"),
        ParamDecl("hru_elev", 637, 0.0, 100000.0, "(m)"),
        ParamDecl("hru_GSL", 0.0, 0.0, 90.0, "(deg)"),
        ParamDecl("hru_ASL", 0.0, 0.0, 360.0, "(deg)"),
    )
    outputs = ()

    def init(self, ctx: Context) -> None:
        totarea = 0.0
        for hh in range(ctx.nhru):
            totarea += float(self.p["hru_area"][hh])
        ba = self.p["basin_area"]
        if abs((totarea - ba[0]) / ba[0]) > 1e-3:
            ba[0] = totarea
            ctx.warn(f"Sum of HRU's area <> Basin area, Basin area made = {totarea:.3g}")

    def run(self, ctx: Context) -> None:
        pass
