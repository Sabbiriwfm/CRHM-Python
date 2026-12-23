"""Energy- and mass-balance snow model (Snobal) and its blowing-snow companion.

Translated from crhmcode 72c845a9 (GPL-3.0):

* ``ClassSnobalBase`` - ``modules/coremodules/ClassSnobalBase.cpp``: the
  two-layer point snow model of Marks et al. (1997) as adapted for CRHM
  (``init_snow``, ``_calc_layers``, ``_layer_mass``, ``_cold_content``,
  ``do_data_tstep``, ``_divide_tstep``, ``_below_thold``, ``_do_tstep``,
  ``_e_bal``, ``_net_rad``, ``_h_le``, ``g_soil``, ``g_snow``, ``_advec``,
  ``_mass_bal``, ``_time_compact``, ``_precip``, ``_drift``, ``_snowmelt``,
  ``_new_density``, ``_adj_snow``, ``_evap_cond``, ``_h2o_compact``,
  ``_adj_layers``, ``_runoff`` and the helpers ``satw``, ``sati``, ``psi``,
  ``ssxfr``, ``heat_stor``, ``new_tsno``, ``efcon``, ``hle1``), with the
  macros of ``modules/newmodules/SnobalDefines.h`` and the constants of
  ``core/GlobalDll.h``.
* ``SnobalCRHM`` - ``modules/coremodules/ClassSnobalCRHM.cpp`` ("11/21/16"),
  variations 0-3 (radiation from ``Qsi``/``Qli`` observations,
  ``Qsisn_Var``/``Qlisn_Var`` from CanopyClearing, ``Qsi`` + ``QliVt_Var``,
  ``QsiS_Var`` + ``QliVt_Var``).
* ``pbsmSnobal`` - ``modules/coremodules/ClasspbsmSnobal.cpp`` ("01/05/17"),
  variations 0-3: PBSM transport/sublimation that hands ``hru_drift`` and
  ``hru_subl`` to Snobal and redistributes drift between HRUs.

Historical (72c845a9) and modern (a41bf5af) code differ in three places, all
reproduced through ``compat``:

* ``_advec``: historical tests the *pointer* ``precip_now`` (always true), so
  the advected heat ``M`` is always evaluated from the sub-step rain/snow
  masses; modern tests ``precip_now[hh]``.
* ``_precip`` with precipitation: historical ``h2o_total += m_rain``; modern
  ``h2o_total += h2o + m_rain``.
* ``satw``: historical uses ``float`` literals (``1.0f``, ``5.02808f``,
  ``1.1344e1f``, ``-3.49149f``, ``1.0e1f``); modern (SnobalDefines.h) uses
  ``double`` literals.

Other upstream behaviour reproduced on purpose:

* ``new_tsno`` clamps the snow temperature to ``CRHM_constants::Tm``
  (273.15 K) although Snobal's freezing point ``FREEZE`` is 273.16 K.
* ``hle1`` failures: invalid heights leave ``H``, ``L_v_E`` and ``E`` at their
  previous values; invalid pressures or non-convergence (``ITMAX``) set them
  to 0.  Conditions that are ``TERMINATE`` errors upstream raise
  ``SnobalTerminate``.
* pbsmSnobal: ``Uten_Prob`` uses ``sqrt(Ustar - Ustn)`` (pbsm uses
  ``min(0, ...)``); the relative humidity passed to ``Pbsm`` is
  ``hru_ea / estar(hru_t)`` (a fraction); the drift taken from the first HRU
  (``distrib[0] > 0``) is added to ``SWE`` without changing ``z_s``; and the
  shared parameter ``inhibit_evap`` is rewritten (see ``snow.py``).
* pbsmSnobal declares ``transport`` without an initial value.  It is read
  before assignment only on the "partly full last HRU of a group" path when
  no earlier HRU of the same call assigned it; that is undefined behaviour
  in C++.  The translation starts it at 0.0 and the verification cases record
  whether that path is reached.

Arithmetic follows the C++ expression by expression (left-to-right, float
literals as float32 values, per-HRU C library ``exp/log/pow``).
"""
from __future__ import annotations

import math

import numpy as np

from ..core import libm
from ..core.cxx import f32, sqr
from .base import Context, Module, ParamDecl, UnsupportedModuleError
from .canopy import _log, _pow, depth_of_snow
from .obs import estar_s
from .snow import P_Beta, P_KARMAN, _f1295, _f1633, pbsm_kernel, probability_threshold_new

ORG, V1, V2, V3 = 0, 1, 2, 3
Tm = 273.15                      # CRHM_constants::Tm


class SnobalTerminate(RuntimeError):
    """An upstream ``CRHMException(..., TERMINATE)`` raised inside Snobal."""


# ---------------------------------------------------------------- SnobalDefines.h
MOL_AIR = 28.9644
MOL_H2O = 18.0153
RGAS = 8.31432e3
CP_W0 = 4217.7
SEA_LEVEL = 1.013246e5
RHO_W0 = 999.87
RHO_ICE = 917.0
FREEZE = 2.7316e2
BOIL = 3.7315e2
STEF_BOLTZ = 5.67032e-8
SNOW_EMISSIVITY = 0.99
CP_AIR = 1.005e3
GRAVITY = 9.80665
VON_KARMAN = 3.5e-1
MIN_SNOW_TEMP = -75
T_MIN = MIN_SNOW_TEMP + FREEZE           # MIN_SNOW_TEMP + FREEZE
DALR = (GRAVITY / CP_AIR)
# core/GlobalDll.h
AH = 1.0
AV = 1.0
ITMAX = 50
PAESCHKE = 7.35
THRESH = 1.e-5
SM, SH, SV = 0, 1, 2
BETA_S = 5.2
BETA_U = 16
VAP_SUB = (2.501 / 2.835)
MAX_DENSITY = 550
BB = 0.4
# TSTEP_REC.h
DATA_TSTEP, NORMAL_TSTEP, MEDIUM_TSTEP, SMALL_TSTEP = 0, 1, 2, 3
DEFAULT_NORMAL_THRESHOLD = 60.0
DEFAULT_MEDIUM_THRESHOLD = 10.0
DEFAULT_SMALL_THRESHOLD = 1.0

_L10 = libm.log(1.e1)
# historical satw float literals
_f502808 = f32(5.02808)
_f11344e1 = f32(1.1344e1)
_fm349149 = -f32(3.49149)


def SPEC_HUM(e, P):
    return ((e) * MOL_H2O / (MOL_AIR * (P) + (e) * (MOL_H2O - MOL_AIR)))


def EVAP(air_d, k, q_dif, z_dif):
    return (air_d * k * (q_dif / z_dif))


def DIFFUS(pa, ts):
    return ((0.65 * (SEA_LEVEL / (pa)) * libm.pow(((ts) / FREEZE), 14.0)) * (0.01 * 0.01))


def LH_VAP(t):
    return (2.5e6 - 2.95573e3 * ((t) - FREEZE))


def LH_FUS(t):
    return (3.336e5 + 1.6667e2 * (FREEZE - (t)))


def LH_SUB(t):
    return (LH_VAP(t) + LH_FUS(t))


def CP_WATER(t):
    return (CP_W0 - 2.55 * ((t) - FREEZE))


def CP_ICE(t):
    return (((0.024928 + (0.00176 * (t))) * 4.186798188) / ((1) * 0.001))


def GAS_DEN(p, m, t):
    return ((p) * (m) / (RGAS * (t)))


def KTS(rho):
    return ((0.0077 * ((rho) / 1000.0) * ((rho) / 1000.0)) * 4.186798188)


def MELT(Q):
    return ((Q) / LH_FUS(FREEZE))


def H2O_LEFT(d, rhos, sat):
    return ((sat * d * RHO_W0 * (RHO_ICE - rhos)) / RHO_ICE)


def DRY_SNO_RHO(rhos, sat):
    return (((rhos) - (sat) * RHO_W0) / (1 - (sat) * RHO_W0 / RHO_ICE))


def MIX_RATIO(e, P):
    return ((MOL_H2O / MOL_AIR) * (e) / ((P) - (e)))


def VIR_TEMP(t, e, P):
    return ((t) / (1. - (1. - MOL_H2O / MOL_AIR) * ((e) / (P))))


def _cdiv(a: float, b: float) -> float:
    """IEEE division as in C (x/0 -> +-inf, 0/0 -> nan)."""
    if b != 0.0:
        return a / b
    if a == 0.0 or a != a:
        return math.nan
    return math.copysign(math.inf, a) * math.copysign(1.0, b)


def satw_historical(tk: float) -> float:
    if tk <= 0.:
        raise SnobalTerminate("satw temperature <= 0.0")
    x = (-7.90298 * (BOIL / tk - 1.0) + _f502808 * libm.log(BOIL / tk) / _L10
         - 1.3816e-7 * (libm.pow(1.0e1, _f11344e1 * (1.0 - tk / BOIL)) - 1.0)
         + 8.1328e-3 * (libm.pow(1.0e1, _fm349149 * (BOIL / tk - 1.0)) - 1.0)
         + libm.log(SEA_LEVEL) / _L10)
    return libm.pow(1.0e1, x)


def satw_modern(tk: float) -> float:
    if tk <= 0.:
        raise SnobalTerminate("satw temperature <= 0.0")
    x = (-7.90298 * (BOIL / tk - 1.0) + 5.02808 * libm.log(BOIL / tk) / _L10
         - 1.3816e-7 * (libm.pow(1.0e1, 1.1344e1 * (1.0 - tk / BOIL)) - 1.0)
         + 8.1328e-3 * (libm.pow(1.0e1, -3.49149 * (BOIL / tk - 1.0)) - 1.0)
         + libm.log(SEA_LEVEL) / _L10)
    return libm.pow(1.0e1, x)


def psi(zeta: float, code: int) -> float:
    if zeta > 0:
        if zeta > 1:
            zeta = 1
        return -BETA_S * zeta
    elif zeta < 0:
        x = math.sqrt(math.sqrt(1.0 - BETA_U * zeta))
        if code == SM:
            return (2.0 * libm.log((1.0 + x) / 2.0) + libm.log((1.0 + x * x) / 2.0)
                    - 2.0 * libm.atan(x) + (math.pi / 2))
        return 2.0 * libm.log((1.0 + x * x) / 2.0)
    return 0.0


def ssxfr(k1, k2, t1, t2, d1, d2):
    return 2.0 * (k1 * k2 * (t2 - t1)) / ((k2 * d1) + (k1 * d2))


def heat_stor(cp, spm, tdif):
    return cp * spm * tdif


def new_tsno(spm, t0, ccon):
    cp = CP_ICE(t0)
    tdif = _cdiv(ccon, (spm * cp))
    tsno = tdif + FREEZE
    if tsno < T_MIN:
        tsno = T_MIN
    elif tsno > Tm:                    # CRHM_constants::Tm, not FREEZE
        tsno = Tm
    return tsno


class _Rec:
    """Per-HRU Snobal record: input_rec, input_deltas, precip_info, tstep_info, computed."""
    __slots__ = ("rec1", "rec2", "deltas", "precip", "tstep", "computed", "time_step", "current_time")

    def __init__(self, Freq: int):
        z = dict(S_n=0.0, I_lw=0.0, T_a=0.0, e_a=0.0, u=0.0, T_g=0.0, F_g=0.0)
        self.rec1 = dict(z)
        self.rec2 = dict(z)
        self.deltas = [dict(z) for _ in range(4)]
        self.precip = [dict(m_pp=0.0, m_rain=0.0, m_snow=0.0, m_drift=0.0, m_subl=0.0, z_snow=0.0)
                       for _ in range(4)]
        dt = 24 * 3600 // Freq
        # (level, time_step, intervals, threshold as float32 - all values exact)
        self.tstep = [(DATA_TSTEP, dt, 0, DEFAULT_NORMAL_THRESHOLD),
                      (NORMAL_TSTEP, dt, 1, DEFAULT_NORMAL_THRESHOLD),
                      (MEDIUM_TSTEP, 24 * 3600 // Freq // 4, 4, DEFAULT_MEDIUM_THRESHOLD),
                      (SMALL_TSTEP, 24 * 3600 // Freq // 60, 15, DEFAULT_SMALL_THRESHOLD)]
        self.computed = [0, 0, 0, 0]
        self.time_step = 0
        self.current_time = 0


# variables held in ctx.state: (state name, attribute name, integer)
_STATE = [
    ("layer_count", "layer_count", True), ("isothermal", "isothermal", True), ("snowcover", "snowcover", True),
    ("R_n", "R_n", False), ("H", "H", False), ("L_v_E", "L_v_E", False), ("G", "G", False), ("M", "M", False),
    ("delta_Q", "delta_Q", False), ("G_0", "G_0", False), ("delta_Q_0", "delta_Q_0", False),
    ("cc_s_0", "cc_s_0", False), ("cc_s_l", "cc_s_l", False), ("cc_s", "cc_s", False), ("h2o", "h2o", False),
    ("E_s", "E_s", False), ("E", "E", False), ("E_s_0", "E_s_0", False), ("E_s_l", "E_s_l", False),
    ("melt", "melt", False), ("ro_predict", "ro_predict", False), ("h2o_total", "h2o_total", False),
    ("E_s_int", "E_s_int", False), ("E_int", "E_int", False), ("E_s_0_int", "E_s_0_int", False),
    ("E_s_l_int", "E_s_l_int", False), ("melt_direct_int", "melt_direct_int", False), ("sum", "sum", False),
    ("SWE_change", "SWE_change", False), ("snowmelt_int", "snowmelt_int", False),
    ("snowmeltD", "snowmeltD", False), ("snowmeltD_acc", "snowmeltD_acc", False),
    ("cumsnowmelt", "cumsnowmelt", False), ("z_s_0", "z_s_0", False), ("z_s_l", "z_s_l", False),
    ("z_s", "z_s", False), ("rho", "rho", False), ("m_s_0", "m_s_0", False), ("m_s_l", "m_s_l", False),
    ("SWE", "m_s", False), ("T_s_0", "T_s_0", False), ("T_s_l", "T_s_l", False), ("T_s", "T_s", False),
    ("h2o_sat", "h2o_sat", False), ("h2o_vol", "h2o_vol", False), ("h2o_max", "h2o_max", False),
    ("z_snow", "z_snow", False), ("h2o_sat_snow", "h2o_sat_snow", False), ("precip_now", "precip_now", True),
    ("T_rain", "T_rain", False), ("T_snow", "T_snow", False), ("S_n_L", "S_n", False),
    ("I_lw_L", "I_lw", False), ("T_a_L", "T_a", False), ("e_a_L", "e_a", False), ("u_L", "u", False),
    ("T_g_L", "T_g", False), ("F_g_L", "F_g", False), ("m_precip_L", "m_precip", False),
    ("rain_on_snow", "m_rain", False), ("m_snow_L", "m_snow", False), ("m_drift_L", "m_drift", False),
    ("m_subl_L", "m_subl", False), ("rho_snow_L", "rho_snow", False), ("T_pp_L", "T_pp", False),
    ("P_a", "P_a", False), ("m_precip_cum", "m_precip_cum", False), ("m_rain_cum", "m_rain_cum", False),
    ("m_snow_cum", "m_snow_cum", False), ("m_drift_cum", "m_drift_cum", False),
    ("m_subl_cum", "m_subl_cum", False), ("E_s_cum", "E_s_cum", False),
    ("melt_direct_cum", "melt_direct_cum", False), ("stop_no_snow", "stop_no_snow", True),
    ("snow_store", "snow_store", False),
]
_ATTRS = [a for _, a, _ in _STATE]


class _HRU:
    """Scalar view of one HRU's Snobal variables (C++ ``var[hh]``)."""
    __slots__ = tuple(_ATTRS)


class SnobalCRHM(Module):
    name = "SnobalCRHM"
    upstream = "modules/coremodules/ClassSnobalCRHM.cpp + ClassSnobalBase.cpp"
    upstream_version = "11/21/16"
    variations = (0, 1, 2, 3)
    params = (
        ParamDecl("relative_hts", 0, 0, 1, "()", integer=True),
        ParamDecl("z_g", 0.01, 0.1, 1.0, "(m)"),
        ParamDecl("z_u", 1.0, 0.0, 10.0, "(m)"),
        ParamDecl("z_T", 1.0, 0.0, 10.0, "(m)"),
        ParamDecl("z_0", 0.001, 0.0001, 0.1, "(m)"),
        ParamDecl("max_z_s_0", 0.1, 0.0, 0.35, "(m)"),
        ParamDecl("max_h2o_vol", 0.0001, 0.0001, 0.2, "()"),
        ParamDecl("hru_elev", 637, 0.0, 100000.0, "(m)"),
        ParamDecl("basin_area", 3, 1e-6, 1e9, "(km^2)", dim="basin"),
        ParamDecl("hru_area", 1, 1e-6, 1e9, "(km^2)"),
        ParamDecl("hru_rho_snow", 100, 50, 1000, "(kg/m^3)"),
        ParamDecl("hru_T_g", -4, -50, 50, "(C)"),
        ParamDecl("hru_F_g", 0, -50, 50, "(W/m^2)"),
        ParamDecl("T_g_or_G_flux", 0, 0, 1, "()"),
        ParamDecl("rain_soil_snow", 0, 0, 1, "()", integer=True),
        ParamDecl("KT_sand", 0.08, 0.01, 3.0, "()"),
    )
    outputs = tuple(s for s, _, _ in _STATE)

    def __init__(self, variation=0, param_values=None, compat="historical"):
        super().__init__(variation, param_values, compat)
        self.satw = satw_historical if compat == "historical" else satw_modern
        self.advec_pointer_test = compat == "historical"
        self.precip_adds_h2o = compat == "modern"

    # ------------------------------------------------------------------ init
    def init(self, ctx: Context) -> None:
        n = ctx.nhru
        st, p = ctx.state, self.p
        for s in self.outputs:
            st[s] = np.zeros(n)
        obsset = ctx.obsset
        need = {ORG: ("Qsi", "Qli"), V2: ("Qsi",)}.get(self.variation, ())
        for o in need:
            if obsset is None or o not in obsset:
                raise ValueError(f"Observation: '{o}', not in Data file. Requested by '{self.name}'")
        self.has_T_g = obsset is not None and "T_g" in obsset
        self.has_F_g = obsset is not None and "F_g" in obsset
        if not self.has_T_g:
            ctx.warn(f"'{self.name} (SnobalCRHM)' ground temperature T_g observation not available "
                     "using parameter hru_T_g.")
        if not self.has_F_g:
            ctx.warn(f"'{self.name} (SnobalCRHM)' ground flux F_g observation not available "
                     "using parameter hru_F_g.")
        self.recs = [_Rec(ctx.Freq) for _ in range(n)]
        # ClassSnobalBase::init
        P_a, T_s, T_s_0, T_s_l, rho = st["P_a"], st["T_s"], st["T_s_0"], st["T_s_l"], st["rho"]
        for hh in range(n):
            P_a[hh] = f32(101.3) * libm.pow((293.0 - f32(0.0065) * p["hru_elev"][hh]) / 293.0, f32(5.26)) * 1000.0
            T_s[hh] = T_s_0[hh] = T_s_l[hh] = -75.0
            rho[hh] = 218.0
            # every other value starts at 0 (explicitly or as a fresh declared variable)
        # ClassSnobalCRHM::init: snow_store = snowmeltD = 0 (already)

    # ----------------------------------------------------------- per-HRU sync
    def _load(self, st, hh) -> _HRU:
        v = _HRU()
        for s, a, integer in _STATE:
            x = st[s][hh]
            setattr(v, a, int(x) if integer else float(x))
        return v

    def _store(self, st, hh, v: _HRU) -> None:
        for s, a, _ in _STATE:
            st[s][hh] = getattr(v, a)

    # ------------------------------------------------------------------- run
    def run(self, ctx: Context) -> None:
        st, p = ctx.state, self.p
        n = ctx.nhru
        F = ctx.Freq
        step = ctx.getstep()
        nstep = step % F
        var = self.variation
        Albedo = st["Albedo"]
        T_a_X, e_a_X, u_X = st["hru_t"], st["hru_ea"], st["hru_u"]
        m_precip_X, m_snow_X = st["net_p"], st["net_snow"]
        m_drift_X, m_subl_X = st["hru_drift"], st["hru_subl"]
        m_rain_X = st["net_rain"]
        if var in (ORG, V2):
            Qsi = ctx.obs["Qsi"](ctx)
        if var == ORG:
            Qli = ctx.obs["Qli"](ctx)
        T_g_Obs = ctx.obs["T_g"](ctx) if self.has_T_g else None
        F_g_Obs = ctx.obs["F_g"](ctx) if self.has_F_g else None

        if step == 1:
            m_s, z_s, rho, lc = st["SWE"], st["z_s"], st["rho"], st["layer_count"]
            for hh in range(n):
                if m_s[hh] <= 0:
                    lc[hh] = 0
                else:
                    if z_s[hh] <= 0.0:
                        rho[hh] = 0.0
                    else:
                        rho[hh] = m_s[hh] / z_s[hh]
                    if lc[hh] <= 0:
                        lc[hh] = 1

        for hh in range(n):
            self.hh = hh
            self.v = v = self._load(st, hh)
            self.r = r = self.recs[hh]
            v.T_s += Tm
            v.T_s_0 += Tm
            v.T_s_l += Tm
            v.T_snow += Tm
            v.T_rain += Tm
            v.SWE_change = -v.m_s
            rec2 = r.rec2
            if var == ORG:
                rec2["S_n"] = Qsi[hh] * (1.0 - Albedo[hh])
                rec2["I_lw"] = Qli[hh]
            elif var == V1:
                rec2["S_n"] = st["Qsisn_Var"][hh] * (1.0 - Albedo[hh])
                rec2["I_lw"] = st["Qlisn_Var"][hh]
            elif var == V2:
                rec2["S_n"] = Qsi[hh] * (1.0 - Albedo[hh])
                rec2["I_lw"] = st["QliVt_Var"][hh]
            else:
                rec2["S_n"] = st["QsiS_Var"][hh] * (1.0 - Albedo[hh])
                rec2["I_lw"] = st["QliVt_Var"][hh]
            rec2["S_n"] = float(rec2["S_n"])
            rec2["I_lw"] = float(rec2["I_lw"])
            rec2["T_a"] = float(T_a_X[hh]) + Tm
            rec2["e_a"] = float(e_a_X[hh]) * 1000
            rec2["u"] = float(u_X[hh])
            rec2["F_g"] = float(F_g_Obs[hh]) if F_g_Obs is not None else float(p["hru_F_g"][hh])
            rec2["T_g"] = (float(T_g_Obs[hh]) if T_g_Obs is not None else float(p["hru_T_g"][hh])) + Tm

            msX = float(m_snow_X[hh])
            if msX == 0:
                v.m_snow = 0.0
            if v.snowcover:
                v.m_snow = msX
            else:
                if msX > 0.0:
                    v.snow_store += msX
                v.m_snow = 0.0
            if (nstep == 1 and v.snow_store > 0.0) or v.snow_store > 1.0:
                v.m_snow = v.snow_store
                v.snow_store = 0.0
            if p["rain_soil_snow"][hh] and v.snowcover:
                v.m_precip = float(m_precip_X[hh])
                v.m_rain = float(m_rain_X[hh])
                m_rain_X[hh] = 0.0                       # declputvar net_rain
            else:
                v.m_precip = msX
                v.m_rain = 0.0
            v.m_drift = float(m_drift_X[hh])
            v.m_subl = float(m_subl_X[hh])
            v.rho_snow = float(p["hru_rho_snow"][hh])
            v.m_precip_cum += v.m_precip
            v.m_rain_cum += v.m_rain
            v.m_snow_cum += v.m_snow
            v.m_drift_cum += v.m_drift
            v.m_subl_cum += v.m_subl
            if v.m_snow > 0.0:
                if v.rho_snow <= 0.0:
                    raise SnobalTerminate("Snobal: rho_snow is <= 0.0 with snow > 0.0")
                v.z_snow = v.m_snow / v.rho_snow
            else:
                v.z_snow = 0.0
            v.T_pp = float(T_a_X[hh]) + Tm
            v.snowmelt_int = 0.0
            v.melt_direct_int = 0.0
            v.sum = 0.0
            v.E_s_int = 0.0
            v.E_int = 0.0
            v.E_s_0_int = 0.0
            v.E_s_l_int = 0.0
            v.ro_predict = 0.0
            if step > 1:
                if v.m_precip > 0.0:
                    v.stop_no_snow = 0
                    v.precip_now = 1
                else:
                    if v.layer_count == 0:
                        v.stop_no_snow = 1
                    v.precip_now = 0
                self._drift()
                self.do_data_tstep()
            elif v.m_precip > 0.0:
                ctx.warn("Snobal - cannot handle precipitation during first day of model run")
            Step = step % F
            if Step == 1:
                v.snowmeltD_acc = v.snowmelt_int
            else:
                v.snowmeltD_acc += v.snowmelt_int
            if Step == 0:
                v.snowmeltD = v.snowmeltD_acc
                v.snowmeltD_acc = 0.0
            r.rec1 = dict(rec2)
            v.E_s_cum += v.E_s_int
            v.sum = v.m_s + v.m_drift_cum + v.m_subl_cum + v.cumsnowmelt + v.E_s_cum
            v.SWE_change += v.m_s
            v.cumsnowmelt += v.snowmelt_int
            v.melt_direct_cum += v.melt_direct_int
            v.T_s -= Tm
            v.T_s_0 -= Tm
            v.T_s_l -= Tm
            v.T_snow -= Tm
            v.T_rain -= Tm
            self._store(st, hh, v)

    # ------------------------------------------------------- ClassSnobalBase
    def init_snow(self):
        v = self.v
        v.m_s = v.rho * v.z_s
        self._calc_layers()
        if v.layer_count == 0:
            if v.m_s > 0.0:
                v.h2o_total += v.m_s
                v.melt_direct_int += v.m_s
            v.rho = 0.0
            v.m_s = v.cc_s = 0.0
            v.m_s_0 = v.cc_s_0 = 0.0
            v.m_s_l = v.cc_s_l = 0.0
            v.T_s = v.T_s_0 = v.T_s_l = T_MIN
            v.h2o_vol = v.h2o = v.h2o_max = v.h2o_sat = 0.0
        else:
            self._layer_mass()
            v.cc_s_0 = self._cold_content(v.T_s_0, v.m_s_0)
            if v.layer_count == 2:
                v.cc_s_l = self._cold_content(v.T_s_l, v.m_s_l)
            else:
                v.T_s_l = T_MIN
                v.cc_s_l = 0.0
            mhv = float(self.p["max_h2o_vol"][self.hh])
            v.h2o_vol = v.h2o_sat * mhv
            rho_dry = DRY_SNO_RHO(v.rho, v.h2o_vol)
            v.h2o_max = H2O_LEFT(v.z_s, rho_dry, mhv)
            v.h2o = v.h2o_sat * v.h2o_max
            v.stop_no_snow = 0

    def _calc_layers(self):
        v = self.v
        thr = self.r.tstep[SMALL_TSTEP][3]
        mz = float(self.p["max_z_s_0"][self.hh])
        if v.m_s <= thr:
            v.layer_count = 0
            v.z_s = v.z_s_0 = v.z_s_l = 0.0
        elif v.z_s < mz:
            v.layer_count = 1
            v.z_s_0 = v.z_s
            v.z_s_l = 0.0
        else:
            v.layer_count = 2
            v.z_s_0 = mz
            v.z_s_l = v.z_s - v.z_s_0
            if v.z_s_l * v.rho < thr:
                v.layer_count = 1
                v.z_s_0 = v.z_s
                v.z_s_l = 0.0

    def _layer_mass(self):
        v = self.v
        if v.layer_count == 0:
            v.m_s_0 = 0.0
            v.m_s_l = 0.0
        else:
            v.m_s_0 = v.rho * v.z_s_0
            if v.layer_count == 2:
                v.m_s_l = v.rho * v.z_s_l
            else:
                v.m_s_l = 0.0

    @staticmethod
    def _cold_content(temp, mass):
        if temp < FREEZE:
            return heat_stor(CP_ICE(temp), mass, (temp - FREEZE))
        return 0.0

    def do_data_tstep(self):
        v, r = self.v, self.r
        rec1, rec2 = r.rec1, r.rec2
        v.S_n = rec1["S_n"]
        v.I_lw = rec1["I_lw"]
        v.T_a = rec1["T_a"]
        v.e_a = rec1["e_a"]
        v.u = rec1["u"]
        v.T_g = rec1["T_g"]
        v.F_g = rec1["F_g"]
        d = r.deltas[DATA_TSTEP]
        for k in ("S_n", "I_lw", "T_a", "e_a", "u", "T_g", "F_g"):
            d[k] = rec2[k] - rec1[k]
        pi = r.precip[DATA_TSTEP]
        pi["m_drift"] = v.m_drift
        pi["m_subl"] = v.m_subl
        if v.precip_now:
            pi["m_pp"] = v.m_precip
            pi["m_snow"] = v.m_snow
            pi["m_rain"] = v.m_rain
            if pi["m_snow"] > 0.0:
                pi["z_snow"] = v.z_snow
            else:
                pi["z_snow"] = 0.0
            if pi["m_snow"] > 0.0 and pi["m_rain"] > 0.0:
                v.T_snow = FREEZE
                v.h2o_sat_snow = 1.0
                v.T_rain = v.T_pp
            elif pi["m_snow"] > 0.0:
                if v.T_pp < FREEZE:
                    v.T_snow = v.T_pp
                    v.h2o_sat_snow = 0.0
                else:
                    v.T_snow = FREEZE
                    v.h2o_sat_snow = 1.0
            elif pi["m_rain"] > 0.0:
                v.T_rain = v.T_pp
        else:
            pi["m_pp"] = 0.0
            pi["m_snow"] = 0.0
            pi["m_rain"] = 0.0
            pi["z_snow"] = 0.0
        for level in range(NORMAL_TSTEP, SMALL_TSTEP + 1):
            r.computed[level] = 0
        self._divide_tstep(r.tstep[DATA_TSTEP])

    def _divide_tstep(self, tstep):
        v, r = self.v, self.r
        level = tstep[0]
        next_level = level + 1
        nxt = r.tstep[next_level]
        intervals = nxt[2]
        if not r.computed[next_level]:
            cd, nd = r.deltas[level], r.deltas[next_level]
            for k in ("S_n", "I_lw", "T_a", "e_a", "u", "T_g", "F_g"):
                nd[k] = cd[k] / intervals
            cp, np_ = r.precip[level], r.precip[next_level]
            for k in ("m_pp", "m_rain", "m_snow", "m_drift", "m_subl", "z_snow"):
                np_[k] = cp[k] / intervals
            r.computed[next_level] = 1
        ii = 0
        while ii < intervals and not v.stop_no_snow:
            if next_level < SMALL_TSTEP and self._below_thold(nxt[3]):
                if not self._divide_tstep(nxt):
                    return 0
            else:
                if not self._do_tstep(nxt):
                    return 0
            ii += 1
        return 1

    def _below_thold(self, threshold):
        v = self.v
        if v.layer_count == 0:
            return 0
        if v.layer_count == 1:
            return v.m_s < threshold
        return (v.m_s_0 < threshold) or (v.m_s_l < threshold)

    def _do_tstep(self, tstep):
        v, r = self.v, self.r
        r.time_step = tstep[1]
        pi = r.precip[tstep[0]]
        v.m_precip = pi["m_pp"]
        v.m_rain = pi["m_rain"]
        v.m_snow = pi["m_snow"]
        v.m_drift = pi["m_drift"]
        v.m_subl = pi["m_subl"]
        v.z_snow = pi["z_snow"]
        v.h2o_total = 0.0
        v.melt = 0.0
        v.snowcover = int(v.layer_count > 0)
        if not self._e_bal():
            return 0
        self._mass_bal()
        r.current_time += r.time_step
        v.snowmelt_int += v.ro_predict
        v.E_s_int += v.E_s
        v.E_int += v.E
        v.E_s_0_int += v.E_s_0
        v.E_s_l_int += v.E_s_l
        d = r.deltas[tstep[0]]
        v.S_n += d["S_n"]
        v.I_lw += d["I_lw"]
        v.T_a += d["T_a"]
        v.e_a += d["e_a"]
        v.u += d["u"]
        v.T_g += d["T_g"]
        v.F_g += d["F_g"]
        return 1

    def _e_bal(self):
        v, p, hh = self.v, self.p, self.hh
        if v.snowcover:
            self._net_rad()
            if not self._h_le():
                return 0
            if v.layer_count == 1:
                if p["T_g_or_G_flux"][hh]:
                    v.G = v.F_g
                else:
                    v.G = self.g_soil(v.rho, v.T_s_0, v.T_g, v.z_s_0, float(p["z_g"][hh]), v.P_a)
                v.G_0 = v.G
            else:
                if p["T_g_or_G_flux"][hh]:
                    v.G = v.F_g
                else:
                    v.G = self.g_soil(v.rho, v.T_s_l, v.T_g, v.z_s_l, float(p["z_g"][hh]), v.P_a)
                v.G_0 = self.g_snow(v.rho, v.rho, v.T_s_0, v.T_s_l, v.z_s_0, v.z_s_l, v.P_a)
            self._advec()
            v.delta_Q_0 = v.R_n + v.H + v.L_v_E + v.G_0 + v.M
            if v.layer_count == 1:
                v.delta_Q = v.delta_Q_0
            else:
                v.delta_Q = v.delta_Q_0 + v.G - v.G_0
        else:
            v.R_n = 0.0
            v.H = v.L_v_E = v.E = 0.0
            v.G = v.G_0 = 0.0
            v.M = 0.0
            v.delta_Q = v.delta_Q_0 = 0.0
        return 1

    def _net_rad(self):
        v = self.v
        v.R_n = v.S_n + (v.I_lw - SNOW_EMISSIVITY * STEF_BOLTZ * libm.pow(v.T_s_0, 4.0))

    def _h_le(self):
        v, p, hh = self.v, self.p, self.hh
        e_s = self.sati(v.T_s_0)
        sat_vp = self.sati(v.T_a)
        if v.e_a > sat_vp:
            e_a_fix = sat_vp
        else:
            e_a_fix = v.e_a
        z_T, z_u = float(p["z_T"][hh]), float(p["z_u"][hh])
        if not p["relative_hts"][hh]:
            rel_z_T = z_T
            rel_z_u = z_u
        else:
            rel_z_T = z_T - v.z_s
            if rel_z_T < 1.0:
                rel_z_T = 1.0
            rel_z_u = z_u - v.z_s
            if rel_z_u < 1.0:
                rel_z_u = 1.0
        res = self.hle1(v.P_a, v.T_a, v.T_s_0, rel_z_T, e_a_fix, e_s, rel_z_T, v.u, rel_z_u,
                        float(p["z_0"][hh]))
        if res is not None:
            v.H, v.L_v_E, v.E = res
        return 1

    def g_soil(self, rho, tsno, tg, ds, dg, pa):
        if tsno > FREEZE:
            tsno = FREEZE
        k_g = self.efcon(float(self.p["KT_sand"][self.hh]), tg, pa)
        kcs = KTS(rho)
        k_s = self.efcon(kcs, tsno, pa)
        return ssxfr(k_s, k_g, tsno, tg, ds, dg)

    def g_snow(self, rho1, rho2, ts1, ts2, ds1, ds2, pa):
        if ts1 == ts2:
            return 0.0
        kcs1 = KTS(rho1)
        kcs2 = KTS(rho2)
        k_s1 = self.efcon(kcs1, ts1, pa)
        k_s2 = self.efcon(kcs2, ts2, pa)
        return ssxfr(k_s1, k_s2, ts1, ts2, ds1, ds2)

    def _advec(self):
        v = self.v
        if self.advec_pointer_test or v.precip_now:
            v.M = (heat_stor(CP_WATER(v.T_rain), v.m_rain, (v.T_rain - v.T_s_0))
                   + heat_stor(CP_ICE(v.T_snow), v.m_snow, (v.T_snow - v.T_s_0))) / self.r.time_step
        else:
            v.M = 0.0

    def _mass_bal(self):
        v = self.v
        self._time_compact()
        self._precip()
        self._snowmelt()
        self._evap_cond()
        self._h2o_compact()
        self._runoff()
        if v.snowcover:
            if v.layer_count == 1:
                v.T_s_0 = new_tsno(v.m_s_0, v.T_s_0, v.cc_s_0)
                v.T_s = v.T_s_0
            elif v.layer_count == 2:
                if v.isothermal:
                    v.T_s = v.T_s_l = v.T_s_0 = FREEZE
                else:
                    v.T_s_0 = new_tsno(v.m_s_0, v.T_s_0, v.cc_s_0)
                    v.T_s_l = new_tsno(v.m_s_l, v.T_s_l, v.cc_s_l)
                    v.T_s = new_tsno(v.m_s, v.T_s, v.cc_s)

    def _time_compact(self):
        v = self.v
        A = 350.0
        B = 86400.0
        if not v.snowcover or v.rho > A or v.m_s <= 0.0:
            return
        if v.rho > 349:
            v.rho = 349.0
        time = _cdiv(B, (_cdiv(A, v.rho) - 1))
        v.rho = A / (1 + B / (time + self.r.time_step))
        self._new_density()

    def _precip(self):
        v = self.v
        if v.precip_now:
            if v.snowcover:
                self._adj_snow(v.z_snow, v.m_precip)
                h2o_vol_snow = v.h2o_sat_snow * float(self.p["max_h2o_vol"][self.hh])
                v.h2o += H2O_LEFT(v.z_snow, v.rho_snow, h2o_vol_snow)
            else:
                if v.m_snow > 0.0:
                    v.z_s = v.z_snow
                    v.rho = v.rho_snow
                    v.T_s = v.T_snow
                    v.T_s_0 = v.T_snow
                    v.T_s_l = v.T_snow
                    v.h2o_sat = v.h2o_sat_snow
                    self.init_snow()
            if self.precip_adds_h2o:
                v.h2o_total += v.h2o + v.m_rain
            else:
                v.h2o_total += v.m_rain
        else:
            v.h2o_total += v.h2o

    def _drift(self):
        v = self.v
        if v.m_drift - v.m_subl == 0.0 or v.layer_count == 0:
            return
        # both upstream branches are identical
        self._adj_snow(_cdiv(v.m_drift - v.m_subl, v.rho), v.m_drift - v.m_subl)

    def _snowmelt(self):
        v = self.v
        ts = self.r.time_step
        if not v.snowcover:
            v.melt = 0.0
            return
        Q_0 = (v.delta_Q_0 * ts) + v.cc_s_0
        if Q_0 > 0.0:
            v.melt = MELT(Q_0)
            v.cc_s_0 = 0.0
        elif Q_0 == 0.0:
            v.melt = 0.0
            v.cc_s_0 = 0.0
        else:
            v.melt = 0.0
            v.cc_s_0 = Q_0
            if v.m_s < 2.0:
                v.cc_s_0 = 0.0
        if v.layer_count == 2:
            Q_l = ((v.G - v.G_0) * ts) + v.cc_s_l
            if Q_l > 0.0:
                v.melt += MELT(Q_l)
                v.cc_s_l = 0.0
            elif Q_l == 0.0:
                v.cc_s_l = 0.0
            else:
                v.cc_s_l = Q_l
        else:
            Q_l = 0.0
        v.h2o_total += v.melt
        h2o_refrozen = 0.0
        if v.cc_s_0 < 0.0:
            if v.h2o_total > 0.0:
                Q_freeze = v.h2o_total * _cdiv(v.z_s_0, v.z_s) * LH_FUS(FREEZE)
                Q_left = Q_0 + Q_freeze
                if Q_left <= 0.0:
                    h2o_refrozen = v.h2o_total * _cdiv(v.z_s_0, v.z_s)
                    v.cc_s_0 = Q_left
                else:
                    h2o_refrozen = (v.h2o_total * _cdiv(v.z_s_0, v.z_s)) - MELT(Q_left)
                    v.cc_s_0 = 0.0
        if v.layer_count == 2 and v.cc_s_l < 0.0:
            if v.h2o_total > 0.0:
                Q_freeze = v.h2o_total * _cdiv(v.z_s_l, v.z_s) * LH_FUS(FREEZE)
                Q_left = Q_l + Q_freeze
                if Q_left <= 0.0:
                    h2o_refrozen += v.h2o_total * _cdiv(v.z_s_l, v.z_s)
                    v.cc_s_l = Q_left
                else:
                    h2o_refrozen += ((v.h2o_total * _cdiv(v.z_s_l, v.z_s)) - MELT(Q_left))
                    v.cc_s_l = 0.0
        if abs(v.h2o_total - h2o_refrozen) <= 1e-8:
            v.h2o_total = 0.0
        else:
            v.h2o_total -= h2o_refrozen
        if v.layer_count == 2 and v.cc_s_0 == 0.0 and v.cc_s_l == 0.0:
            v.isothermal = 1
        elif v.layer_count == 1 and v.cc_s_0 == 0.0:
            v.isothermal = 1
        else:
            v.isothermal = 0
        if v.melt > 0.0:
            if v.rho <= 0.0:
                v.rho = 750.0
            self._adj_snow(-(v.melt / v.rho), 0.0)
        if v.layer_count == 2:
            v.cc_s = v.cc_s_0 + v.cc_s_l
        else:
            v.cc_s = v.cc_s_0

    def _new_density(self):
        v = self.v
        v.z_s = _cdiv(v.m_s, v.rho)
        self._adj_layers()

    def _adj_snow(self, delta_z_s, delta_m_s):
        v = self.v
        MAX_SNOW_DENSITY = 750.0
        v.z_s += delta_z_s
        v.m_s += delta_m_s
        if v.z_s > 0.0:
            v.rho = v.m_s / v.z_s
        else:
            v.z_s = 0.0
            v.m_s = 0.0
        if v.rho > MAX_SNOW_DENSITY:
            v.rho = MAX_SNOW_DENSITY
            v.z_s = v.m_s / v.rho
            self._adj_layers()
        else:
            if delta_z_s != 0.0:
                self._adj_layers()
            else:
                self._layer_mass()

    def _evap_cond(self):
        v = self.v
        ts = self.r.time_step
        if not v.snowcover:
            v.E_s = 0.0
            return
        v.E_s_0 = v.E * ts
        prev_h2o_tot = v.h2o_total
        if v.h2o_total > 0.0:
            v.h2o_total += (v.E_s_0 * VAP_SUB)
            if v.h2o_total <= 0.0:
                v.h2o_total = 0.0
        if v.layer_count == 0:
            v.E_s_l = 0.0
        else:
            if v.layer_count == 2:
                e_s_l = self.sati(v.T_s_l)
                T_bar = (v.T_g + v.T_s_l) / 2.0
            else:
                e_s_l = self.sati(v.T_s_0)
                T_bar = (v.T_g + v.T_s_0) / 2.0
            q_s_l = SPEC_HUM(e_s_l, v.P_a)
            e_g = self.sati(v.T_g)
            q_g = SPEC_HUM(e_g, v.P_a)
            q_delta = q_g - q_s_l
            rho_air = GAS_DEN(v.P_a, MOL_AIR, T_bar)
            k = DIFFUS(v.P_a, T_bar)
            E_l = EVAP(rho_air, k, q_delta, float(self.p["z_g"][self.hh]))
            v.E_s_l = E_l * ts
            if v.h2o_total > 0.0:
                v.h2o_total += (v.E_s_l * VAP_SUB)
                if v.h2o_total <= 0.0:
                    v.h2o_total = 0.0
        v.E_s = v.E_s_0 + v.E_s_l
        if v.layer_count > 0:
            self._adj_snow(_cdiv(v.E_s + (prev_h2o_tot - v.h2o_total), v.rho) / 2.0, v.E_s)

    def _h2o_compact(self):
        v = self.v
        if (not v.snowcover) or (v.rho > MAX_DENSITY):
            return
        Alocal = MAX_DENSITY - v.rho
        if v.m_s:
            if v.precip_now:
                h2o_added = (v.melt + v.m_rain) / v.m_s
            else:
                h2o_added = v.melt / v.m_s
            if h2o_added > 0.000001:
                v.rho += Alocal / (1 + BB / h2o_added)
                self._new_density()

    def _adj_layers(self):
        v = self.v
        prev_layer_count = v.layer_count
        self._calc_layers()
        if v.layer_count == 0:
            v.rho = 218.0
            if v.m_s > 0.0:
                v.snowmelt_int += v.m_s
                v.melt_direct_int += v.m_s
            v.m_s = v.cc_s = 0.0
            v.m_s_0 = v.cc_s_0 = 0.0
            v.T_s = v.T_s_0 = T_MIN
            if prev_layer_count == 2:
                v.m_s_l = v.cc_s_l = 0.0
                v.T_s_l = T_MIN
            v.h2o_vol = v.h2o = v.h2o_max = v.h2o_sat = 0.0
        else:
            self._layer_mass()
            if prev_layer_count == 1 and v.layer_count == 2:
                v.T_s_l = v.T_s
                v.cc_s_l = self._cold_content(v.T_s_l, v.m_s_l)
            elif prev_layer_count == 2 and v.layer_count == 1:
                v.T_s_l = T_MIN
                v.cc_s_l = 0.0

    def _runoff(self):
        v = self.v
        if (not v.snowcover) or v.layer_count == 0:
            v.ro_predict = v.h2o_total
            return
        mhv = float(self.p["max_h2o_vol"][self.hh])
        m_s_dry = v.m_s - v.h2o_total
        rho_dry = _cdiv(m_s_dry, v.z_s)
        v.h2o_max = H2O_LEFT(v.z_s, rho_dry, mhv)
        if v.h2o_total > v.h2o_max:
            v.ro_predict = v.h2o_total - v.h2o_max
            v.h2o = v.h2o_max
            v.h2o_sat = 1.0
            v.h2o_vol = mhv
            self._adj_snow(0.0, -v.ro_predict)
        else:
            v.ro_predict = 0.0
            v.h2o = v.h2o_total
            v.h2o_sat = _cdiv(v.h2o, v.h2o_max)
            v.h2o_vol = v.h2o_sat * mhv

    # ------------------------------------------------------------- helpers
    def sati(self, tk):
        if tk <= 0.0:
            raise SnobalTerminate("sati temperature <= 0.0")
        if tk > FREEZE:
            return self.satw(tk)
        x = libm.pow(1.e1, -9.09718 * ((FREEZE / tk) - 1.0) - 3.56654 * libm.log(FREEZE / tk) / _L10
                     + 8.76793e-1 * (1.0 - (tk / FREEZE)) + libm.log(6.1071) / _L10)
        return x * 1.e2

    def efcon(self, k, t, p):
        de = DIFFUS(p, t)
        if t > FREEZE:
            lh = LH_VAP(t)
        elif t == FREEZE:
            lh = (LH_VAP(t) + LH_SUB(t)) / 2.0
        else:
            lh = LH_SUB(t)
        e = self.sati(t)
        q = MIX_RATIO(e, p)
        return k + (lh * de * q)

    def hle1(self, press, ta, ts, za, ea, es, zq, u, zu, z0):
        """Returns (h, le, e), or None when upstream leaves the outputs unchanged."""
        if z0 <= 0 or zq <= z0 or zu <= z0 or za <= z0:
            self.hle1_errors = getattr(self, "hle1_errors", 0) + 1
            return None                                    # ier = -2, outputs untouched
        if ta <= 0 or ts <= 0:
            raise SnobalTerminate("temps not K")
        if ea <= 0 or es <= 0 or press <= 0 or ea >= press or es >= press:
            self.hle1_errors = getattr(self, "hle1_errors", 0) + 1
            return (0.0, 0.0, 0.0)
        if (es - 25.0) > self.sati(ts) or (ea - 25.0) > self.satw(ta):
            raise SnobalTerminate("hle1: vapor pressures can't exceed saturation")
        if es > self.sati(ts):
            es = self.sati(ts)
        if ea > self.satw(ta):
            ea = self.satw(ta)
        if u < 0.5:
            u = 0.5
        elif u > 15:
            u = 15.0
        k = VON_KARMAN
        g = GRAVITY
        cp = CP_AIR
        d0 = 2.0 * PAESCHKE * z0 / 3.0
        ltsm = libm.log((zu - d0) / z0)
        ltsh = libm.log((za - d0) / z0)
        ltsv = libm.log((zq - d0) / z0)
        qa = SPEC_HUM(ea, press)
        qs = SPEC_HUM(es, press)
        ta += DALR * za
        dens = GAS_DEN(press, MOL_AIR, VIR_TEMP(math.sqrt(ta * ts), math.sqrt(ea * es), press))
        ustar = k * u / ltsm
        factor = k * ustar * dens
        e = (qa - qs) * factor * AV / ltsv
        h = (ta - ts) * factor * cp * AH / ltsh
        it = 0
        if ta != ts:
            lo = math.inf
            while True:
                last = lo
                lo = _cdiv(ustar * ustar * ustar * dens, (k * g * (h / (ta * cp) + 0.61 * e)))
                ustar = k * u / (ltsm - psi(_cdiv(zu, lo), SM))
                factor = k * ustar * dens
                e = (qa - qs) * factor * AV / (ltsv - psi(_cdiv(zq, lo), SV))
                h = (ta - ts) * factor * AH * cp / (ltsh - psi(_cdiv(za, lo), SH))
                diff = last - lo
                if not (abs(diff) > THRESH):
                    break
                if not (abs(_cdiv(diff, lo)) > THRESH):
                    break
                it += 1
                if not (it < ITMAX):
                    break
        xlh = LH_VAP(ts)
        if ts <= FREEZE:
            xlh += LH_FUS(ts)
        if it >= ITMAX:
            self.hle1_errors = getattr(self, "hle1_errors", 0) + 1
            return (0.0, 0.0, 0.0)
        return (h, xlh * e, e)


class PbsmSnobal(Module):
    name = "pbsmSnobal"
    upstream = "modules/coremodules/ClasspbsmSnobal.cpp"
    upstream_version = "01/05/17"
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
        ParamDecl("Drift_offset", 0.0, -100.0, 100.0, "()"),
        ParamDecl("Drift_slope", 1.0, 0.5, 2.0, "()"),
        ParamDecl("Subl_offset", 0.0, -100.0, 100.0, "()"),
        ParamDecl("Subl_slope", 1.0, 0.5, 2.0, "()"),
    )
    outputs = ("hru_subl", "hru_drift", "DriftH", "SublH", "Drift_out", "Drift_in", "cumSubl", "cumDrift",
               "cumDriftIn", "hru_basin", "DrySnow", "SnowAge", "Prob", "snowdepth")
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
        for k in ("SWE", "z_s", "rho"):          # declputvar: owned by SnobalCRHM
            st.setdefault(k, np.zeros(n))
        st["SWE"][:] = 0.0
        Ht, distrib = p["Ht"], p["distrib"]
        for hh in range(n):
            if hh > 0 and Ht[hh] < Ht[hh - 1] and distrib[hh - 1] > 0:
                ctx.warn(f"'{self.name} (pbsmSnobal)' vegetation heights not in ascending order.")
        for hh in range(n):
            st["hru_basin"][hh] = p["hru_area"][hh] / p["basin_area"][0]
        self.uninitialised_transport_reads = 0

    def run(self, ctx: Context) -> None:
        st, p = ctx.state, self.p
        n = ctx.nhru
        F = ctx.Freq
        Interval = 1.0 / F
        var = self.variation
        SWE, z_s, rho = st["SWE"], st["z_s"], st["rho"]
        net_snow, hru_t, hru_ea = st["net_snow"], st["hru_t"], st["hru_ea"]
        u_src = st["hru_u"] if var in (ORG, V2) else st["hru_Uadjust"]
        Subl, Drift = st["hru_subl"], st["hru_drift"]
        DriftH, SublH, Prob = st["DriftH"], st["SublH"], st["Prob"]
        Drift_out, Drift_in = st["Drift_out"], st["Drift_in"]
        cumDrift, cumSubl, cumDriftIn = st["cumDrift"], st["cumSubl"], st["cumDriftIn"]
        SnowAge, DrySnow = st["SnowAge"], st["DrySnow"]
        hb = st["hru_basin"]
        Ht, N_S, A_S, fetch, distrib = p["Ht"], p["N_S"], p["A_S"], p["fetch"], p["distrib"]
        inhibit_bs, inhibit_subl = p["inhibit_bs"], p["inhibit_subl"]
        transport = 0.0
        transport_set = False

        for hh in range(n):
            hru_u_ = float(u_src[hh])
            if var in (V2, V3):
                hru_u_ = p["u_D"][hh] * hru_u_
            Drift_out[hh] = 0.0
            Drift_in[hh] = 0.0
            Drift[hh] = 0.0
            Subl[hh] = 0.0
            Prob[hh] = 0.0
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
                    if not inhibit_subl[hh]:
                        Subl[hh] = SublH[hh] * Prob[hh]
                    if Drift_out[hh] + Subl[hh] > SWE[hh]:
                        if Drift_out[hh] >= SWE[hh]:
                            Drift_out[hh] = SWE[hh]
                            Subl[hh] = 0.0
                        else:
                            Subl[hh] = SWE[hh] - Drift_out[hh]
                    cumDrift[hh] += Drift_out[hh]
                    cumSubl[hh] += Subl[hh]

        BSL, cumBSL, cumBSG = st["BasinSnowLoss"], st["cumBasinSnowLoss"], st["cumBasinSnowGain"]
        if distrib[0] > 0.0:
            Drft = Drift_out[0] * distrib[0]
            SWE[0] += Drft
            cumDriftIn[0] += Drft
            cumBSG[0] += Drft * hb[0]
        BSL[0] = 0.0
        LastN = 0
        if not inhibit_bs[0] and n == 1:
            BSL[0] = Drift_out[0]
            cumBSL[0] += BSL[0]
        for nn in range(LastN, n):
            if distrib[nn] >= 0.0 and nn + 1 < n:
                continue
            SumDrift = 0.0
            for hhh in range(LastN, nn):
                SumDrift += Drift_out[hhh] * hb[hhh]
            if SumDrift > 0.0:
                for hh in range(LastN + 1, nn + 1):
                    if Ht[hh] > z_s[hh]:
                        SWE_Max = SWE[hh] + rho[hh] * (Ht[hh] - z_s[hh])
                    else:
                        SWE_Max = SWE[hh]
                    if SWE_Max <= 0.0:
                        SWE_Max = Ht[hh]
                    if hh == nn:
                        if distrib[nn] > 0:
                            In = SumDrift / hb[hh]
                            if SWE_Max > SWE[hh] + In:
                                Drift_in[hh] = In
                                cumDriftIn[hh] += Drift_in[hh]
                                transport, transport_set = 0.0, True
                            elif SWE_Max > SWE[hh]:
                                Drift_in[hh] = SWE_Max - SWE[hh]
                                cumDriftIn[hh] += Drift_in[hh]
                                if not transport_set:
                                    self.uninitialised_transport_reads += 1
                                transport -= (In - (SWE_Max - SWE[hh])) * hb[hh]
                                transport_set = True
                            else:
                                transport, transport_set = SumDrift, True
                        elif distrib[nn] < 0:
                            Drift_in[hh] = SumDrift / hb[hh]
                            cumDriftIn[hh] += Drift_in[hh]
                            transport, transport_set = 0.0, True
                        else:
                            transport, transport_set = SumDrift, True
                        BSL[0] += (transport + Drift_out[hh] * hb[hh])
                        cumBSL[0] += (transport + Drift_out[hh] * hb[hh])
                    elif SWE_Max > SWE[hh] and distrib[hh] > 0.0:
                        total = 0.0
                        for jj in range(hh, nn + 1):
                            total += abs(distrib[jj])
                        transport = SumDrift * abs(distrib[hh]) / total / hb[hh]
                        transport_set = True
                        if SWE_Max > SWE[hh] + transport:
                            Drift_in[hh] += transport
                        elif SWE_Max > SWE[hh]:
                            transport = SWE_Max - SWE[hh]
                            Drift_in[hh] += transport
                        else:
                            transport = 0.0
                        SumDrift -= transport * hb[hh]
                        cumDriftIn[hh] += transport
                LastN = nn + 1  # inside "if SumDrift > 0" as in ClasspbsmSnobal::run

        inhibit = p["inhibit_evap"]
        depth = st["snowdepth"]
        for hh in range(n):
            Drift[hh] = Drift_in[hh] - Drift_out[hh]
            if SWE[hh] > 0.0:
                inhibit[hh] = 1
                depth[hh] = depth_of_snow(SWE[hh])
            else:
                inhibit[hh] = 0
                depth[hh] = 0.0


__all__ = ["SnobalCRHM", "PbsmSnobal", "SnobalTerminate", "UnsupportedModuleError"]
