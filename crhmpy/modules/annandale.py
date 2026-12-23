"""``Annandale`` and ``walmsley_wind`` modules.

Translated from crhmcode 72c845a9 (GPL-3.0):

* ``Annandale`` - ``modules/coremodules/ClassAnnan.cpp`` ("07/14/11"): short-wave
  radiation from daily temperature range (Annandale et al., 2002).
  Variation 0 writes declared observations ``QsiA``, ``QsiD``, ``QsiS``;
  variation 1 writes variables ``QsiA_Var``, ``QsiD_Var``, ``QsiS_Var``.
* ``walmsley_wind`` - ``modules/coremodules/Classwalmsley_wind.cpp`` ("07/30/08").

Upstream behaviour reproduced on purpose: ``TauAT`` and ``QsiDT`` are module
members, not per-HRU arrays. They are set per HRU at the first interval of
the day; at every other interval all HRUs use the values left by the *last*
HRU. ``MJ_DtoW``/``WtoMJ_D`` are unparenthesised macros (``1E6/86400``,
``86400/1E6``) and are expanded left to right.
"""
from __future__ import annotations


import numpy as np

from ..core import libm
from ..core.cxx import f32
from .base import Context, Module, ParamDecl


class Annandale(Module):
    name = "Annandale"
    upstream = "modules/coremodules/ClassAnnan.cpp"
    upstream_version = "07/14/11"
    variations = (0, 1)
    params = (
        ParamDecl("krs", 0.16, 0.15, 0.2, "()"),
        ParamDecl("hru_elev", 637.0, 0.0, 100000.0, "(m)"),
    )
    outputs = ("hru_SunAct",)

    def init(self, ctx: Context) -> None:
        n = ctx.nhru
        names = ("QsiA", "QsiD", "QsiS") if self.variation == 0 else ("QsiA_Var", "QsiD_Var", "QsiS_Var")
        self.names = names
        for k in ("hru_SunAct",) + names:
            ctx.state[k] = np.zeros(n)
        self.TauAT = 0.0
        self.QsiDT = 0.0

    def run(self, ctx: Context) -> None:
        st, p = ctx.state, self.p
        F = ctx.Freq
        QsiAT = 0.0
        QsiST = 0.0
        QA, QD, QS = (st[k] for k in self.names)
        for hh in range(ctx.nhru):
            nstep = ctx.getstep() % F
            if nstep == 1 or F == 1:
                rng = st["hru_tmax"][hh] - st["hru_tmin"][hh]
                if rng < 0.00001:
                    self.TauAT = 0.0
                else:
                    self.TauAT = p["krs"][hh] * (1.0 + 2.7E-5 * p["hru_elev"][hh]) * libm.pow(rng, f32(0.5))
                self.QsiDT = st["QdroDext"][hh] * self.TauAT * 1E6 / 86400
            if st["QdflatE"][hh] > 1.0:
                QsiAT = st["QdflatE"][hh] * self.TauAT
                QsiST = (st["Qdro"][hh] + st["Qdfo"][hh]) * self.QsiDT / (1E6 / 86400) / st["QdflatD"][hh]
            else:
                QsiAT = 0.0
                QsiST = 0.0
            Temp = self.QsiDT * 86400 / 1E6 - st["QdfoD"][hh]
            den = st["QdflatD"][hh] - st["QdfoD"][hh]
            if Temp <= 0.0 or den <= 0.0:
                Ratio = 0.0
            else:
                Ratio = Temp / den
                if Ratio > 1.0:
                    Ratio = 1.0
            st["hru_SunAct"][hh] = Ratio * st["SunMax"][hh]
            QA[hh] = QsiAT
            QS[hh] = QsiST
            QD[hh] = self.QsiDT


class WalmsleyWind(Module):
    name = "walmsley_wind"
    upstream = "modules/coremodules/Classwalmsley_wind.cpp"
    upstream_version = "07/30/08"
    params = (
        ParamDecl("Zwind", 10.0, 0.0, 100.0, "(m)"),
        ParamDecl("A", 0.0, 0.0, 4.4, "()"),
        ParamDecl("B", 0.0, 0.0, 2.0, "()"),
        ParamDecl("L", 1000.0, 40.0, 1.0e6, "(m)"),
        ParamDecl("Walmsley_Ht", 0.0, -1000.0, 1000.0, "(m)"),
    )
    outputs = ("hru_Uadjust", "hru_Uchange", "WR")

    def init(self, ctx: Context) -> None:
        for k in self.outputs:
            ctx.state[k] = np.zeros(ctx.nhru)

    def run(self, ctx: Context) -> None:
        st, p = ctx.state, self.p
        for hh in range(ctx.nhru):
            Smax = p["B"][hh] * p["Walmsley_Ht"][hh] / p["L"][hh]
            S = Smax * libm.exp(-p["A"][hh] * p["Zwind"][hh] / p["L"][hh])
            st["hru_Uchange"][hh] = S * st["hru_u"][hh]
            st["hru_Uadjust"][hh] = st["hru_Uchange"][hh] + st["hru_u"][hh]
            st["WR"][hh] = st["hru_Uadjust"][hh] / st["hru_u"][hh]
