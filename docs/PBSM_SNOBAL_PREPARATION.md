# Preparing PBSM and Snobal integration (v1.30)

> **Status in v1.40: done.** `NO_pbsm`, `pbsm` (#0–3), `ebsm` (#0–3),
> `pbsmSnobal` (#0–3), `SnobalCRHM` with `ClassSnobalBase` (#0–3), `WQ_pbsm`
> and `WQ_pbsmSnobal` are translated and verified bit-identical against both
> C++ engines (`docs/VERIFICATION_v1.40.md`). `Classpbsm_M` is still not
> translated. The text below is the v1.30 pre-translation audit, kept as written.

**Status in v1.30: preparation only.** None of `pbsm`, `ebsm`, `pbsmSnobal`,
`SnobalCRHM` or `NO_pbsm` is translated in v1.30. The engine rejects them
explicitly (`UnsupportedModuleError`). This document records the source audit,
the coupling that the translation has to reproduce, and the verification plan.
All references are to historical crhmcode 72c845a9 under
`crhmcode/src/modules/coremodules/`.

## Why this is the next step

In v1.30, `albedo`, `netall` (with Python albedo) and `CanopyClearing` run as
translated Python, but in the verification runs they still receive **SWE from
the C++ reference** (`run_forced`). SWE is a state variable of the snow
modules. A fully independent snow and radiation chain needs at least
`pbsm` + `ebsm`, or `pbsmSnobal` + `SnobalCRHM`.

## Source inventory

| File | Lines | Role |
|---|---|---|
| `Classpbsm.cpp/.h` | 677 + 69 | Prairie Blowing Snow Model: transport and sublimation, variations 0–3. Writes `SWE` (state), `Drift`, `Subl`, `snowdepth`, `Prob`, `rain_on_snow` and others. |
| `core/GlobalDll.h` `Pbsm(...)` | (inline) | Physics kernel called by `pbsm` (saltation, suspension, sublimation, Eq. 4.x–6.x). Uses `PBSM_constants`. |
| `Classebsm.cpp/.h` | 336 + 65 | Daily energy-budget snowmelt, variations 0–3. Reads `SWE` and writes it back (`declputvar`). |
| `ClassNO_pbsm.cpp/.h` | 85 + 33 | Accumulates `net_snow` into `SWE` without transport. Smallest SWE provider and a good first target. |
| `ClasspbsmSnobal.cpp/.h` | 338 + 69 | PBSM transport feeding Snobal (`SWE`, `z_s`, `rho` via `declputvar`). |
| `ClassSnobalCRHM.cpp/.h` + `ClassSnobalBase.cpp/.h` | 390 + 60, 2241 + 264 | Two-layer energy and mass balance (iSnobal). 33 member functions; `SnobalDefines.h` (279) holds constants and macros. |
| `Classpbsm_M.cpp/.h` | 590 + 68 | Multi-HRU transport variant (later). |

Already translated pieces that these modules use:
* `Common::DepthofSnow`, `Common::Qs`, `Common::Ice_Bulb` (`crhmpy/modules/canopy.py`, `obs.py`)
* `PBSM_constants`: M = 18.01, R = 8313, DICE = 900, LATH = 2.838e6, and the rest
* `CRHM_constants`

## Inputs and outputs

| Module | Gets | Puts / declares |
|---|---|---|
| pbsm #0/#2 | `hru_u`, `hru_t`, `hru_rh`, `hru_newsnow`, `net_snow`, `net_rain` | `SWE`, `Subl`, `Drift`, `DriftH`, `SublH`, `snowdepth`, `Prob`, `rain_on_snow`, cumulative values, `BasinSnowLoss`, **shared parameter `inhibit_evap`** |
| pbsm #1/#3 | `hru_Uadjust` (walmsley_wind) instead of `hru_u` | same |
| pbsm #2/#3 | daily wind regression: `u_D`, `Drift_offset`, `Drift_slope`, `Subl_offset`, `Subl_slope` | same |
| ebsm (all) | `SunMax`, `QdroD`, `QdfoD`, `hru_tmean/tmax/tmin/umean/rhmean`, `hru_SunAct`, `meltflag`, `Albedo`, `net_rain` | `SWE` (putvar), `snowmeltD`, `cumsnowmelt`, `Qmelt`, `net_rainD`, `LW_ebsm`, `u_ebsm` |
| ebsm #1 | `Qnsn_Var` (CanopyClearing) | `Qnsn_Acc` |
| ebsm #2 / #0,#3 | observations `Qnsn` / `QnD` | |
| SnobalCRHM | `hru_t`, `hru_ea`, `hru_u`, `net_p`, `net_snow`, `hru_drift`, `hru_subl`, `Albedo`, `Qsisn_Var`, `Qlisn_Var`, `QliVt_Var`, `QsiS_Var`; observations `Qsi`, `Qli`, `T_g`, `F_g` | `SWE`, `z_s`, `rho`, `T_s*`, `cc_s*`, `h2o*`, `snowmelt_int`, `snowmeltD`, puts `net_rain` |

## Coupling found in v1.30 that the translation must reproduce

1. **pbsm rewrites a shared parameter.** At the end of `Classpbsm::run`, it
   sets `inhibit_evap[hh] = SWE > 0 ? 1 : 0` through `const_cast` on the
   *shared* parameter. `CanopyClearing`, `evap_Resist` and `Soil` read it on
   the next step. The upstream Brandon project shares `inhibit_evap`. C9 found
   this: Python did not see the flag, so the Priestley–Taylor interception
   branch (`Pevap`) differed. v1.30 adds parameter forcing (`param:<name>` in
   `run_forced`) and places `ebsm` before `pbsm` in C9, so that the output SWE
   is pbsm's end value. The translated `pbsm` must write the parameter in the
   same way, and the engine must let a module write a parameter shared with
   another module. A module-specific line in the `.prj` does **not** decouple
   the parameter in the C++ engine; this was checked numerically.
2. **Order-dependent SWE.** `pbsm` and `ebsm` both modify `SWE` in the same
   step. `albedo` (if last) and `CanopyClearing` (on the next step) see
   different stages of it. The engine already respects `.prj` module order.
3. **Albedo ↔ ebsm loop.** `ebsm` reads `Albedo` and `meltflag` from `albedo`,
   and `albedo` reads `SWE` from `ebsm`/`pbsm`. Whichever comes later in the
   module order sees the current step's value; the other sees the previous
   step's value. This already works in v1.30 with SWE forced.
4. **`SWE = 0` at init.** `pbsm` init sets `SWE = 0` (and `SWE_Init`),
   followed by the Initial_State handling.
5. **Historical vs modern Snobal differences** (see `HISTORICAL_VS_MODERN.md`):
   `_advec` tests the pointer `precip_now`; `_precip` adds `h2o_total += m_rain`
   rather than `h2o + m_rain`; `satw` uses float32 literals. These need
   `compat` modes.

## Planned translation and verification order

1. `NO_pbsm`: the SWE accumulator; verified first with the C1 chain (Bad Lake)
   in place of forced SWE.
2. `pbsm` #0–#3 with the `Pbsm` kernel. Stress cases: 12 HRUs, fetch, `Ht`,
   `distrib` (negative fractions included), `inhibit_bs`, `inhibit_subl`,
   walmsley `hru_Uadjust`, daily-wind regression. The shared `inhibit_evap`
   write is implemented.
3. `ebsm` #0–#3 with QnD and Qnsn observations and `Qnsn_Var` from
   CanopyClearing.
4. A **fully independent** Bad Lake and Brandon chain: obs → radiation →
   canopy → netall → pbsm → ebsm → albedo, with no forced input. This is the
   point at which netall/albedo/CanopyClearing count as verified in an
   independent chain.
5. `pbsmSnobal` + `SnobalCRHM` (+ `ClassSnobalBase`), in historical and modern
   modes.

Each step follows the v1.22–v1.30 method: a per-HRU scalar translation with
the C++ evaluation order and float32 literal promotion, then comparison with
the 17-digit historical engine at 1e-12 relative or absolute tolerance, and
the modern engine for the modern mode.
