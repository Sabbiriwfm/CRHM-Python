# Verification report, CRHM-Python v1.40

v1.40 adds the snow modules `NO_pbsm`, `pbsm`, `ebsm`, `pbsmSnobal`,
`SnobalCRHM` (with `ClassSnobalBase`), `WQ_pbsm` and `WQ_pbsmSnobal`, and the
`basin` module's area check. Each was translated line by line from historical
crhmcode 72c845a9 and checked against the modern crhmcode a41bf5af source.
With them, forced SWE is removed from every albedo and canopy verification
case.

**Summary**

* 13 snow cases (S1–S13): every compared value is **bit-identical** to the
  historical engine (Python `compat="historical"`) and to the modern engine
  (Python `compat="modern"`): 167,438,640 values per engine, maximum absolute
  error 0. The 7-substance solute layers of `WQ_pbsm` and `WQ_pbsmSnobal`
  (8,094,240 values) are bit-identical to an instrumented copy of the
  historical engine.
* 9 canopy/albedo cases (C1–C9), now without forced SWE: 174,482,904 values,
  all bit-identical to the historical engine. C1–C8 also bit-identical to the
  modern engine with `compat="modern"`.
* Independence: the observation → radiation → interception → albedo → snow →
  net-radiation chain runs with **no forced input** in S1–S10, S12, S13, C1
  and C8. Where `CanopyClearing` is used (C2–C7, C9, S11) one input is still
  forced: `hru_evap` from `evap` / `evap_Resist`, which are not translated.
  These chains are therefore **not** fully independent, and this report does
  not claim they are.
* Earlier suites re-run at full length after the v1.40 changes, all pass:
  v1.22 obs cases O1–O8 (historical and modern), v1.21 radiation cases,
  v1.30 modern-compat cases C1–C8 and M1, and the pytest regression suite
  (see the end).

Equivalence is shown only for the modules and cases listed. CRHM-Python as a
whole is still not scientifically equivalent to CRHM: infiltration, soil,
evaporation, routing, macros and the soil WQ modules are not translated.

## Reference engines

| Engine | Commit | Build | Output |
|---|---|---|---|
| historical (reference) | 72c845a90a506c0a51b52d3d424f7cb976abe552 | Makefile, g++ -O2 | 17 significant digits (`prec = 17` in ReportStream.cpp) |
| modern | a41bf5afd82c9df43e7bf7d845b3f0c28c9708f8 | CMake Release | 17 significant digits |
| instrumented historical | as historical, plus `fprintf(stderr, ...)` at the end of `ClassWQ_pbsm::run` and `ClassWQ_pbsmSnobal::run` when `WQDUMP=1` | Makefile | solute layers, `%.17g` |

The instrumented engine is needed because the command-line engine of both
commits crashes (SIGSEGV) when any layered (NDEFN/NDEF) variable is listed
in `Display_Variable`; hydrological variables of the WQ modules are compared
through the normal output. `verification/instrument_wq_dump.py` applies the
patch to a copy of the historical checkout.

## Snow cases

All cases run from CRHM projects written by `verification/snow_cases.py`;
`verification/verify_snow.py` runs the C++ engine, runs Python
(`run_python`, or `run_forced` only for S11), compares every displayed
variable at every step and HRU, and computes mass-balance residuals with the
same formulas on both outputs.

* **S1**: upstream Bad Lake project (3 HRUs, 1973–1975 hourly): obs, calcsun,
  intcp, pbsm, albedo, ebsm, netall.
* **S2**: upstream Bad Lake with obs, calcsun, longVt, intcp, pbsmSnobal,
  albedo, SnobalCRHM#2 (Qsi observation + QliVt_Var), netall.
* **S3–S7**: 12 HRUs, both hemispheres, derived multi-station forcing
  (2 years; S7 3-hourly), `distrib` groups with positive, zero and negative
  values (fill, pass, end of group), `inhibit_bs`/`inhibit_subl`, fetch 300–5000
  m, vegetation height 0.05–2 m, `basin_area` that differs from the sum of
  `hru_area` (basin module). pbsm#0–#3 (hru_u, walmsley `hru_Uadjust`, daily
  wind regression with Drift/Subl offset and slope), ebsm#0 (energy branch,
  degree-day/`nfactor` branch with `QnD`, `Use_QnD`, `delay_melt` up to day
  120, `Qe_subl_from_SWE`), ebsm#2 (Qnsn observation), ebsm#3 (QnD
  observation), NO_pbsm (S6).
* **S8–S10**: the same 12 HRUs with pbsmSnobal#1–#3 and SnobalCRHM#0, #2, #3
  (S10 3-hourly): measurement heights 0.5–10 m, roughness 1e-4–0.1 m,
  `max_h2o_vol` 1e-4–0.2, `hru_rho_snow` 50–300, ground temperature from an
  observation (S8) or `hru_T_g`, ground heat flux option `T_g_or_G_flux`.
* **S11**: CanopyClearing#0 → SnobalCRHM#1 (`Qsisn_Var`, `Qlisn_Var` below the
  canopy) with pbsmSnobal#0; `hru_evap` forced.
* **S12, S13**: Bad Lake forcing, 3 HRUs (areas 1, 2, 3; `distrib` 0.5, −0.3,
  1.0), 7 substances with per-HRU, per-substance atmospheric deposition
  (S12, S13) and snowfall concentration (S13).

| Case | Steps x HRUs | Variables | Values (each engine) | Historical: identical | Modern: identical | Max abs error | C++ / Python s (hist) | Forced input |
|---|---|---|---|---|---|---|---|---|
| S1_badlake_pbsm_ebsm | 26280 x 3 | 64 | 4,888,080 | 100.00 % | 100.00 % | 0 | 2.7 / 11.64 | none |
| S2_badlake_snobal2 | 26280 x 3 | 128 | 9,933,840 | 100.00 % | 100.00 % | 0 | 6.13 / 21.65 | none |
| S3_stress_pbsm0_ebsm0 | 17520 x 12 | 64 | 12,877,200 | 100.00 % | 100.00 % | 0 | 9.14 / 37.59 | none |
| S4_stress_pbsm1_ebsm2 | 17520 x 12 | 65 | 13,087,440 | 100.00 % | 100.00 % | 0 | 9.14 / 32.17 | none |
| S5_stress_pbsm2_ebsm3 | 17520 x 12 | 64 | 12,877,200 | 100.00 % | 100.00 % | 0 | 8.63 / 28.27 | none |
| S6_stress_nopbsm_ebsm0 | 17520 x 12 | 49 | 10,301,760 | 100.00 % | 100.00 % | 0 | 6.15 / 12.89 | none |
| S7_stress_pbsm3_ebsm0_3hourly | 5840 x 12 | 65 | 4,362,480 | 100.00 % | 100.00 % | 0 | 3.26 / 15.11 | none |
| S8_stress_snobal0_pbsmsnobal1 | 17520 x 12 | 126 | 25,912,080 | 100.00 % | 100.00 % | 0 | 19.18 / 57.97 | none |
| S9_stress_snobal2_pbsmsnobal2 | 17520 x 12 | 128 | 26,332,560 | 100.00 % | 100.00 % | 0 | 18.77 / 57.98 | none |
| S10_stress_snobal3_pbsmsnobal3_3hourly | 5840 x 12 | 131 | 8,987,760 | 100.00 % | 100.00 % | 0 | 6.93 / 23.89 | none |
| S11_stress_canopy0_snobal1 | 17520 x 12 | 134 | 27,594,000 | 100.00 % | 100.00 % | 0 | 19.98 / 58.22 | hru_evap |
| S12_badlake_wq_pbsm | 17520 x 3 | 67 | 3,381,360 | 100.00 % | 100.00 % | 0 | 1.78 / 9.54 | none |
| S13_badlake_wq_pbsmsnobal | 17520 x 3 | 134 | 6,902,880 | 100.00 % | 100.00 % | 0 | 5.48 / 23.85 | none |

"Identical" is the share of compared values whose 17-digit C++ output and
Python value are equal; "Max abs error" is the largest absolute difference in
either engine comparison. Python is 2–6 times slower than the C++ engine on
these cases, except Brandon (C9), where Python is faster because the C++
output writer dominates.

Solute layers (instrumented engine, historical): S12 `WQ_pbsm` 4,047,120 values,
S13 `WQ_pbsmSnobal` 4,047,120 values, all identical (`SWE_conc`, `Subl_conc`,
`Drift_in_conc`, `Drift_out_conc`, `cumSubl_mWQ`, `cumDriftOut_mWQ`,
`cumDriftIn_mWQ`, `cumSno_mWQ`, and the basin `BasinSnowLoss_mWQ`,
`cumBasinSnowLoss_mWQ`, `cumBasinSnowGain_mWQ`, for 7 substances, every HRU and
step). The WQ modules' code is identical in the modern commit; the modern
solute layers were not dumped.

What the solute comparison exercises (maximum finite value over the two
years, and the number of NaN values out of 367,920 per variable; NaN values
are 0/0 results of the upstream code, equal in C++ and Python):

| Layer | WQ_pbsm (S12) max / NaN | WQ_pbsmSnobal (S13) max / NaN |
|---|---|---|
| `SWE_conc` | 2300 / 0 | 59.3 / 122,640 |
| `cumSno_mWQ` | 158 / 0 | 0 / 0 |
| `cumSubl_mWQ` | 0 / 0 | 31.8 / 0 |
| `cumDriftOut_mWQ` | 0 / 0 | 73.9 / 65,359 |
| `Drift_out_conc` | 0 / 0 | 21.0 / 1,558 |
| `cumDriftIn_mWQ` | 0 / 0 | 0 / 130,711 |
| `Drift_in_conc`, `Subl_conc` | 0 / 0 | 0 / 833 (Drift_in_conc) |

So the checked behaviour is: solute storage from deposition in the snowpack
(both modules), and solute loss with sublimation and outgoing drift
(WQ_pbsmSnobal). Solute gain with incoming drift is never non-zero and
finite in these cases, and `WQ_pbsm` moves no solute with drift because its
SWE stays near zero (upstream `Save`/`Restore` defect, below). N and P release
with melt is not computed in these two upstream modules: `WQ_Soil` reads
`SWE_conc` (planned v1.51–v1.60). These parts are translated but their numbers are not yet
demonstrated by a case.

## Canopy and albedo cases without forced SWE

The v1.30 cases are unchanged except that SWE (and in C9 `inhibit_evap`) are
no longer injected: pbsm/ebsm run in Python, and SWE is now also compared.

| Case | Steps x HRUs | Values | Identical | v1.30 forced inputs | v1.40 forced inputs | C++ / Python s |
|---|---|---|---|---|---|---|
| C1_badlake_intcp_albedo_netall | 26280 x 3 | 3,942,000 | 100.00 % | SWE | none | 3.02 / 10.61 |
| C2_stress_canopy0 | 17520 x 12 | 16,188,480 | 100.00 % | SWE (2), hru_evap | hru_evap | 11.96 / 31.15 |
| C3_stress_canopy1 | 17520 x 12 | 16,188,480 | 100.00 % | SWE (2), hru_evap | hru_evap | 11.78 / 30.03 |
| C4_stress_canopy2 | 17520 x 12 | 16,819,200 | 100.00 % | SWE (2), hru_evap | hru_evap | 12.42 / 31.05 |
| C5_stress_canopy3 | 17520 x 12 | 16,819,200 | 100.00 % | SWE (2), hru_evap | hru_evap | 12.11 / 29.95 |
| C6_stress_canopy4 | 17520 x 12 | 16,819,200 | 100.00 % | SWE (2), hru_evap | hru_evap | 12.36 / 30.63 |
| C7_stress_canopy3_3hourly | 5840 x 12 | 5,606,400 | 100.00 % | SWE (2), hru_evap | hru_evap | 4.2 / 13.0 |
| C8_daily_annandale0_albedo | 1094 x 12 | 695,784 | 100.00 % | SWE | none | 0.74 / 5.64 |
| C9_brandon_canopy3 | 17544 x 58 | 81,404,160 | 100.00 % | SWE (2), hru_evap, inhibit_evap | hru_evap | 143.27 / 64.23 |

C9 uses the upstream Brandon parameters (58 HRUs, 1960–1961) with its own
Annandale#1, walmsley_wind, longVt#2, CanopyClearing#3, netall, ebsm#1 and
pbsm#1. `hru_evap` is still forced from the C++ run (one interval lag,
because CanopyClearing runs before evap).

Modern engine (`verification/verify_compat.py`, `compat="modern"`): C1–C8
bit-identical with the same forcing (C9 was not run in modern mode).

## Mass balance

Residuals are computed from the output variables with the same formula for
the C++ and the Python output. Because every value is bit-identical, the
Python residual equals the C++ residual exactly ("Python minus C++" = 0). The
residuals below are therefore properties of the upstream algorithms, which
CRHM-Python reproduces and does not correct.

| Case | Residual | Formula | Max abs C++ residual (mm) | as fraction of largest cumulative input | Python minus C++ |
|---|---|---|---|---|---|
| S1_badlake_pbsm_ebsm | swe_balance | `SWE + LW_ebsm - (cumSno + cumDriftIn - cumDrift - cumSubl - cumsnowmelt - cumQe_subl)` | 6.11e-12 | 2e-14 | 0 |
| S1_badlake_pbsm_ebsm | basin_drift | `Σ hru_basin·cumDrift + cumBasinSnowGain - Σ hru_basin·cumDriftIn - cumBasinSnowLoss` | 1.16 | 0.0037 | 0 |
| S2_badlake_snobal2 | snobal_mass | `SWE + snow_store - (m_precip_cum + m_drift_cum - m_subl_cum + E_s_cum - cumsnowmelt)` | 15.6 | 0.05 | 0 |
| S2_badlake_snobal2 | basin_drift | `Σ hru_basin·cumDrift + cumBasinSnowGain - Σ hru_basin·cumDriftIn - cumBasinSnowLoss` | 2.31e-14 | 7.4e-17 | 0 |
| S3_stress_pbsm0_ebsm0 | swe_balance | `SWE + LW_ebsm - (cumSno + cumDriftIn - cumDrift - cumSubl - cumsnowmelt - cumQe_subl)` | 4.25e-11 | 6.2e-15 | 0 |
| S3_stress_pbsm0_ebsm0 | basin_drift | `Σ hru_basin·cumDrift + cumBasinSnowGain - Σ hru_basin·cumDriftIn - cumBasinSnowLoss` | 0.326 | 4.8e-05 | 0 |
| S4_stress_pbsm1_ebsm2 | swe_balance | `SWE + LW_ebsm - (cumSno + cumDriftIn - cumDrift - cumSubl - cumsnowmelt - cumQe_subl)` | 2.21e-11 | 3.2e-15 | 0 |
| S4_stress_pbsm1_ebsm2 | basin_drift | `Σ hru_basin·cumDrift + cumBasinSnowGain - Σ hru_basin·cumDriftIn - cumBasinSnowLoss` | 0.332 | 4.8e-05 | 0 |
| S5_stress_pbsm2_ebsm3 | swe_balance | `SWE + LW_ebsm - (cumSno + cumDriftIn - cumDrift - cumSubl - cumsnowmelt - cumQe_subl)` | 4.51 | 0.00066 | 0 |
| S5_stress_pbsm2_ebsm3 | basin_drift | `Σ hru_basin·cumDrift + cumBasinSnowGain - Σ hru_basin·cumDriftIn - cumBasinSnowLoss` | 0.0962 | 1.4e-05 | 0 |
| S7_stress_pbsm3_ebsm0_3hourly | swe_balance | `SWE + LW_ebsm - (cumSno + cumDriftIn - cumDrift - cumSubl - cumsnowmelt - cumQe_subl)` | 1.36e-11 | 2e-15 | 0 |
| S7_stress_pbsm3_ebsm0_3hourly | basin_drift | `Σ hru_basin·cumDrift + cumBasinSnowGain - Σ hru_basin·cumDriftIn - cumBasinSnowLoss` | 0.144 | 2.1e-05 | 0 |
| S8_stress_snobal0_pbsmsnobal1 | snobal_mass | `SWE + snow_store - (m_precip_cum + m_drift_cum - m_subl_cum + E_s_cum - cumsnowmelt)` | 146 | 0.021 | 0 |
| S8_stress_snobal0_pbsmsnobal1 | basin_drift | `Σ hru_basin·cumDrift + cumBasinSnowGain - Σ hru_basin·cumDriftIn - cumBasinSnowLoss` | 0.381 | 5.6e-05 | 0 |
| S9_stress_snobal2_pbsmsnobal2 | snobal_mass | `SWE + snow_store - (m_precip_cum + m_drift_cum - m_subl_cum + E_s_cum - cumsnowmelt)` | 163 | 0.024 | 0 |
| S9_stress_snobal2_pbsmsnobal2 | basin_drift | `Σ hru_basin·cumDrift + cumBasinSnowGain - Σ hru_basin·cumDriftIn - cumBasinSnowLoss` | 0.113 | 1.7e-05 | 0 |
| S10_stress_snobal3_pbsmsnobal3_3hourly | snobal_mass | `SWE + snow_store - (m_precip_cum + m_drift_cum - m_subl_cum + E_s_cum - cumsnowmelt)` | 116 | 0.017 | 0 |
| S10_stress_snobal3_pbsmsnobal3_3hourly | basin_drift | `Σ hru_basin·cumDrift + cumBasinSnowGain - Σ hru_basin·cumDriftIn - cumBasinSnowLoss` | 0.0891 | 1.3e-05 | 0 |
| S11_stress_canopy0_snobal1 | snobal_mass | `SWE + snow_store - (m_precip_cum + m_drift_cum - m_subl_cum + E_s_cum - cumsnowmelt)` | 123 | 0.02 | 0 |
| S13_badlake_wq_pbsmsnobal | snobal_mass | `SWE + snow_store - (m_precip_cum + m_drift_cum - m_subl_cum + E_s_cum - cumsnowmelt)` | 20.9 | 0.095 | 0 |

What the non-zero residuals come from (found by locating the first steps
where each residual changes, in the C++ output):

* **pbsm + ebsm, `swe_balance`**: closes to rounding (< 1e-11 mm) in S1, S3,
  S4, S7. In S5 (historical) a residual of 4.51 mm appears on one step: ebsm's
  bare-ground branch (`SWE <= 0`) sets `LW_ebsm = 0`, discarding liquid water
  that was still held when pbsm transport or sublimation removed the last SWE.
  The modern engine run of S5 (different precipitation phase) does not hit
  this branch with water held.
* **Basin drift, `basin_drift`** (pbsm, 0.1–1.2 mm): in the "cannot handle
  all" branch for the last HRU of a group, upstream does
  `transport -= (In - (SWE_Max - SWE))*hru_basin` and then adds `transport`
  to `BasinSnowLoss`. The excess that leaves the basin is subtracted instead of
  added, so `BasinSnowLoss` can be negative; upstream also adds the net
  `Drift[hh]` of the last HRU rather than its outgoing drift. pbsmSnobal
  closes to rounding in S2 (2e-14 mm) and has the same branch.
* **Snobal, `snobal_mass`** (2–10 % of the largest cumulative input): the
  largest changes occur on the steps where the pack disappears. The cumulative
  counters of that step (`cumsnowmelt`, `m_subl_cum`, `E_s_cum`,
  `m_drift_cum`) then sum to more than the mass that was in the pack. Snowfall
  that falls without snow cover waits in `snow_store` (counted in
  `m_precip_cum` when it falls) and enters the pack later through `m_snow`;
  the formula includes `snow_store`. The remaining residual was not traced to
  single statements in v1.40 and is recorded as an open item.

`pbsmSnobal` and `WQ_pbsm*` read `transport` before it is set in one branch
(uninitialised local in C++; Python starts it at 0.0 and counts such reads).
The counter is 0 in every case, so no result depends on that undefined value.
`SnobalCRHM`'s `hle1` (turbulent fluxes) returned an error code (invalid
heights or vapour pressures, or no convergence) 926–2170 times in S8–S11,
0 times in S2 and S13. Upstream continues with the values that `hle1` leaves
(unchanged outputs, or zeros); Python follows the same paths, and the outputs
of those steps are identical too.

## Defects found and fixed during v1.40 verification

* NumPy's vectorised `power`, `exp`, `log`, `sin`, `cos` differ from glibc by
  one ulp for about 3–5 % of arguments. CRHM calls libm per value.
  `crhmpy.core.cxx` now evaluates these per element with the C library;
  radiation, obs and the observation framework use it. Before, the Snobal
  chain agreed only to about 1e-9 because longwave input differed in the last
  bit; after, it is bit-identical.
* Variation-specific parameters (for example `ebsm#0` `tfactor`, `nfactor`,
  `Use_QnD`) were not read from the project; they kept their defaults. S3
  found this (SWE error 1,903 mm).
* `pbsmSnobal` and `WQ_pbsmSnobal`: `LastN = nn + 1` belongs inside
  `if (SumDrift > 0.0)` (it does in those two upstream modules, not in pbsm
  and WQ_pbsm). S8 found this.
* Declared defaults are clipped to their declared range (upstream Myparser).
* `basin` area check implemented (it changes `hru_basin` in every drift
  module).

## Reproducing

```bash
bash verification/build_reference.sh               # historical + modern, 17 digits
python verification/instrument_wq_dump.py <copy of hist checkout>   # then build it: instrumented engine
python verification/verify_snow.py --upstream <hist checkout> --exe <hist crhm> --work w/snow --dump-exe <instrumented crhm>
python verification/verify_snow.py --upstream <hist checkout> --exe <modern crhm> --compat modern --work w/snowm
python verification/verify_canopy.py --upstream <hist checkout> --exe <hist crhm> --work w/canopy
python verification/verify_compat.py --upstream <hist checkout> --modern-exe <modern crhm> --historical-exe <hist crhm> --work w/compat
python verification/rebudget_snow.py <hist checkout> w/snow historical   # mass-balance table
python -m pytest
```

Results: `verification/results/snow_verification_historical.json`,
`snow_verification_modern.json`, `canopy_verification.json`,
`compat_verification.json`, `snow_historical_vs_modern.json`.

## Regression fixtures

`tests/data/` holds 43 trimmed fixtures (project, observation files trimmed
around the first 40–365 days, 17-digit reference values). v1.40 adds S1–S13
(historical) and S2, S9 (modern), and re-exports C1–C9 and the modern C5
without forced SWE. Each trimmed fixture project was re-run on the C++ engine
and had to reproduce the stored reference exactly.

## Unresolved dependencies and limits

* `hru_evap` from `evap` / `evap_Resist` is still forced wherever
  `CanopyClearing` runs (C2–C7, C9, S11). Translating evaporation (planned
  v1.41–v1.50) removes the last forced input of these chains.
* `pbsm_M` is not translated.
* Projects with `crack`, `Soil`, `Netroute` and the other untranslated
  modules are rejected by `run_python`; verification runs them through
  `run_forced`, which skips modules that write nothing the translated chain
  reads.
* The Snobal mass residual above is upstream behaviour that is not fully
  explained yet.
* WQ solute layers can only be compared through an instrumented engine.
* `WQ_pbsm` reproduces two upstream defects as written: `Save` overwrites
  `SWE` with `SWE_Init`, which keeps SWE near zero (0.68 mm maximum in S12);
  and `BasinSnowGain_mWQ` is read out of bounds (Python writes NaN, the C++
  value is undefined; it is not compared).

## Earlier suites, re-run with v1.40

| Suite | Cases | Result |
|---|---|---|
| v1.22 obs, historical engine (`verify_obs.py`) | O1–O8 | all pass, bit-identical |
| v1.21 radiation, historical engine (`verify_radiation.py`) | A, B, C, D, E1–E3 | all pass |
| v1.30 modern compatibility (`verify_compat.py`) | O1–O8, C1–C8 (now without forced SWE), M1 | all pass, bit-identical |
| v1.30 canopy/albedo (`verify_canopy.py`) | C1–C9, now without forced SWE | all pass, bit-identical (table above) |
| pytest (`python -m pytest`) | 87 tests: 43 fixture cases, unit and framework tests | 86 passed, 1 skipped (needs a compiled engine: `CRHM_EXE`, `CRHM_UPSTREAM`) |

One v1.30 test was rewritten: it checked that the C9 fixture forces
`param:inhibit_evap`, which v1.40 no longer needs; it now checks the
parameter-forcing mechanism directly on C2.
