# Numerical verification, v1.30

**Reference.** The historical engine, crhmcode `72c845a9`, built with 17-digit
output. The only source change is `prec = 7` → `prec = 17` in
`ReportStream.cpp`. This is the reference chosen before v1.22.

**Second engine (new).** The modern engine, crhmcode `a41bf5af`, built the
same way. It is used only to check `compat="modern"`.

**Pass criterion.** At every time step, every HRU and every compared
variable, the relative error is ≤ 1e-12 or the absolute error is ≤ 1e-12.

**Scope.** All earlier results still hold: the v1.22 obs cases (48.6 M values,
bit-identical) and the radiation cases (10.2 M values). Their fixtures are
re-checked by the test suite.

## 1. Canopy, interception and albedo modules against the historical engine

The Python engine runs every translated module in each project
(`run_forced`). The modules that are **not translated yet** are skipped, and
the variables they write are injected from the same C++ run, at the point in
the module order where upstream reads them:

* `SWE` (pbsm/ebsm): the previous step's value before `CanopyClearing`, and
  the current value before `albedo`, which is placed last.
* `hru_evap` (evap / evap_Resist): the previous step's value before
  `CanopyClearing`.
* In C9 only, the shared parameter `inhibit_evap`. Upstream `pbsm` rewrites
  it every step (`SWE > 0 → 1`), and this is forced as `param:inhibit_evap`.
  `ebsm` is placed before `pbsm` so that the output SWE equals pbsm's end
  value.

All other inputs are computed by Python from the `.prj` and `.obs` files:
`obs`, `global`, `calcsun`, `longVt`, `Annandale`, `walmsley_wind`, `intcp`,
`CanopyClearing`, `netall` and `albedo`. That includes the Albedo used by
`netall` and the `net_snow` used by `albedo`.

| Case | HRUs | Steps | What it exercises | Values | Max abs diff | Result |
|---|---|---|---|---|---|---|
| C1_badlake_intcp_albedo_netall | 3 | 26,280 (1973–1975, hourly) | Upstream Bad Lake: obs, calcsun, intcp, netall **with Python albedo**, albedo | 3,863,160 | 4.5e-13 | PASS |
| C2_stress_canopy0 | 12 | 17,520 (2 yr, hourly) | CanopyClearing#0 (Qsi and Qli observations), calcsun#1, longVt#0, walmsley_wind; LAI 0.1–20, Ht 0.3–30 m, Sbar = 0 (NaN → -9999 path), open and canopy HRUs, both hemispheres | 15,978,240 | 9.1e-13 | PASS |
| C3_stress_canopy1 | 12 | 17,520 | CanopyClearing#1 (Qsi observation, QliVt_Var) | 15,978,240 | 9.1e-13 | PASS |
| C4_stress_canopy2 | 12 | 17,520 | CanopyClearing#2 (QsiS_Var from Annandale#1, Qli observation), longVt#2 | 16,608,960 | 9.1e-13 | PASS |
| C5_stress_canopy3 | 12 | 17,520 | CanopyClearing#3 (Annandale#1 + longVt#2), with climate offsets | 16,608,960 | 9.1e-13 | PASS |
| C6_stress_canopy4 | 12 | 17,520 | CanopyClearing#4 (QsiA_Var) | 16,608,960 | 9.1e-13 | PASS |
| C7_stress_canopy3_3hourly | 12 | 5,840 (Freq = 8) | CanopyClearing#3 at 3-hourly steps (unloading uses integer `4032/Freq`) | 5,536,320 | 4.5e-13 | PASS |
| C8_daily_annandale0_albedo | 12 | 1,094 (daily) | obs#1, Annandale#0, intcp, netall, albedo at Freq = 1 | 682,656 | 9.1e-13 | PASS |
| C9_brandon_canopy3 | 58 | 17,544 (1960–1961) | Upstream Brandon parameters: Annandale#1, walmsley_wind, longVt#2, CanopyClearing#3, netall, albedo; out-of-range LAI kept as upstream does | 80,386,608 | 9.1e-13 | PASS |

In total, **172,252,104 values, all pass**, and about 97% of them are
bit-identical. Relative differences above 1e-12 occur only where the value
is close to zero, for example `Qnsn_Var` (up to 1.0e-10 relative at 4.5e-13
absolute) and `net` and `Rn` (5e-12 relative at about 1e-15 absolute). The
cause is the order of floating-point summation, not the algorithm. Results
per variable are in `verification/results/canopy_verification.json`.

**What this does and does not show.** It shows that the Python `albedo`,
`intcp`, `CanopyClearing` (#0–#4), `Annandale` (#0 and #1), `walmsley_wind`
and `netall` with Python albedo reproduce the C++ engine when they get the
same SWE and evaporation. It does **not** yet show a fully independent
obs–radiation–canopy–snow chain. That needs `pbsm`/`ebsm`, which are the
next step (`docs/PBSM_SNOBAL_PREPARATION.md`).

Not compared directly: `Annandale#0` writes `QsiA`/`QsiD`/`QsiS`, and
`CanopyClearing` writes `Ts`, `Qnsn`, `Qsisn`, `Qlisn` and `Qlosn`. These are
*declared observations*, and the C++ command-line engine cannot write them.
They are checked indirectly: through `hru_SunAct` and the downstream modules
(C8), and through the `*_Var` outputs that are the same values.

### Upstream behaviour found and reproduced (not corrected)

1. **pbsm writes a shared parameter.** `inhibit_evap` is declared as a
   parameter, but `pbsm` sets it from SWE every step through `const_cast`.
   CanopyClearing then switches between Granger (`hru_evap`) and
   Priestley–Taylor (`Pevap`) interception loss. A module-specific `.prj`
   line does not separate the parameter from the shared one; this was
   checked on the C++ engine.
2. **Project parameter values are not range-clipped.** Brandon has
   `LAI = 0.001` while the declared range is 0.1–20. CRHMmain keeps the
   value; only declared defaults pass through Myparser, which clips them.
   Python now does the same and issues a warning (before v1.30 it raised an
   error).
3. **NaN outputs.** With `Sbar = 0`, `Snow_load/LStar` is 0/0. CRHMmain writes
   any value that is not below DBL_MAX as -9999, and the Python output now
   does the same.
4. CanopyClearing uses the **previous step's** `Cc` in snow interception,
   calls `Qs(Pa, T)` with kelvin, computes `u_FHt` with
   `log((Ht - 2/3*Zwind)/0.123*Zwind)` as written, and uses integer division
   in the unloading coefficient. `albedo` keeps its always-true
   southern-hemisphere test.

## 2. Modern compatibility mode against the modern engine

`verification/verify_compat.py` runs each case through the modern 17-digit
engine and compares it with `compat="modern"`. It also runs the historical
engine on the same project, to show where the two engines differ.

| Case | HRUs | Values | Max abs diff (Python modern vs C++ modern) | Historical vs modern C++, largest difference | Result |
|---|---|---|---|---|---|
| O1_badlake_hourly | 3 | 2,759,400 | 4.5e-13 | cumhru_snow 1.32 mm | PASS |
| O2_brandon_two_files | 58 | 28,987,008 | 0 | cumhru_rain 5.56 mm | PASS |
| O3_smithcreek_decimal_two_files | 12 | 4,503,456 | 0 | cumhru_snow 470 mm | PASS |
| O4_stations_hourly | 12 | 7,358,400 | 4.5e-13 | cumhru_snow 622 mm; hru_u 23.4 m/s | PASS |
| O5_stations_hourly_climate | 12 | 7,358,400 | 4.5e-13 | cumhru_snow 643 mm | PASS |
| O6_stations_3hourly_climate | 12 | 2,452,800 | 3.4e-13 | cumhru_snow 618 mm | PASS |
| O7_daily_obs1 | 12 | 249,432 | 0 | cumhru_snow 186 mm | PASS |
| O8_rain_snow_obs2 | 12 | 3,994,560 | 0 | identical (obs#2 has no phase split or catch correction) | PASS |
| C1_badlake_intcp_albedo_netall | 3 | 3,863,160 | 4.5e-13 | cum_net 12.3 | PASS |
| C2–C7 stress (6 cases) | 12 | 87,319,680 | ≤ 9.1e-13 | up to 643 mm cumhru_snow; Qnsn_Var 623 W/m² | PASS |
| C8_daily_annandale0_albedo | 12 | 682,656 | 9.1e-13 | cumhru_snow 275 mm | PASS |
| C9_brandon_canopy3 | 58 | 80,386,608 | 9.1e-13 | Qnsn_Var 310 W/m² | PASS |
| M1_catch_kochendorfer (modern only) | 12 | 3,994,560 | 0 | – (catchadjust = 4 does not exist in the historical engine) | PASS |

**18 cases, 233,910,120 values, all pass.**

The CanopyClearing modern branch is needed for this result. On the
`C5_stress_canopy3_modern` fixture, running modern `obs` with *historical*
CanopyClearing leaves differences from the modern engine of up to 4.06 mm in
`Snow_load` and 20.8 mm in `cum_net_snow` within 40 days. With modern
CanopyClearing, the difference is 0.

The differences themselves are listed in `docs/HISTORICAL_VS_MODERN.md`.

## 3. Tests

`python -m pytest`: **64 passed, 1 skipped**. The skipped test is the native
engine run, which needs `CRHM_EXE` and `CRHM_UPSTREAM`. With the historical
engine set, it passes as well (3/3).

Fixtures added in v1.30 (`tests/data`):
* `C1`–`C9`: the first 40–365 days of each case. Each trimmed project was run
  again on the C++ engine and reproduces the stored reference exactly.
* `O4_stations_hourly_modern`, `C5_stress_canopy3_modern` and
  `M1_catch_kochendorfer_modern`: modern-engine references, checked with
  `compat="modern"`.

New tests cover: rejection of unknown modes and of `catchadjust = 4` in
historical mode; that the two modes differ where upstream differs and agree
elsewhere; the unloading integer division; the out-of-range parameter
warning; parameter forcing; and the dependency checks that reject
albedo/CanopyClearing without a snow module.

## 4. How to reproduce

```bash
bash verification/build_reference.sh /tmp/crhm_ref            # historical + modern, 7 and 17 digits
UP=/tmp/crhm_ref/historical_p17
python verification/verify_canopy.py --upstream $UP --exe $UP/crhmcode/crhm --work /tmp/v130/c
python verification/verify_compat.py --upstream $UP --modern-exe /tmp/crhm_ref/modern_p17/build/crhm \
       --historical-exe $UP/crhmcode/crhm --work /tmp/v130/compat
python verification/verify_obs.py --upstream $UP --exe $UP/crhmcode/crhm --work /tmp/v130/obs
python verification/verify_radiation.py --upstream $UP --exe $UP/crhmcode/crhm --work /tmp/v130/rad
```

The Brandon cases write output files of about 1 GB, and the comparison
needs about 10 GB of RAM.
