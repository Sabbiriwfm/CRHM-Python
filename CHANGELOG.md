# Changelog

## Unreleased

* Same results on every system: `crhmpy.core.libm` reproduces the glibc maths
  functions bit for bit where the C library is not glibc (Windows, macOS).
  Before this, `SnobalCRHM` runs on Windows could differ from the reference,
  because its adaptive time step amplifies last-bit differences.
* `patches/`: two corrections to the C++ soil nutrient code (area units of the
  starting stores and plant uptake; nutrients lost with evaporation).
* The nutrient notebook applies both and has a full phosphorus part.

## 1.40-alpha (2026-12-19)

Cumulative release after 1.30 (no intermediate releases).

New translated modules (historical crhmcode 72c845a9; modern a41bf5af through `compat`)
* `NO_pbsm`, `pbsm` (#0-3, with the `Pbsm()` transport/sublimation kernel),
  `ebsm` (#0-3): blowing-snow redistribution between HRUs by `distrib` group,
  transport and sublimation, accumulation, daily energy-budget and
  degree-day melt, liquid water retention and refreezing.
* `SnobalCRHM` (#0-3) with all of `ClassSnobalBase`: two-layer snowpack
  energy and mass balance, adaptive time step, snowpack temperature, density
  and compaction, liquid water retention and runoff, ground heat flux.
  `compat="modern"` reproduces the modern `_advec`, `_precip` and `satw`.
* `pbsmSnobal` (#0-3), `WQ_pbsm` and `WQ_pbsmSnobal` (7-substance snowpack
  N/P storage and release, deposition, drift and sublimation transfer).
* `basin`: area check (`basin_area` := sum of `hru_area` when they differ by
  more than 0.1 %).

Verification
* 13 snow cases bit-identical to both C++ engines (167.4 M values each);
  solute layers bit-identical through an instrumented engine
  (`verification/instrument_wq_dump.py`).
* Forced SWE removed from all 9 canopy/albedo cases; all bit-identical (174.5
  M values). Only `hru_evap` is still forced where `CanopyClearing` runs.
* Mass-balance residuals reported per case; upstream bookkeeping gaps in
  ebsm, pbsm and Snobal are documented, not corrected.
* 16 new regression fixtures, 7 unit tests.

Engine and framework fixes
* Per-element C library maths (`crhmpy.core.cxx`): NumPy's vectorised
  transcendental functions differ from glibc in the last bit.
* Variation-specific parameters are now read from the project (they kept
  their defaults before).
* Declared defaults are clipped to their range (Myparser).
* Shared parameters rewritten at run time are shared arrays (SqueezeParams).
* `run_forced` with no forcing skips untranslated modules that feed nothing
  to the translated chain.

## 1.30-alpha (2026-12-19)

Cumulative release after 1.22 (the planned 1.23-1.29 steps are folded in).

New translated modules (historical crhmcode 72c845a9, per-HRU, C++ evaluation order)
* `albedo` (Classalbedo): winter/melt state, daily new-snow refresh, decay
  and melt-season albedo, both hemispheres. `netall` now runs with Python
  albedo instead of a forced `Albedo`.
* `intcp` (Classintcp).
* `CanopyClearing` (ClassCRHMCanopyClearing), variations 0-4: radiation
  through and under the canopy, Hedstrom-Pomeroy snow interception,
  sublimation, unloading and drip, rain interception with Granger or
  Priestley-Taylor evaporation (selected by `inhibit_evap`).
* `Annandale` (variations 0 and 1) and `walmsley_wind`. This also enables
  `longVt#2` and `calcsun#3` inputs.

Compatibility modes
* `run_python(..., compat="historical"|"modern")`, also for `run_forced`.
  The default is the historical reference. `modern` reproduces crhmcode
  a41bf5af: obs mixed-phase rain fraction, catch-correction wind caps
  (including the unbraced `catchadjust = 3` logic), `catchadjust = 4`
  (Kochendorfer), and CanopyClearing `Mpm`, unloading coefficient and
  `pot_subl_cpy`. A setting that exists in only one mode is rejected in the
  other.
* docs/HISTORICAL_VS_MODERN.md lists every difference found for translated
  modules and for the snow modules still to come.

Engine
* Output rule of CRHMmain: NaN or +inf is written as -9999.
* `run_forced` (verification only) can force a parameter that an
  untranslated module rewrites at run time (`param:<name>`; upstream pbsm
  rewrites the shared `inhibit_evap`).
* Project parameter values outside the declared range are used as given,
  with a warning (CRHMmain does not clip project values). Before, they
  raised an error.
* Per-parameter default lists (`[0.1, 0.25, 1.0]`, with the last value
  repeated).

Verification
* 9 canopy/albedo cases (Bad Lake, 12-HRU stress cases for CanopyClearing
  #0-#4 at hourly, 3-hourly and daily steps, both hemispheres, Brandon with
  58 HRUs): 172.3 million values, all within 1e-12 of the historical 17-digit
  engine (largest absolute difference 9.1e-13). SWE and `hru_evap` (and in
  Brandon the pbsm-written `inhibit_evap`) are forced from the C++ run.
* Modern mode: 18 cases (O1-O8, C1-C9, and a modern-only Kochendorfer case)
  compared with the modern 17-digit engine. All pass.
* New fixtures C1-C9 and `*_modern`; tests for compatibility modes and
  parameter handling.

Preparation
* docs/PBSM_SNOBAL_PREPARATION.md: source audit, inputs and outputs, the
  shared-parameter and SWE-ordering coupling, and the translation and
  verification order for pbsm, ebsm, pbsmSnobal and SnobalCRHM.

Kept
* Native backend unchanged. The legacy v1.20 implementation is unchanged in
  `legacy/`. All v1.22 tests still pass.

## 1.22-alpha (2026-12-19)

Reference engine
* The historical engine (crhmcode 72c845a9) built with 17-digit output is now
  the verification reference (`crhmpy.native.REFERENCE`,
  `build_reference()`, `verification/build_reference.sh <dir> reference`).
  All fixtures were regenerated from it.

Independent Python engine
* New: `obs` module (variations 0, 1, 2) with all observation corrections
  (`do_t_day`, `do_rh_day`, `do_p`, `do_ppt`, `do_t` and their climate-change
  versions), Harder and ice-bulb rain/snow partitioning, catch corrections.
* New observation framework (`crhmpy/core/obsdata.py`): several observation
  files, `ModN`/`IndxMin`/`IndxMax`, `GoodDay`, `HRU_OBS` table with upstream
  default rows, daily functions evaluated per module at the start of each day,
  start/end checks.
* `global` + `obs` + `calcsun` + `longVt` projects now run with no C++.
* Parameters: `[1, 2, 3!]` series defaults, integer and basin-dimension
  parameters.

Verification
* 8 new independent cases (Bad Lake, Brandon two-file, Smith Creek decimal
  two-file, 12-HRU stress with and without climate offsets, 3-hourly, daily
  `obs#1`, `obs#2`): 48.6 million `obs` values, all bit-identical.
* Radiation cases re-run against the historical engine: unchanged, all pass.
* Measured the historical vs modern `obs` difference (inverted mixed-phase
  rain fraction in the historical code; modern wind caps and catchadjust 4).
* 44 tests (was 25).

## 1.21-alpha (2026-12-19)

Audit
* Full audit of v1.20 (docs/AUDIT_v1.20.md): four runtime defects, claims that
  applied only to an invented conceptual model, licence conflict, and the
  finding that the pinned modern upstream commit does not reproduce its own
  regression outputs.

Independent Python engine (new package `crhmpy`)
* Core: CRHM TDateTime/julian/step conventions, `.prj` parser/writer (all
  section types, parameter stream/fill rules, Shared inheritance, variations,
  groups detected), `.obs` reader (24:00 and decimal times, `mul/add/sub/div/ea`
  filters, explicit rejection of others), HRU_OBS station mapping, daily
  DTOT/AVG observation functions.
* Translated and verified: `global`, `calcsun`, `longVt`, `netall`.
* `run_python` runs projects whose modules are all translated and rejects
  others with an itemised reason list.

Native backend (`crhmpy.native`)
* Fixed: build health check (`crhm -h` exits 1), CP1252 output decoding,
  time-zone dependence (`TZ=UTC`).
* Choice of pinned engine (`historical` reproduces upstream regression
  outputs; `modern`), plus 17-digit verification build.

Verification
* `verification/`: reference builder, 7 cases, 10.15 million compared values,
  max relative error 7.1e-13. Compact fixtures in `tests/data` for CI.

Other
* Licence changed to GPL-3.0-or-later with NOTICE.
* v1.20 code kept unchanged in `legacy/v1.20` for traceability; its
  conceptual models are not part of the new engine.

## 1.20-alpha
Native-backed Colab runner and experimental conceptual Python models.
