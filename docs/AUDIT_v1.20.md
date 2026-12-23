# Audit of CRHM-Python v1.20-alpha

Audit date: 2026-12-19. Audited artefact: `CRHM-Python-main.zip` (the
repository snapshot supplied with the v1.20 request). Every finding below was
checked by reading the code and, where possible, by running it, and by
building and running the upstream C++ engine from source at both reference
commits.

Upstream sources: `srlabUsask/crhmcode` at the historical commit
`72c845a9` (2021-12-13) and the modern commit `a41bf5af` (2026-07-07).

## 1. What the package actually contains

| Item | Content |
|---|---|
| `README.md` | two lines |
| `LICENSE` | **The Unlicense (public domain)** |
| `CRHM_Python_GitHub_Starter.zip` | stale v0.50 package (`crhm_python.py`, `requirements.txt`, CI workflow for v0.50) |
| `CRHM_Python_v1.20.ipynb` | 6 cells. Cell 2 embeds 18 files as strings: 9 Python modules, 4 test modules, upstream C++ `ClassMuskingum.{h,cpp}` and `ClassClark.{h,cpp}`, upstream `COPYING.txt` (GPL-3.0) |

The package contains **no test reports, no benchmark archive, no reference
outputs, no project or observation files and no v1.20 dependency
specification**. Reported results that depend on those artefacts cannot be
reproduced from the package.

## 2. Reported achievements vs. evidence

| Reported achievement | What the code does | Independent check | Status |
|---|---|---|---|
| Original CRHM C++ compilation and execution | `prepare_native` clones the modern commit and builds with CMake, then runs `crhm -h` with `check=True` | Upstream `CRHMArguments.cpp` prints help and calls `exit(1)`; the health check therefore **always raises `CalledProcessError` after a successful build**. Confirmed: `crhm -h` returns 1 | Build works; automatic preparation **broken** |
| Historical Bad Lake regression verification | `benchmark_archive` expects an external ZIP (`executable/crhm`, `reference/badlake_output.txt`, `reports/manifest.json`) | Archive not supplied. No code builds the historical engine | **Not reproducible from package**. Re-done here: historical engine built from source reproduces upstream Bad Lake, Brandon and Smith Creek outputs byte-for-byte |
| Native execution of an actual wetland WQ project | No project, data, script or test | — | **No evidence in package** |
| Dynamic HRUs 1, 3, 45, 3,147 | `test_processes.py` runs `crhm_processes.simulate` (an invented conceptual model) with those sizes | Passes, but the model is not CRHM. The native engine is never run with these HRU counts | **Misattributed**: applies to experimental model only |
| Hourly, 6-hourly, daily tests | Same experimental model (`dt` = 1, 6, 24) | — | **Misattributed** |
| Twelve water/N/P conservation tests | 4 HRU counts x 3 timesteps of the invented model | Passes (max errors 1e-8 m3, 1e-11 kg) | Conservation of an **invented** model, not of CRHM-WQ |
| Clark and Muskingum verification, 7,200 intervals | Python ports of `ClassMuskingum`/`ClassClark` compared with the compiled archived C++ helpers | Re-run: 3,600 + 3,600 intervals pass (max error 1.4e-14 and 5.7e-14); embedded C++ is identical to the historical commit | **Confirmed**, but restricted: K = interval (Muskingum), zero initial state, no `ChangeLag`, standalone helpers - not the `Netroute*` modules |
| Project and observation parsing | `inspect_project` extracts sections only; `crhm_engine.observations` | The Python obs reader **rejects the upstream Bad Lake file** (`$Qsi mul(...)` filter). Timestep detection assumes nanosecond timestamps; under pandas 3 (`datetime64[us]`) it computes dt = 0.001 h and v1.20's own `test_engine.py` **fails** ("Incomplete simulation coverage"). Parameter parsing ignores CRHM's row/layer stream rules | **Partial; broken on real files** |
| Interactive Google Colab interface | Cells 4-5 (`google.colab` widgets) | Colab-only; not usable on Windows/Linux | Present |
| Automatic native engine preparation | see row 1 | — | **Broken** |
| CSV, Excel, statistics, plots, ZIP export | `export_results` | Works on the synthetic fixture; **fails on real CRHM output** with `UnicodeDecodeError` because upstream unit strings contain byte 0xBA (degree sign, CP1252) and the file is opened as UTF-8. Confirmed on the upstream Bad Lake output | **Broken on real outputs** |

## 3. Scientific status of the "independent Python engine" in v1.20

* **No original CRHM physical module had been translated.** `crhm_engine.py`
  (`PySnow`, `PySoil`, `PyRoute`) and `crhm_processes.py` (`PyCanopy`,
  `PyEnergySnow`, `PyLayerSoil`, `PyNutrients`, `PyRoute`) are new conceptual
  models (degree-day snow, linear reservoirs, first-order N/P kinetics with a
  Q10-like factor). Their docstrings say so. The comparison table entry
  "Original physical algorithms in Python: Partial" should read **None** for
  v1.20, and "Original WQ algorithms in Python: Experimental" should read
  **None (invented substitutes only)**.
* `experimental_v050.py` hard-codes values that must not appear in a
  watershed-independent model: concentrations 0.1, storage capacities 40 and
  1000 mm, pond depth `hmax = 2.6096` m, N/P rate constants 0.02/0.05/0.03/0.01.
* None of the 15 requested modules (calcsun, longVt, netall, CanopyClearing,
  pbsm, WQ_pbsmSnobal, albedo, SnobalCRHM, PrairieInfiltration, evap_Resist,
  Grow_crops_annually, WQ_Soil, WQ_Soil_BGC, WQ_Netroute_M_D, Volumetric) had
  any Python translation.
* Macros, module variations, multilayer soil, subbasin routing, parameter
  inheritance, observation filters/mapping and state files were not
  implemented in Python (the native runner delegates them to C++).

## 4. Reference-engine findings (new)

These matter for every future "numerical equivalence" claim.

1. **The modern reference commit does not reproduce its own regression
   outputs.** Running `a41bf5af` on the three projects in
   `system_regression_test/` gives:

   | Project | Columns differing (>1e-6 rel.) | First difference | Cause seen |
   |---|---|---|---|
   | Bad Lake | 157 of 271 | 1973-01-02 05:00 | `obs` (10/15/25) partitions precipitation into rain/snow differently (`hru_rain` 0.12 -> 0.03); everything downstream diverges |
   | Brandon | 11 of 11 | 1960-01-01 02:00 | Albedo, net_snow, basinflow |
   | Smith Creek | 5 of 5 | 1954-04-15 16:00 | Outflows |

   The historical commit `72c845a9`, built from source, reproduces all three
   expected outputs exactly. Radiation outputs (`global`, `calcsun`) are
   identical between the two engines.
2. **The upstream CRHM-WQ example (`vcc/prj/stc_project.prj`, South Tobacco
   Creek, 2005-10-01 to 2011-05-01, uses CanopyClearing, WQ_pbsmSnobal, albedo,
   SnobalCRHM, PrairieInfiltration, WQ_Soil_BGC, WQ_Soil, WQ_Netroute_M_D,
   Volumetric, Grow_crops_annually, evap_Resist, calcsun, longVt, netall) runs
   on both engines, but 300 of 370 output columns differ between them from
   2005-10-03 23:00.** WQ results therefore depend on which upstream engine is
   chosen, and v1.20 did not record which one produced the reported wetland
   run.
3. Upstream writes only **7 significant digits**. Module-level verification
   needs a build whose only change is the output precision (`prec = 17` in
   `core/ReportStream.cpp`). v1.21 provides this.
4. Upstream date encoding uses `mktime`, so runs are **time-zone dependent**;
   v1.21 runs the engine with `TZ=UTC`.
5. Upstream behaviour preserved by the translation, recorded for reviewers:
   * `Classglobal::air_mass` uses the zenith angle in radians inside a
     degree-based expression (`96.07995 - Z`).
   * `longVt` does not bound `tau`; when Qsi is inconsistent with the HRU
     location (e.g. a northern station mapped to a southern HRU) `Qli_Var`
     becomes negative.
   * `netall` uses `-0.85` (double) in the daily loop but `-0.85f` in the
     interval calculation.
   * Dates from 1900-03-01 back are encoded one day early (1900 is mapped onto
     the leap year 1980); 1899-12-30 encodes to -2, not 0.
   * `WQ_Soil_BGC::run` divides 24 rate/amount parameters by `Freq` in place at
     step 1 (parameters are restored after the run).

## 5. Licensing

The repository root declares the Unlicense, but the package contains
GPL-3.0-licensed upstream C++ and Python code derived from it (Muskingum and
Clark ports). Public-domain dedication of GPL-derived code is not possible.
**v1.21 relicenses the repository under GPL-3.0-or-later** (upstream's
licence) and adds a NOTICE with upstream attribution.

## 6. Dependency and platform issues

* No pinned dependencies for v1.20; behaviour changes with pandas 3 (see above).
* `install_colab` uses `apt-get` (Debian/Colab only); Windows is not covered.
* The starter ZIP and its CI workflow refer to v0.50 code.

## 7. Conclusions carried into v1.21

* Keep the native backend as the reference, fix the three runtime defects,
  offer both pinned engines and a 17-digit verification build.
* Replace the conceptual "Python engine" claims by real translations, each
  verified against the C++ output at every time step.
* Do not describe CRHM-Python as scientifically equivalent to CRHM until each
  module in a project has passed such a comparison.
