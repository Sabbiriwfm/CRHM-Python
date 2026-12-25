# CRHM-Python

An open-source Python implementation of the Cold Regions Hydrological Model
(CRHM) and CRHM-WQ, developed module by module against the original C++ code
([srlabUsask/crhmcode](https://github.com/srlabUsask/crhmcode)).

**Version 1.40-alpha.** CRHM-Python is **not** yet scientifically equivalent to
CRHM. Only the modules marked *verified* in
[docs/MODULE_STATUS.md](docs/MODULE_STATUS.md) have been shown to reproduce the
C++ engine numerically.

## Two backends

| Backend | Use it for | Status |
|---|---|---|
| `crhmpy.native` | Running any original `.prj` / `.obs` project on the original C++ engine; the reference for verification | Builds pinned upstream commits; the verification reference is the historical engine 72c845a9 with 17-digit output (`build_reference()`); runs with `TZ=UTC` |
| `crhmpy.engine` (independent Python) | Projects whose modules are all translated | v1.40: `basin`, `obs`, `global`, `calcsun`, `longVt`, `netall`, `albedo`, `intcp`, `CanopyClearing` #0-#4, `Annandale`, `walmsley_wind`, `NO_pbsm`, `pbsm`, `ebsm`, `pbsmSnobal`, `SnobalCRHM`, `WQ_pbsm`, `WQ_pbsmSnobal` (all bit-identical to the reference in the verification cases). `CanopyClearing` is verified with `hru_evap` from the C++ engine because evaporation is not translated yet. Any other module is rejected with a list of reasons |

## Quick start

```bash
git clone https://github.com/Sabbiriwfm/CRHM-Python.git
cd CRHM-Python
pip install -r requirements.txt
python -m pytest            # 103 tests; one runs only with a compiled engine (CRHM_EXE, CRHM_UPSTREAM)
```

Independent Python run (projects whose modules are all translated; `check_supported` lists what is missing):

```python
from crhmpy.engine import run_python, check_supported
from crhmpy.core.project import Project
print(check_supported(Project.read("my.prj")))   # [] means it can run
df = run_python("my.prj")                      # historical CRHM (reference)
df_mod = run_python("my.prj", compat="modern")  # modern crhmcode algorithms, see docs/HISTORICAL_VS_MODERN.md
```

Native run (Linux/Colab; needs `build-essential cmake libboost-dev git`):

```python
from crhmpy.native import build_engine, run_project, read_output
exe = build_engine("crhm_build", which="historical")       # or "modern"; build_reference() for 17 digits
run = run_project("my.prj", ["my.obs"], exe, "runs")
df, units = read_output(run / "output.txt")
```

The Python engine gives the same results on Windows as on Linux. The C
libraries of the two systems round `exp`, `log`, `pow` and similar functions
differently in the last bit, so outside Linux `crhmpy` uses its own bit-exact
translation of the glibc functions ([libm.py](crhmpy/core/libm.py)). In a test
run, this took about twice as long as the system functions.

## Notebooks

The first runs in Google Colab. The second runs directly on Windows: open it in
Jupyter or VS Code with 64-bit Python 3.10 or newer. It downloads and compiles
the C++ engine by itself, without Linux, WSL, Visual Studio or administrator rights.

| Notebook | What it does |
|---|---|
| [CRHM_Python_v1.40.ipynb](notebooks/CRHM_Python_v1.40.ipynb) | Tour of both backends: tests, bundled examples against the C++ reference, your own project |
| [CRHM_Wetland_Nutrients_Step_by_Step.ipynb](notebooks/CRHM_Wetland_Nutrients_Step_by_Step.ipynb) | Nitrogen and phosphorus in a wetland pond: inputs, run, mass balance, soil processes, transport, comparison with measurements. Runs on the corrected C++ engine and **needs your own project and measurements**, which are not included |

## Nutrient corrections

The original C++ water quality modules lose or miscount nutrients in three places:

* **Routing** (`WQ_Netroute_M_D`): nutrients carried by runoff from one HRU to
  another were lost.
* **Soil units** (`WQ_Soil_BGC`): starting organic nitrogen, phosphorus and
  carbon, and plant uptake, were wrongly multiplied by the HRU area.
* **Evaporation** (`WQ_Soil`): nutrients dissolved in soil water disappeared
  when the water evaporated.

[patches/](patches/README.md) holds a correction for each and explains it. The
nutrient notebook applies all three. The `crhmpy` package does not:
`build_engine` builds the upstream engine as it is, and the water quality soil
and routing modules are not translated to Python yet.

## Repository layout

| Folder | Content |
|---|---|
| `crhmpy/` | The Python package: `core` (project and observation files), `modules` (translated modules), `native` (builds and runs the C++ engine), `engine.py` |
| `tests/` | Test suite, with small reference cases in `tests/data/` |
| `verification/` | Scripts and results of the full comparison with the C++ engine |
| `notebooks/`, `patches/`, `docs/` | See above and below |
| `legacy/v1.20/` | Earlier version, kept for reference |

The ZIP files and `CRHM_Python_v1.20.ipynb` in the top folder are earlier
uploads. The folders above replace them.

## Verification

`verification/` regenerates every reference. It builds the historical upstream
engine (the reference) and the modern engine with 17-digit output, and
compares every case at every time step and HRU (hourly, 3-hourly and daily;
3 to 58 HRUs). v1.40 adds 13 snow cases, bit-identical to both the
historical and the modern engine (167.4 million values each), and re-runs the
9 canopy/albedo cases without forced SWE (174.5 million values, bit-identical).
See [docs/VERIFICATION_v1.40.md](docs/VERIFICATION_v1.40.md); earlier reports
are [v1.30](docs/VERIFICATION_v1.30.md), [v1.22](docs/VERIFICATION_v1.22.md)
and [v1.21](docs/VERIFICATION_v1.21.md).

## Documents

* [docs/AUDIT_v1.20.md](docs/AUDIT_v1.20.md) - audit of the previous release
* [docs/MODULE_STATUS.md](docs/MODULE_STATUS.md) - what is translated and verified
* [docs/HISTORICAL_VS_MODERN.md](docs/HISTORICAL_VS_MODERN.md) - historical vs modern CRHM algorithms and the `compat` modes
* [docs/PBSM_SNOBAL_PREPARATION.md](docs/PBSM_SNOBAL_PREPARATION.md) - source audit of the snow modules (done in v1.40)
* [docs/WQ_Soil_BGC.md](docs/WQ_Soil_BGC.md) - where WQ_Soil_BGC is in upstream
* [docs/ROADMAP.md](docs/ROADMAP.md)
* [CHANGELOG.md](CHANGELOG.md)

## Licence

GPL-3.0-or-later, the licence of upstream CRHM. Translated modules are derived
works of crhmcode; see [NOTICE.md](NOTICE.md).
