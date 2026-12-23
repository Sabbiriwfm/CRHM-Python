# Historical vs modern CRHM algorithms

CRHM-Python uses one upstream engine as its reference: **historical
crhmcode 72c845a9** (`72c845a90a506c0a51b52d3d424f7cb976abe552`). That was the
user's choice in v1.22. A later upstream state, **modern crhmcode a41bf5af**
(`a41bf5afd82c9df43e7bf7d845b3f0c28c9708f8`), changed some module algorithms.
CRHM-Python does not silently correct the historical algorithms. It keeps both
behaviours and selects one with a compatibility mode:

```python
from crhmpy.engine import run_python
df_hist = run_python("project.prj")                      # compat="historical" (default, reference)
df_mod  = run_python("project.prj", compat="modern")     # modern crhmcode a41bf5af behaviour
```

`compat` is checked by every module (`Module.compat_modes`). A setting that
only exists in one mode is rejected in the other. For example, a historical
run with `catchadjust = 4` raises an error instead of falling through.

## How the differences were found

For every translated module, the historical and modern `.cpp` sources were
compared after removing comments, whitespace and include lines. The remaining
lines were read one by one. Each module is in one of three groups:

* **Identical code.** Only comments, labels or units strings changed:
  `basin`, `global`, `calcsun`, `longVt`, `netall`, `Annandale`, `walmsley_wind`,
  `intcp`, `albedo`, and since v1.40 `NO_pbsm`, `pbsm`, `ebsm`, `pbsmSnobal`,
  `WQ_pbsm`, `WQ_pbsmSnobal`.
* **Algorithm differences**, implemented as compatibility modes: `obs`,
  `CanopyClearing`, and since v1.40 `SnobalCRHM` (through `ClassSnobalBase`
  and the Snobal helper functions; see the last section).

## obs (ClassObs)

| Item | Historical 72c845a9 (default) | Modern a41bf5af (`compat="modern"`) |
|---|---|---|
| Mixed-phase rain fraction (`snow_rain_determination`, between `tmax_allsnow` and `tmax_allrain`) | `rain = p*(tmax_allrain - Use)/(tmax_allrain - tmax_allsnow)`. The rain fraction is *inverted*: it rises as the temperature falls. | `rain = p*(Use - tmax_allsnow)/(tmax_allrain - tmax_allsnow)` |
| Wind cap before the catch correction | `umean` capped at 8 m/s for every `catchadjust` | `umean` capped at 8 m/s only inside case 1 (Nipher) |
| `catchadjust = 3` (Alter shield) | `if(hru_u>9.5) ...` and `if(umean>9.5) ...` inside braces; each branch uses its own catch ratio | Written as unbraced nested `if`s: `if(p) if(hru_u>9.5) hru_u=9.5;` and then `catchratio = 1.18*exp(-0.18*hru_u)` *always* runs. After that, `if(ppt) if(umean>9.5) umean=9.5;` and then `catchratio = exp(-0.2*umean)` *always* runs, and this second value is the one used. The cap on `hru_u` is written back to the `hru_u` output. |
| `catchadjust = 4` | not available (range 0..3); rejected in historical mode | Kochendorfer: `hru_u` capped at 7.2, `catchratio = 0.728*exp(-0.23*hru_u) + 0.336`, capped at 1 |
| `catchadjust` range | 0..3 | 0..4 |

The modern `catchadjust = 3` behaviour reads like a missing-brace error. The
modern mode reproduces it as written, because it is what modern CRHM
computes. Neither mode corrects the other.

## CanopyClearing (ClassCRHMCanopyClearing)

| Item | Historical | Modern |
|---|---|---|
| Ice-sphere mass in the sublimation rate (`Mpm`) | `4/3*pi*DICE*R^3*(1 + 3/Alpha + 2/Alpha^2)` | `4/3*pi*DICE*R^3` (gamma-distribution term dropped) |
| Hourly canopy-snow unloading coefficient | `c = 0.678/(24*7*24/Freq)`, with integer division (`4032/Freq`) | `U = -log(0.678)/(24*7*Freq/24)` (exponential decay) |
| Unloading | `SUnload = Snow_load*c` | `SUnload = Snow_load*U` |
| Output `pot_subl_cpy` | not declared | declared, `= Vs` |
| Units labels of `Qnsn_Var`, `Qsisn_Var`, `Qlisn_Var`, `Tauc` | `(W/m^2*int)`, `(W/m^2)` | `(W/m^2)`, `()`. These are labels only, and the values do not change. |

## Framework

The observation framework (`ReadVar`, the day functions, `do_t_day`,
`do_rh_day`, `do_p`, `do_ppt` and their `_Clim` versions) gave bit-identical
results under both engines on all eight obs cases (see below). No
framework-level compatibility switch is needed for the modules translated so
far.

## Numerical verification of the modern mode

`verification/verify_compat.py` runs the v1.22 obs cases (O1–O8), the v1.30
canopy cases (C1–C8) and one modern-only case through the **modern 17-digit
C++ engine**. It compares them with `compat="modern"`, and also measures how
far the historical C++ engine is from the modern one on the same inputs. The
results are in `verification/results/compat_verification.json` and are
summarised in `docs/VERIFICATION_v1.30.md`.

The modern-only case, `M1_catch_kochendorfer`, is O4 with `catchadjust = 4` on
five HRUs. Python and the modern engine are bit-identical on it.

## Snow modules (translated in v1.40)

| Module | Historical | Modern | In CRHM-Python |
|---|---|---|---|
| `ClassSnobalBase::_advec` | `if (precip_now)`. This tests the **pointer**, which is always non-null, so advected heat from precipitation is computed on every step. | `if (precip_now[hh])`. Advected heat is computed only on steps with precipitation. | `compat` switch in `SnobalCRHM` |
| `ClassSnobalBase::_precip`, on a step with precipitation | `h2o_total += m_rain` (the liquid water already in the snowcover is not added on precipitation steps) | `h2o_total += h2o + m_rain` | `compat` switch |
| `satw` | class member with `float` literals (`5.02808f`, `1.1344e1f`, `-3.49149f`), promoted from float32, so the constants differ from the decimal values in the last bits | free inline function in `SnobalDefines.h` with `double` literals | `satw_historical` / `satw_modern` |
| `sati`, `ssxfr`, `heat_stor` | class members | free inline functions | same arithmetic in both; one Python function each |
| `SnobalCRHM` `if(m_snow_X == 0)` | unbraced | braced; same behaviour | one code path |
| `NO_pbsm`, `pbsm`, `ebsm`, `pbsmSnobal`, `WQ_pbsm`, `WQ_pbsmSnobal`, `basin` | — | identical code (licence header, comments) | one code path, both modes accepted |

Both modes were verified separately: the 13 snow cases (S1–S13) are
bit-identical between Python `compat="historical"` and the historical engine
and between Python `compat="modern"` and the modern engine
(`docs/VERIFICATION_v1.40.md`).

How far apart the two **C++ engines** are on the same snow cases (maximum
absolute difference over all steps and HRUs). Part of every difference comes
from the `obs` changes above (mixed-phase rain fraction, catch correction:
for example `cumSno` differs by up to 622 mm in the 12-HRU stress cases, which
use `catchadjust` 1–3 and mixed-phase precipitation), so these numbers are not
the effect of the Snobal changes alone:

| Case | Variables that differ | SWE (mm) | cumsnowmelt (mm) |
|---|---|---|---|
| S1_badlake_pbsm_ebsm | 49 of 64 | 25.1 | 24.7 |
| S2_badlake_snobal2 | 98 of 128 | 20.9 | 18.7 |
| S3_stress_pbsm0_ebsm0 | 49 of 64 | 1.42e+03 | 529 |
| S6_stress_nopbsm_ebsm0 | 36 of 49 | 648 | 485 |
| S8_stress_snobal0_pbsmsnobal1 | 108 of 126 | 1.28e+03 | 659 |
| S9_stress_snobal2_pbsmsnobal2 | 106 of 128 | 3.99e+03 | 3.97e+03 |
| S10_stress_snobal3_pbsmsnobal3_3hourly | 107 of 131 | 1.81e+03 | 1.17e+03 |
| S11_stress_canopy0_snobal1 | 113 of 135 | 1.07e+03 | 473 |
| S12_badlake_wq_pbsm | 31 of 67 | 0.549 | 0.0857 |
| S13_badlake_wq_pbsmsnobal | 102 of 134 | 24.8 | 20.7 |

S1 isolates the `obs` effect: pbsm and ebsm code is identical in both
engines, yet SWE differs by up to 25.1 mm on upstream Bad Lake because the
precipitation phase and catch correction differ. S2 (same forcing, Snobal
instead of ebsm) differs by up to 20.9 mm SWE and 18.7 mm melt; that figure
combines the `obs` and the Snobal changes and is not attributed to either one.
