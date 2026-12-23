# Module translation status (v1.40)

"Verified" means: every compared output variable matched the full-precision
C++ reference at every time step and HRU within 1e-12 (relative, or absolute
for values near zero), in the cases listed in VERIFICATION_v1.22.md,
VERIFICATION_v1.30.md and VERIFICATION_v1.40.md. In v1.40 every compared value
of every case was in fact **bit-identical**. "Verified (forced)" means that the
module itself ran in Python but one or more inputs from untranslated modules
were injected from the C++ reference, so the module is verified but the chain
is not independent. Nothing else is called verified. The reference is the
historical engine crhmcode 72c845a9 built with 17-digit output; the modern
mode is verified separately against crhmcode a41bf5af.

| CRHM module | Upstream file (coremodules/ unless noted) | Python | Status |
|---|---|---|---|
| basin | ClassBasin.cpp | `crhmpy.modules.radiation.Basin` | **verified** (v1.40): `init` replaces `basin_area` by the sum of `hru_area` when they differ by more than 0.1 %, shared through SqueezeParams (S3–S13) |
| global | ClassGlobal.cpp | `Global` | **verified** (Freq 24, 8, 1; 3- to 58-HRU geometry) |
| calcsun | Classcalcsun.cpp | `Calcsun` | **verified**, variations 0 (SunAct), 0 (Qsi fallback), 1, 2; variation 3 translated, not yet in a verification case |
| longVt | ClassLongVt.cpp | `LongVt` | **verified**, variations 0, 1, 2, 3 |
| netall | Classnetall.cpp | `Netall` | **verified**, independent (with Python albedo and snow modules: C1, C8, S1–S13) |
| obs | ClassObs.cpp + ClassVar `do_*` | `crhmpy.modules.obs.Obs` | **verified, bit-identical**, variations 0, 1, 2; historical and modern modes |
| intcp | ClassIntcp.cpp | `crhmpy.modules.canopy.Intcp` | **verified**, independent |
| albedo | Classalbedo.cpp | `crhmpy.modules.albedo.Albedo` | **verified**, independent since v1.40 (SWE from Python pbsm/ebsm or Snobal; C1–C9, S1–S13; hourly, 3-hourly, daily; both hemispheres) |
| CanopyClearing | ClassCRHMCanopyClearing.cpp | `crhmpy.modules.canopy.CanopyClearing` | **verified (forced)**, variations 0–4 (C2–C7, C9, S11). Since v1.40 SWE and the pbsm-written `inhibit_evap` are computed in Python; only `hru_evap` (evap / evap_Resist, untranslated) is still injected. Historical and modern modes |
| Annandale | ClassAnnan.cpp | `crhmpy.modules.annandale.Annandale` | **verified**, variation 1; variation 0 through `hru_SunAct` and downstream modules |
| walmsley_wind | Classwalmsley_wind.cpp | `WalmsleyWind` | **verified** (C2–C7, C9, S4, S7, S11) |
| NO_pbsm | ClassNO_pbsm.cpp | `crhmpy.modules.snow.NoPbsm` | **verified** (v1.40, S6), independent |
| pbsm | Classpbsm.cpp + `Pbsm()` kernel | `crhmpy.modules.snow.Pbsm` | **verified** (v1.40), variations 0–3 (S1, S3–S5, S7, C1–C9), independent; blowing-snow redistribution between HRUs (`distrib` groups, fill/pass/end-of-group), transport, sublimation, `inhibit_bs`, `inhibit_subl`, shared `inhibit_evap` |
| ebsm | Classebsm.cpp | `crhmpy.modules.snow.Ebsm` | **verified** (v1.40), variations 0–3 incl. degree-day/`nfactor` branch, `Use_QnD`, `delay_melt`, `Qe_subl_from_SWE`, daily (Freq = 1) branch (C8) |
| SnobalCRHM + SnobalBase | ClassSnobalCRHM.cpp, ClassSnobalBase.cpp, SnobalDefines.h | `crhmpy.modules.snobal.SnobalCRHM` | **verified** (v1.40), variations 0–3 (S2, S8–S11, S13): two-layer energy and mass balance, adaptive time step (DATA/NORMAL/MEDIUM/SMALL), snowpack temperature, density, compaction, liquid water retention and runoff, `T_g` observation or `hru_T_g`, `F_g` ground flux. Historical and modern modes (`_advec`, `_precip`, `satw`) |
| pbsmSnobal | ClasspbsmSnobal.cpp | `crhmpy.modules.snobal.PbsmSnobal` | **verified** (v1.40), variations 0–3 (S2, S8–S11) |
| WQ_pbsm | waterquality/ClassWQ_pbsm.cpp | `crhmpy.modules.wq_snow.WQPbsm` | **verified** (v1.40, S12), variation 0; variations 1–3 (wind options as in pbsm) translated but not yet in a case: 7-substance snowpack N/P storage, deposition, drift and sublimation transfer. Hydrology through the C++ output; solute layers (4.05 million values) through an instrumented copy of the historical engine, because the command-line engine crashes when a layered variable is listed for output. Upstream behaviour reproduced as written: `Save` overwrites `SWE` with `SWE_Init`, so SWE stays near zero; `BasinSnowGain_mWQ` reads out of bounds (NaN in Python) |
| WQ_pbsmSnobal | waterquality/ClassWQ_pbsmSnobal.cpp | `crhmpy.modules.wq_snow.WQPbsmSnobal` | **verified** (v1.40, S13), variation 0 (1–3 translated, not yet in a case), same method; its own `Subl` output stays 0 upstream (values in `hru_subl`) |
| pbsm_M | Classpbsm_M.cpp | - | not translated; rejected explicitly |
| PrairieInfiltration, crack, Soil, Volumetric, evap, evap_Resist | ... | - | planned v1.41–v1.50. `evap`/`evap_Resist` are the only forced input left in the canopy chain |
| Grow_crops_annually, WQ_Soil, WQ_Soil_BGC | waterquality/ | - | planned v1.51–v1.60 (docs/WQ_Soil_BGC.md) |
| Netroute, Netroute_M_D, WQ_Netroute_M_D | ... | standalone Muskingum/Clark helpers only (legacy v1.20) | planned v1.61–v1.70 |
| Macros, groups/structures | core/MacroUnit, ClassMacro | - | planned v1.71–v1.80; rejected explicitly |
| Observation filters | core/filter | `mul`, `add`, `sub`, `div`, `ea` | others rejected explicitly |
| Initial/Final state files | CRHMmain | - | rejected explicitly |

Framework added in v1.40 (all exercised by the verification cases):

* Per-element C library maths (`crhmpy.core.cxx`: `cpow`, `cexp`, `clog`,
  `clog10`, `csin`, `ccos`, `cacos`). NumPy's vectorised `power`, `exp`,
  `log`, `sin`, `cos` differ from glibc in the last bit for about 3–5 % of
  arguments; CRHM calls libm per HRU. The radiation, obs and observation
  framework now use these wrappers, which made the Snobal chain bit-identical.
* Declared parameter defaults are clipped to their range as upstream
  Myparser does (for example SnobalCRHM `z_g` "[0.01]" with range 0.1–1.0
  becomes 0.1). Project values are still used as given.
* Variation-specific parameters (`ebsm#0` `tfactor`/`nfactor`/`Use_QnD`,
  `pbsm#2/#3` regression parameters, `pbsmSnobal#2/#3`, `WQ_pbsm*#2/#3`) are
  read from the project. Before this fix they kept their defaults silently.
* Shared parameters rewritten at run time (SqueezeParams), e.g. `inhibit_evap`
  by pbsm and `basin_area` by basin, are one array for every module.
* Basin-dimension variables are allocated with `nhru` elements as in ClassVar;
  layered (NDEFN) variables with 7 substances.
* `run_forced` with an empty forcing list runs the translated modules of a
  project and skips untranslated ones that write nothing the translated ones
  read (C1, C8).

Historical vs modern differences: docs/HISTORICAL_VS_MODERN.md.
