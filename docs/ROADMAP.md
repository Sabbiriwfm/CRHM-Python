# Roadmap (proposed milestones, not commitments)

| Versions | Target | Exit criterion |
|---|---|---|
| 1.21 | Audit; core framework; global, calcsun, longVt, netall | Done: all verified <= 1e-12 rel. |
| 1.22 | Historical engine as reference; `obs` module and multi-file observation framework | Done: 8 independent cases, 48.6 M `obs` values bit-identical |
| 1.30 | `albedo`, `intcp`, `CanopyClearing` #0-#4, `Annandale`, `walmsley_wind`; historical/modern compatibility modes | Done: 9 canopy/albedo cases match the 17-digit historical reference with SWE (and `hru_evap`) forced; modern mode matches the modern engine on 18 cases. Fully independent radiation-canopy chain moves to 1.31-1.40 because it needs SWE from the snow modules |
| 1.40 (this release) | `NO_pbsm`, `pbsm`, `ebsm`, `pbsmSnobal`, `SnobalCRHM`, `WQ_pbsm`, `WQ_pbsmSnobal`, `basin` | Done: 13 snow cases bit-identical to both engines; forced SWE removed from all canopy/albedo cases. Bad Lake obs-radiation-albedo-snow chains run with no forced input; Brandon and other `CanopyClearing` chains still need `hru_evap` forced. An STC snow case was not added |
| 1.41-1.50 | `evap`, `evap_Resist` first (last forced input of the canopy chain), then `crack`, `PrairieInfiltration`, `Soil` (multilayer), `Volumetric`, groundwater | Full Bad Lake project independent and verified |
| 1.51-1.60 | `Grow_crops_annually`, `WQ_Soil`, `WQ_Soil_BGC` | N and P pools match reference; budget closure checked |
| 1.61-1.70 | `Netroute`, `Netroute_M_D`, `WQ_Netroute_M_D`, subbasin routing | STC example independent |
| 1.71-1.80 | Macro interpreter, groups/structures, state files | Brandon and Smith Creek independent |
| 1.81-1.90 | Integrated C++/Python comparisons across all upstream projects | All regression projects |
| 2.00 | Research-grade independent release | Documented equivalence per module and project |

Reference engine (decided before 1.22): the historical commit 72c845a9,
which reproduces the upstream regression outputs. Where the modern commit
changed module code (so far `obs` and `CanopyClearing`; the Snobal
differences are recorded), CRHM-Python offers `compat="modern"` as a separate
mode, verified separately against the modern engine (v1.30). The historical
algorithms are never silently corrected; see docs/HISTORICAL_VS_MODERN.md.
