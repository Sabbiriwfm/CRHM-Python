# Where WQ_Soil_BGC lives in upstream CRHM

Status: located; not yet translated (planned for v1.51-v1.60).

## Registration

`modules/newmodules/NewModules.cpp` (both reference commits):

```cpp
DLLModules.AddModule(new ClassWQ_Substitute_Hype("WQ_Soil_BGC_substitute", "12/11/18", LMODULE::PROTO));
DLLModules.AddModule(new ClassWQ_SoilBGC("WQ_Soil_BGC", "11/01/19", LMODULE::PROTO));
```

* The module name used in `.prj` files is `WQ_Soil_BGC`.
* The C++ class is `ClassWQ_SoilBGC`.
* The source files are **`modules/waterquality/WQ_Soil_NPCcycling.h` and
  `WQ_Soil_NPCcycling.cpp`** (2,215 lines). That is why searching for a file
  named `WQ_Soil_BGC*` finds nothing: "NPCcycling" is the file name, not a
  separate registered module. No module named `WQ_Soil_NPCcycling` is
  registered.
* `WQ_Soil_BGC_substitute` (`ClassWQ_Substitute_Hype`, 65 lines) only declares
  `conc_soil_rechr`, `conc_soil_lower`, `conc_soil_moist` (7 substances) and
  sets them to zero, so other WQ modules can run without the BGC module. It
  contains no biogeochemistry.
* `core/CRHMmain.cpp` contains a commented-out special case for
  `WQ_Soil_BGC`; it has no effect.

The code is the same, apart from formatting and licence headers, in the
historical (2021) and modern (2026) commits; it is a PROTO (prototype) module.

## Content (from the source, not inferred)

* Ported from HYPE (comments reference `USE MODVAR`, the HYPE model
  description chapter "Nitrogen and phosphorus in land routines").
* `numsubstances = 7`, `maxsoillayers = 2` (soil recharge layer and lower
  layer, mapped from `soil_rechr` and `soil_moist - soil_rechr`).
* State pools (kg/km2, per layer): `refractoryN/P/C` (humus), `labileN/P/C`
  (fast), `partP`, `NO3_Npool`, `NH4_Npool`, `DONpool`, `SRPpool`, `DOPpool`,
  `PPrelpool`.
* Processes (member functions): `soil_np_processes`, `soil_denitrification`,
  `tempfactor`, `soil_carbon_processes`, `soil_carbon_pool_transformations`,
  `retention_pool`/`production_pool`, `runoff_pp_by_erosion`,
  `calculate_erosion`, `calculate_transport`; fertiliser, manure and residue
  sources (`fertNamount_up`, `manPamount_down`, ...), plant uptake
  (`plant_uptk_NO3N_mWQ`, `plant_uptk_NH4N_mWQ`, `plant_uptk_SRP_mWQ`).
* Inputs taken from other modules: `hru_t` (used directly as soil
  temperature), `snowmelt_int`, `SWE`, `net_rain`, `runoff`, `soil_runoff`,
  `soil_moist`, `soil_rechr`; it writes `soil_runoff_cWQ` and `SWE_conc`.
* At step 1 it divides 24 rate and amount parameters by `Global::Freq` in
  place (`const_cast`), i.e. daily rates become per-interval rates.
* `Inhibit_Soil_BGC` (basin parameter) skips all processes.

## Example project

`crhmcode/src/vcc/prj/stc_project.prj` (historical commit) is a complete
CRHM-WQ project for South Tobacco Creek that uses `WQ_Soil_BGC` together with
`WQ_Soil#2`, `WQ_Netroute_M_D`, `WQ_pbsmSnobal` and `Grow_crops_annually#3`,
with weather plus fertiliser/manure/residue observation files. It runs on both
reference engines (see AUDIT_v1.20.md, finding 4.2), so it is the planned
integration benchmark for the WQ translation.

## Translation requirements recorded for later

* Reproduce the in-place per-interval parameter conversion exactly, including
  its interaction with restarts.
* Pool bookkeeping must close N and P budgets per layer; the reference engine
  output will be used to check closure, not assumed.
* NO3, NH4, DON, SRP, DOP and particulate P transformations must be taken from
  `soil_np_processes` and `soil_denitrification`, not re-derived.
