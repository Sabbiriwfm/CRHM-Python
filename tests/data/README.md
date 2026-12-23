# Test fixtures

Each folder holds one verification case: `project.prj`, observation file(s)
trimmed to the first days of the run, `reference.npz` (17-digit output of the
historical CRHM engine, crhmcode 72c845a9, for the same window) and
`case.json` (variables compared, forced inputs if any, notes).

* `A`-`D`: radiation modules with forced inputs; `E1`-`E3`: independent
  radiation runs (verification/cases.py, verification/make_fixtures.py).
* `O1`-`O8`: independent `obs` runs (verification/obs_cases.py,
  verification/make_independent_fixtures.py). Their trimmed projects were also
  run on the C++ engine and reproduce `reference.npz` exactly.
* `C1`-`C9` (v1.30, re-exported in v1.40): intcp, albedo, netall,
  CanopyClearing #0-#4, Annandale, walmsley_wind, with pbsm/ebsm in Python
  (verification/canopy_cases.py). Only `hru_evap` (evap/evap_Resist, not
  translated) is still forced from the C++ reference, in C2-C7 and C9;
  `case.json` lists it under `forced_inputs`. C1 and C8 have none.
* `S1`-`S13` (v1.40): snow modules NO_pbsm, pbsm, ebsm, pbsmSnobal,
  SnobalCRHM, WQ_pbsm, WQ_pbsmSnobal (verification/snow_cases.py,
  `make_independent_fixtures.py --set snow`); S11 forces `hru_evap`.
* `*_modern`: the same kind of case checked against the **modern** engine
  (crhmcode a41bf5af) with `compat="modern"` (verification/verify_compat.py,
  `make_independent_fixtures.py --set compat`). `M1_catch_kochendorfer_modern`
  covers `catchadjust = 4`, which exists only in the modern engine.

Observation data are subsets or deterministic transformations of upstream
crhmcode regression files (GPL-3.0); see NOTICE.md.
