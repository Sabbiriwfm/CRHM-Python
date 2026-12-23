# Numerical verification, v1.22

## Reference engine

From v1.22 the reference that defines "original CRHM" is the **historical
engine, crhmcode `72c845a9` (2021-12-13)**, built from source with one change
only: `core/CRHMmain/ReportStream.cpp` `prec = 7` -> `prec = 17` (output
digits). This engine reproduces the upstream regression outputs for Bad Lake,
Brandon and Smith Creek byte for byte at 7 digits (docs/AUDIT_v1.20.md).
Build it with `verification/build_reference.sh <dir> reference` or
`crhmpy.native.build_reference()`.

Pass criterion at every time step, every HRU, every variable:
relative error <= 1e-12, or absolute error <= 1e-12.

## 1. `obs` module and observation framework (new)

All eight cases are **independent** runs: the Python engine reads the `.prj`
and every `.obs` file itself; nothing is taken from the C++ run. Each case was
run to the end of its period on both engines and every displayed variable was
compared.

| Case | HRUs | Steps | Period | What it exercises | `obs` values | Bit-identical | Result |
|---|---|---|---|---|---|---|---|
| O1_badlake_hourly | 3 | 26,280 | 1973-01-01 to 1976-01-01 | upstream Bad Lake project and parameters, `$ea` filter, `ElevChng_flag=1`; plus `calcsun#0`, `longVt#0` | 1,497,960 | 100% | PASS |
| O2_brandon_two_files | 58 | 26,304 | 1960-01-01 to 1963-01-01 | upstream Brandon parameters, hourly t/u/rh file + daily ppt file (`ModN=24`) | 28,987,008 | 100% | PASS |
| O3_smithcreek_decimal_two_files | 12 | 19,752 | 1955-10-01 to 1958-01-01 | upstream Yorkton hourly + Smith Creek daily ppt (decimal TDateTime); run starts 2.75 years into the files | 4,503,456 | 100% | PASS |
| O4_stations_hourly | 12 | 17,520 | 1973-01-01 to 1975-01-01 | 3 t/rh stations, 2 u/p stations, 2-station daily ppt file, `HRU_OBS` above station count (clamped), every `catchadjust`, `snow_rain_determination` (air T, ice bulb, Harder), `ppt_daily_distrib`, lapse rate, precip-elevation and `ElevChng_flag` combination; `calcsun#1`, `longVt#0` | 3,994,560 | 100% | PASS |
| O5_stations_hourly_climate | 12 | 17,520 | 1973-01-01 to 1975-01-01 | as O4 with `ClimChng_t`, `ClimChng_precip`, `ClimChng_flag` (all `*_Clim` corrections) | 3,994,560 | 100% | PASS |
| O6_stations_3hourly_climate | 12 | 5,840 | 1973-01-01 to 1975-01-01 | as O5 at Freq=8 with the daily file (`ModN=8`) | 1,331,520 | 100% | PASS |
| O7_daily_obs1 | 12 | 1,094 | 1973-01-01 to 1975-12-31 | `obs#1` (daily `t_max`/`t_min`, Freq=1), climate offsets | 249,432 | 100% | PASS |
| O8_rain_snow_obs2 | 12 | 17,520 | 1973-01-01 to 1975-01-01 | `obs#2` (`obs_rain`/`obs_snow` via `HRU_OBS` row 4) | 3,994,560 | 100% | PASS |

`obs` outputs compared: `hru_t, hru_rh, hru_ea, hru_estar, hru_u, hru_p,
hru_rain, hru_snow, hru_newsnow, Pa, cumhru_rain, cumhru_snow,
cumhru_snow_meas, hru_tmax, hru_tmin, hru_tmean, hru_eamean, hru_umean,
hru_rhmean`. In total 48.55 million `obs` values, **every one bit-identical**
to the 17-digit C++ output. With the radiation variables computed in the same
runs (O1, O4-O6) the cases hold 57.66 million values; the radiation variables
differ only in the last digits (worst 4.7e-14 relative, see section 2).

Bit-identity is obtained by evaluating `exp`/`pow` per HRU with the C
library (`math`), exactly as the C++ does, instead of NumPy's vectorised
versions.

### What was translated

* `obs` (`ClassObs.cpp`), variations 0, 1, 2, including `Harder()` and
  `Common::Ice_Bulb`, `Common::estar`.
* Observation corrections attached by the framework: `do_t_day`,
  `do_t_day_Clim`, `do_rh_day`, `do_rh_day_Clim`, `do_p`, `do_p_Clim`,
  `do_ppt`, `do_ppt_Clim`, `do_t`, `do_t_Clim` (`ClassVar.cpp`), selected as
  in `addtoreadlist`/`addtofunctlist` (`ClassModule.cpp`).
* Observation framework (`crhmpy/core/obsdata.py`): several observation
  files on one clock (global `Freq` from the first file, `ModN`, `IndxMin`,
  `Lines`/`IndxMax` with the first file's end as cap, `Veto_Freq`),
  `DoObsStatus` (`GoodDay`/`GoodInterval`), `ReadVar` through `HRU_OBS` with
  `review_HRU_OBS` rows and `declreadobs` overrides, daily functions `INTVL`,
  `AVG`, `DTOT`, `MIN`, `MAX`, `FIRST`, `LAST`, start/end checks against the
  first file.
* `HRU_OBS` default `[1, 2, 3!]` (the `!` series of `Myparser`).

### Upstream behaviour reproduced on purpose

These are properties of the reference engine. They are reproduced, not
corrected, and are listed so that users know about them.

1. **Mixed-phase rain fraction is inverted in the historical engine.**
   Between `tmax_allsnow` and `tmax_allrain` the historical code computes
   `rain = p*(tmax_allrain - T)/(tmax_allrain - tmax_allsnow)`, so the rain
   fraction *grows* as the air gets colder. The modern engine (`a41bf5af`)
   uses `(T - tmax_allsnow)` instead. On Bad Lake this alone changes
   cumulative rain and snow by up to 1.3 mm over three years (first
   difference 1973-01-02 05:00).
2. The modern engine also caps wind used for catch correction (8 m/s Nipher,
   9.5 m/s Smith-Alter, overwriting `hru_u`) and adds `catchadjust = 4`
   (Kochendorfer 2017). The historical engine caps only `hru_umean` at 8 m/s.
   On case O4 the two engines differ by up to 622 mm in cumulative snow.
3. A daily correction (`do_t_day`, `do_ppt`, ...) runs even on days its file
   has no data, i.e. it is applied again to the previous day's values.
4. With daily data (Freq = 1) `ppt_daily_distrib = 0` never adds `ppt`
   (the test `getstep() % Freq == 1` cannot be true).
5. `do_t_day_Clim` stores the lapse-corrected temperature, not the observed
   one, as `t_obs` before adding the warming offset.
6. An `ea` observation without `rh` stops the run (upstream: "not yet
   implemented"); `EAday` is always computed from `rh`.

### Rejected explicitly (no approximation)

Sparse (irregular) observation files, one-line files, first files not
starting at midnight + interval, an observation name in two files, filters in
a secondary file that starts after the first (upstream applies them to the
wrong buffer rows), reads outside a file's coverage (upstream reads outside
its buffer), and the daily functions `TOT`, `POS`, `PEAK`, `COUNT`, `COUNT0`
(not used by translated modules yet).

## 2. Radiation modules re-verified against the historical engine

The v1.21 radiation cases were re-run against the historical 17-digit engine.
Results are identical to v1.21 (the four modules have the same code in both
commits):

| Case | Mode | HRUs | Steps | Worst max rel. error | Result |
|---|---|---|---|---|---|
| A_badlake_hourly | forced (`hru_t`, `hru_ea`, `hru_rh`, `Albedo`) | 3 | 26,280 | 4.2e-13 | PASS |
| B_geometry_hourly | forced | 9 | 17,520 | 1.7e-13 | PASS |
| C_badlake_3hourly | forced | 3 | 8,760 | 7.1e-13 | PASS |
| D_daily | forced | 9 | 730 | 4.3e-14 | PASS |
| E1_independent_sunact_hourly | independent | 9 | 26,280 | 4.9e-14 | PASS |
| E2_independent_qsi_hourly | independent | 9 | 17,520 | 1.7e-13 | PASS |
| E3_independent_daily | independent | 9 | 730 | 4.3e-14 | PASS |

10,150,650 values. In addition, `global`, `calcsun` (variations 0 and 1)
and `longVt` (variation 0) now run **independently with `obs` in Python**
in cases O1 and O4-O6 (worst 4.7e-14). `netall` still needs `Albedo` from the
untranslated `albedo` module, so it is verified with forced inputs only.

## 3. Tests

`tests/data` holds trimmed copies of every case (project, observation files
cut to a window around the first days, and the matching reference output).
For the `obs` cases the trimmed projects were also run on the C++ engine and
reproduce the stored reference exactly, which shows the trimming does not
change the problem. `pytest` runs all 15 fixtures plus framework unit tests
without a compiler: 44 tests pass, 1 is skipped unless `CRHM_EXE` points to
a built engine.

## 4. Reproduce

```bash
bash verification/build_reference.sh /tmp/crhm_ref reference   # historical, 17 digits
python verification/verify_obs.py --upstream /tmp/crhm_ref/historical_p17 \
    --exe /tmp/crhm_ref/historical_p17/crhmcode/crhm --work /tmp/v122/obs
python verification/verify_radiation.py --upstream /tmp/crhm_ref/historical_p17 \
    --exe /tmp/crhm_ref/historical_p17/crhmcode/crhm --work /tmp/v122/rad
```

Full results: `verification/results/obs_verification.json`,
`verification/results/radiation_verification.json`.
