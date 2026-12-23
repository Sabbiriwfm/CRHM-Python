# Numerical verification, v1.21

Reference engine: upstream crhmcode `a41bf5af` built with one change only,
`core/ReportStream.cpp` `prec = 7` -> `prec = 17` (output digits). The four
translated modules are algorithmically identical in the historical and modern
commits (checked by normalised source diff), and their 7-digit outputs are
identical between the two engines on Bad Lake.

Pass criterion at every time step, every HRU, every variable:
relative error <= 1e-12, or absolute error <= 1e-12.

Two kinds of cases:

* **forced inputs**: translated modules run in their upstream order and feed
  each other; variables from modules that are *not yet translated*
  (`hru_t`, `hru_ea`, `hru_rh` from `obs`, `Albedo` from `albedo`)
  are injected from the C++ output each step.
* **independent**: the Python engine reads the `.prj` and `.obs` files
  itself and runs with no C++ involvement; output compared afterwards.

| Case | Mode | HRUs | Steps | Period | Variables | Worst max rel. error | Bit-identical values | Result |
|---|---|---|---|---|---|---|---|---|
| A_badlake_hourly | forced inputs | 3 | 26,280 | 1973-01-01 to 1976-01-01 | 22 | 4.2e-13 | 94.7% | PASS |
| B_geometry_hourly | forced inputs | 9 | 17,520 | 1973-01-01 to 1975-01-01 | 16 | 1.7e-13 | 94.2% | PASS |
| C_badlake_3hourly | forced inputs | 3 | 8,760 | 1973-01-01 to 1976-01-01 | 22 | 7.1e-13 | 91.8% | PASS |
| D_daily | forced inputs | 9 | 730 | 1973-01-01 to 1974-12-31 | 16 | 4.3e-14 | 92.7% | PASS |
| E1_independent_sunact_hourly | independent | 9 | 26,280 | 1973-01-01 to 1976-01-01 | 13 | 4.9e-14 | 94.7% | PASS |
| E2_independent_qsi_hourly | independent | 9 | 17,520 | 1973-01-01 to 1975-01-01 | 13 | 1.7e-13 | 93.9% | PASS |
| E3_independent_daily | independent | 9 | 730 | 1973-01-01 to 1974-12-31 | 13 | 4.3e-14 | 91.9% | PASS |

10,150,650 values compared in total; all pass. Remaining differences are
last-digit rounding in transcendental functions (NumPy vs glibc `libm`).

Variation coverage: `calcsun` 0 (SunAct), 0 (fallback to Qsi), 1, 2;
`longVt` 0, 1, 3 (variation 2 needs `QsiD_Var` from `Annandale`, which is
not yet translated; its code path shares the expression verified for 0 and 1);
`global` at Freq 24, 8 and 1; `netall` at Freq 24 and 8. Geometry:
latitude -60 to 85, slope 0 to 60 degrees, all aspects, elevation 0 to 4000 m,
Time_Offset -6 to 3 h.

Synthetic observation columns (`QsiDObs`, `QsiD_Obs`, `Qli`, 3-hourly and
daily series) are deterministic transformations of upstream `badlake.obs`
used only as forcing for both engines.

## Reproduce

```bash
bash verification/build_reference.sh /tmp/crhm_ref      # builds both engines + 17-digit build
python verification/verify_radiation.py --upstream /tmp/crhm_ref/modern \
       --exe /tmp/crhm_ref/modern_p17/build/crhm --work /tmp/vwork
python -m pytest tests                                    # uses stored fixtures, no compiler needed
```

## Per-variable results

| Case | Variable | max abs | max rel | identical |
|---|---|---|---|---|
| A_badlake_hourly | QdroD | 7.11e-15 | 2.73e-16 | 94.5% |
| A_badlake_hourly | QdroDext | 0.00e+00 | 0.00e+00 | 100.0% |
| A_badlake_hourly | QdfoD | 1.33e-15 | 3.69e-16 | 87.1% |
| A_badlake_hourly | Qdro | 4.55e-13 | 1.22e-14 | 96.7% |
| A_badlake_hourly | Qdfo | 4.26e-14 | 6.24e-16 | 94.3% |
| A_badlake_hourly | Qdflat | 3.41e-13 | 5.41e-16 | 97.6% |
| A_badlake_hourly | QdflatE | 0.00e+00 | 0.00e+00 | 100.0% |
| A_badlake_hourly | QdflatD | 1.42e-14 | 4.19e-16 | 94.5% |
| A_badlake_hourly | SolAng | 4.44e-16 | 2.94e-15 | 93.1% |
| A_badlake_hourly | SunMax | 0.00e+00 | 0.00e+00 | 100.0% |
| A_badlake_hourly | cosxs | 0.00e+00 | 0.00e+00 | 100.0% |
| A_badlake_hourly | cosxsflat | 0.00e+00 | 0.00e+00 | 100.0% |
| A_badlake_hourly | hru_SunAct | 0.00e+00 | 0.00e+00 | 100.0% |
| A_badlake_hourly | tau | 0.00e+00 | 0.00e+00 | 100.0% |
| A_badlake_hourly | Qli_Var | 2.27e-13 | 6.13e-16 | 92.5% |
| A_badlake_hourly | QliVt_Var | 1.71e-13 | 5.74e-16 | 94.0% |
| A_badlake_hourly | net | 1.33e-15 | 7.19e-14 | 93.9% |
| A_badlake_hourly | Rn | 5.55e-16 | 7.19e-14 | 94.2% |
| A_badlake_hourly | netD | 5.33e-15 | 6.28e-14 | 84.8% |
| A_badlake_hourly | RnD | 1.78e-15 | 4.19e-13 | 84.3% |
| A_badlake_hourly | RnD_POS | 1.78e-15 | 5.69e-15 | 83.4% |
| A_badlake_hourly | cum_net | 1.14e-13 | 1.11e-14 | 98.6% |
| B_geometry_hourly | QdroD | 7.11e-15 | 1.42e-15 | 89.1% |
| B_geometry_hourly | QdroDext | 0.00e+00 | 0.00e+00 | 100.0% |
| B_geometry_hourly | QdfoD | 2.66e-15 | 6.41e-16 | 77.7% |
| B_geometry_hourly | Qdro | 4.55e-13 | 3.41e-14 | 94.8% |
| B_geometry_hourly | Qdfo | 5.68e-14 | 1.36e-15 | 89.1% |
| B_geometry_hourly | Qdflat | 4.55e-13 | 6.09e-16 | 95.3% |
| B_geometry_hourly | QdflatE | 0.00e+00 | 0.00e+00 | 100.0% |
| B_geometry_hourly | QdflatD | 1.42e-14 | 4.95e-16 | 91.9% |
| B_geometry_hourly | SolAng | 4.44e-16 | 4.86e-14 | 92.9% |
| B_geometry_hourly | SunMax | 0.00e+00 | 0.00e+00 | 100.0% |
| B_geometry_hourly | cosxs | 0.00e+00 | 0.00e+00 | 100.0% |
| B_geometry_hourly | cosxsflat | 0.00e+00 | 0.00e+00 | 100.0% |
| B_geometry_hourly | hru_SunAct | 1.07e-14 | 1.67e-13 | 89.4% |
| B_geometry_hourly | tau | 0.00e+00 | 0.00e+00 | 100.0% |
| B_geometry_hourly | Qli_Var | 2.91e-11 | 6.62e-16 | 92.4% |
| B_geometry_hourly | QliVt_Var | 1.46e-11 | 4.01e-14 | 94.3% |
| C_badlake_3hourly | QdroD | 3.55e-15 | 3.07e-16 | 92.6% |
| C_badlake_3hourly | QdroDext | 0.00e+00 | 0.00e+00 | 100.0% |
| C_badlake_3hourly | QdfoD | 8.88e-16 | 3.95e-16 | 86.3% |
| C_badlake_3hourly | Qdro | 2.27e-13 | 1.22e-14 | 95.3% |
| C_badlake_3hourly | Qdfo | 3.55e-14 | 5.76e-16 | 93.9% |
| C_badlake_3hourly | Qdflat | 3.41e-13 | 4.36e-16 | 96.6% |
| C_badlake_3hourly | QdflatE | 0.00e+00 | 0.00e+00 | 100.0% |
| C_badlake_3hourly | QdflatD | 7.11e-15 | 2.88e-16 | 94.2% |
| C_badlake_3hourly | SolAng | 3.33e-16 | 2.94e-15 | 91.5% |
| C_badlake_3hourly | SunMax | 0.00e+00 | 0.00e+00 | 100.0% |
| C_badlake_3hourly | cosxs | 0.00e+00 | 0.00e+00 | 100.0% |
| C_badlake_3hourly | cosxsflat | 0.00e+00 | 0.00e+00 | 100.0% |
| C_badlake_3hourly | hru_SunAct | 5.33e-15 | 1.19e-15 | 92.7% |
| C_badlake_3hourly | tau | 0.00e+00 | 0.00e+00 | 100.0% |
| C_badlake_3hourly | Qli_Var | 0.00e+00 | 0.00e+00 | 100.0% |
| C_badlake_3hourly | QliVt_Var | 5.68e-14 | 2.08e-16 | 98.5% |
| C_badlake_3hourly | net | 3.55e-15 | 7.11e-13 | 88.7% |
| C_badlake_3hourly | Rn | 1.33e-15 | 7.11e-13 | 89.1% |
| C_badlake_3hourly | netD | 7.11e-15 | 2.16e-14 | 79.2% |
| C_badlake_3hourly | RnD | 2.66e-15 | 8.29e-14 | 80.2% |
| C_badlake_3hourly | RnD_POS | 2.66e-15 | 8.86e-15 | 84.5% |
| C_badlake_3hourly | cum_net | 9.09e-13 | 2.24e-14 | 56.6% |
| D_daily | QdroD | 1.07e-14 | 1.42e-15 | 88.5% |
| D_daily | QdroDext | 0.00e+00 | 0.00e+00 | 100.0% |
| D_daily | QdfoD | 2.66e-15 | 6.32e-16 | 78.6% |
| D_daily | Qdro | 1.14e-13 | 1.47e-15 | 90.1% |
| D_daily | Qdfo | 3.55e-14 | 6.96e-16 | 80.4% |
| D_daily | Qdflat | 1.71e-13 | 5.04e-16 | 91.9% |
| D_daily | QdflatE | 0.00e+00 | 0.00e+00 | 100.0% |
| D_daily | QdflatD | 1.42e-14 | 4.18e-16 | 90.5% |
| D_daily | SolAng | 1.39e-16 | 1.13e-15 | 86.7% |
| D_daily | SunMax | 0.00e+00 | 0.00e+00 | 100.0% |
| D_daily | cosxs | 0.00e+00 | 0.00e+00 | 100.0% |
| D_daily | cosxsflat | 0.00e+00 | 0.00e+00 | 100.0% |
| D_daily | hru_SunAct | 1.07e-14 | 4.32e-14 | 88.6% |
| D_daily | tau | 0.00e+00 | 0.00e+00 | 100.0% |
| D_daily | Qli_Var | 1.82e-12 | 4.87e-16 | 93.2% |
| D_daily | QliVt_Var | 9.09e-13 | 1.72e-15 | 94.7% |
| E1_independent_sunact_hourly | QdroD | 7.11e-15 | 1.42e-15 | 89.1% |
| E1_independent_sunact_hourly | QdroDext | 0.00e+00 | 0.00e+00 | 100.0% |
| E1_independent_sunact_hourly | QdfoD | 2.66e-15 | 6.41e-16 | 77.7% |
| E1_independent_sunact_hourly | Qdro | 4.55e-13 | 3.41e-14 | 94.8% |
| E1_independent_sunact_hourly | Qdfo | 5.68e-14 | 1.36e-15 | 89.1% |
| E1_independent_sunact_hourly | Qdflat | 4.55e-13 | 6.09e-16 | 95.3% |
| E1_independent_sunact_hourly | QdflatE | 0.00e+00 | 0.00e+00 | 100.0% |
| E1_independent_sunact_hourly | QdflatD | 1.42e-14 | 4.95e-16 | 91.9% |
| E1_independent_sunact_hourly | SolAng | 4.44e-16 | 4.86e-14 | 92.9% |
| E1_independent_sunact_hourly | SunMax | 0.00e+00 | 0.00e+00 | 100.0% |
| E1_independent_sunact_hourly | cosxs | 0.00e+00 | 0.00e+00 | 100.0% |
| E1_independent_sunact_hourly | cosxsflat | 0.00e+00 | 0.00e+00 | 100.0% |
| E1_independent_sunact_hourly | hru_SunAct | 0.00e+00 | 0.00e+00 | 100.0% |
| E2_independent_qsi_hourly | QdroD | 7.11e-15 | 1.42e-15 | 89.1% |
| E2_independent_qsi_hourly | QdroDext | 0.00e+00 | 0.00e+00 | 100.0% |
| E2_independent_qsi_hourly | QdfoD | 2.66e-15 | 6.41e-16 | 77.7% |
| E2_independent_qsi_hourly | Qdro | 4.55e-13 | 3.41e-14 | 94.8% |
| E2_independent_qsi_hourly | Qdfo | 5.68e-14 | 1.36e-15 | 89.1% |
| E2_independent_qsi_hourly | Qdflat | 4.55e-13 | 6.09e-16 | 95.3% |
| E2_independent_qsi_hourly | QdflatE | 0.00e+00 | 0.00e+00 | 100.0% |
| E2_independent_qsi_hourly | QdflatD | 1.42e-14 | 4.95e-16 | 91.9% |
| E2_independent_qsi_hourly | SolAng | 4.44e-16 | 4.86e-14 | 92.9% |
| E2_independent_qsi_hourly | SunMax | 0.00e+00 | 0.00e+00 | 100.0% |
| E2_independent_qsi_hourly | cosxs | 0.00e+00 | 0.00e+00 | 100.0% |
| E2_independent_qsi_hourly | cosxsflat | 0.00e+00 | 0.00e+00 | 100.0% |
| E2_independent_qsi_hourly | hru_SunAct | 1.07e-14 | 1.67e-13 | 89.4% |
| E3_independent_daily | QdroD | 1.07e-14 | 1.42e-15 | 88.5% |
| E3_independent_daily | QdroDext | 0.00e+00 | 0.00e+00 | 100.0% |
| E3_independent_daily | QdfoD | 2.66e-15 | 6.32e-16 | 78.6% |
| E3_independent_daily | Qdro | 1.14e-13 | 1.47e-15 | 90.1% |
| E3_independent_daily | Qdfo | 3.55e-14 | 6.96e-16 | 80.4% |
| E3_independent_daily | Qdflat | 1.71e-13 | 5.04e-16 | 91.9% |
| E3_independent_daily | QdflatE | 0.00e+00 | 0.00e+00 | 100.0% |
| E3_independent_daily | QdflatD | 1.42e-14 | 4.18e-16 | 90.5% |
| E3_independent_daily | SolAng | 1.39e-16 | 1.13e-15 | 86.7% |
| E3_independent_daily | SunMax | 0.00e+00 | 0.00e+00 | 100.0% |
| E3_independent_daily | cosxs | 0.00e+00 | 0.00e+00 | 100.0% |
| E3_independent_daily | cosxsflat | 0.00e+00 | 0.00e+00 | 100.0% |
| E3_independent_daily | hru_SunAct | 1.07e-14 | 4.32e-14 | 88.6% |
