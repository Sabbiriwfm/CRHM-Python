# Corrections to the original C++ engine

These patches apply to [srlabUsask/crhmcode](https://github.com/srlabUsask/crhmcode).
They are not part of the `crhmpy` package, and `crhmpy.native.build_engine`
does not apply them: it builds the upstream engine as it is.

## `wq_netroute_m_d_nitrogen_fix.patch`

Applies to `ClassWQ_Netroute_M_D.cpp` at commit
`72c845a90a506c0a51b52d3d424f7cb976abe552`. This module moves water and
nutrients between HRUs. The patch corrects three faults:

1. **Nutrients were dropped.** A commented-out `else` set the amount passed to
   the next HRU to zero, so runoff arrived without its nutrients.
2. **Water volumes were updated only for the last nutrient**, so mixing used
   the wrong volumes when several HRUs drain to one. Very small flows were
   also skipped.
3. **Nutrients travelled at a different speed from the water**, because their
   delay coefficients were reset at the start of the run.

The water calculation is unchanged. The faults and the correction apply to
nitrogen and phosphorus, which share this code.

To apply it by hand:

```bash
git clone https://github.com/srlabUsask/crhmcode.git
cd crhmcode
git checkout 72c845a90a506c0a51b52d3d424f7cb976abe552
patch -p1 --fuzz=0 -i /path/to/wq_netroute_m_d_nitrogen_fix.patch
```

`notebooks/CRHM_Wetland_Nutrients_Step_by_Step.ipynb` applies it and compiles
the corrected engine for you.

The patch is a change to GPL-licensed code and is distributed under
GPL-3.0-or-later. It has not been submitted to or reviewed by the CRHM authors.
