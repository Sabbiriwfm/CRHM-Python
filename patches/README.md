# Corrections to the original C++ engine

These patches apply to [srlabUsask/crhmcode](https://github.com/srlabUsask/crhmcode).
They are not part of the `crhmpy` package, and `crhmpy.native.build_engine`
does not apply them: it builds the upstream engine as it is.

All of them apply at commit `72c845a90a506c0a51b52d3d424f7cb976abe552`, in any order.

## `wq_netroute_m_d_nitrogen_fix.patch`

Applies to `ClassWQ_Netroute_M_D.cpp`. This module moves water and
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

## `wq_soil_units_fix.patch`

Applies to `WQ_Soil_NPCcycling.cpp`. Projects give the starting organic
nitrogen, phosphorus and carbon, and the plant uptake rates, per km², and the
soil code keeps its stores per km². The code still multiplied these inputs by
the HRU area, so an HRU of 0.01 km² started with 1% of the values entered. The
patch removes the area from those 13 lines.

**Results change**, and starting values that were tuned with the original code
need to be tuned again.

## `wq_soil_evaporation_fix.patch`

Applies to `ClassWQ_Soil.cpp`. Evapotranspiration took water out of the soil
layers but left the concentrations as they were, so the nitrogen and phosphorus
dissolved in that water disappeared. With the patch the concentration rises as
the water leaves. If the upper layer dries out, its nutrients move to the lower
layer. Plant uptake is still calculated separately. The water calculation is
unchanged.

One case is not covered: if evapotranspiration empties both soil layers in the
same time step, the nutrients dissolved in them are still lost.

## Applying them

To apply the patches by hand:

```bash
git clone https://github.com/srlabUsask/crhmcode.git
cd crhmcode
git checkout 72c845a90a506c0a51b52d3d424f7cb976abe552
for p in /path/to/patches/*.patch; do patch -p1 --fuzz=0 -i "$p"; done
```

`notebooks/CRHM_Wetland_Nutrients_Step_by_Step.ipynb` applies them and compiles
the corrected engine for you.

The patches are changes to GPL-licensed code and are distributed under
GPL-3.0-or-later. They have not been submitted to or reviewed by the CRHM authors.
