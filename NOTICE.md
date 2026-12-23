# Notice and attribution

CRHM-Python contains code translated from, and test data derived from, the
Cold Regions Hydrological Model source code:

* crhmcode, https://github.com/srlabUsask/crhmcode
  Copyright CRHMcode's Authors or Contributors (Centre for Hydrology,
  University of Saskatchewan, and contributors), licensed under the GNU
  General Public License version 3 or later.

Translated files name their upstream source file in their module docstring.
The default (`compat="historical"`) code paths translate crhmcode commit
72c845a9; the `compat="modern"` paths translate commit a41bf5af.
Observation files in `tests/data/` are subsets or deterministic
transformations of upstream `crhmcode/system_regression_test/projects/`
files `badlake.obs`, `Brandon_hourly_t_u_rh_1960-2006.obs`,
`Brandon_daily_ppt_1960-2006.obs`, `Yorkton_hourly_trhu_1Jan1953-30Oct2007.obs`
and `SmithCreek_compiled_daily_ppt_1Jan1953-30Oct2007.obs`; project files are
derived from the upstream `badlake.prj` and `Brandon_all_wetland_hru_0_pct.prj`.
`legacy/v1.20/ClassMuskingum.*` and `ClassClark.*` are verbatim upstream files.

`crhmpy/core/libm.py` and `crhmpy/core/_libm_tables.py` are translated from the
GNU C Library 2.39 (`sysdeps/ieee754/dbl-64`), Copyright (C) 2001-2024 Free
Software Foundation, Inc., licensed under LGPL-2.1-or-later.

CRHM-Python as a whole is distributed under GPL-3.0-or-later (see LICENSE).
Earlier snapshots of this repository carried the Unlicense; that dedication was
not valid for the GPL-derived parts and is withdrawn from v1.21 on.
