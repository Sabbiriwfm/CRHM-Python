from pathlib import Path

import pytest

from crhmpy.engine import check_supported, run_python
from crhmpy.modules.base import UnsupportedModuleError

DATA = Path(__file__).parent / "data"


def test_full_physical_project_is_rejected_explicitly():
    p = DATA / "A_badlake_hourly" / "project.prj"
    with pytest.raises(UnsupportedModuleError) as e:
        run_python(p)
    msg = str(e.value)
    for m in ("Soil", "Netroute"):
        assert m in msg
    assert "obs:" not in msg            # obs is translated since v1.22
    assert "pbsm:" not in msg and "ebsm:" not in msg    # snow modules translated since v1.40


def test_netall_without_albedo_is_rejected(tmp_path):
    from crhmpy.core.project import Project
    p = Project.read(DATA / "O1_badlake_hourly" / "project.prj")
    mods = p.sections["Modules"]
    p.set_section("Modules", [m for m in mods if m.strip()] + ["netall CRHM 03/22/16"])
    reasons = check_supported(p)
    assert any("Albedo" in r for r in reasons)


def test_supported_project_has_no_reasons():
    from crhmpy.core.project import Project
    assert check_supported(Project.read(DATA / "O4_stations_hourly" / "project.prj")) == []


def test_albedo_and_canopy_need_a_snow_module():
    """albedo/CanopyClearing need SWE from a snow module in the project."""
    from crhmpy.core.project import Project
    p = Project.read(DATA / "O1_badlake_hourly" / "project.prj")
    mods = [m for m in p.sections["Modules"] if m.strip()]
    p.set_section("Modules", mods + ["intcp CRHM 02/24/15", "albedo CRHM 08/11/11"])
    reasons = check_supported(p)
    assert any("albedo" in r and "SWE" in r for r in reasons)
    p.set_section("Modules", mods + ["CanopyClearing#3 CRHM 04/05/19"])
    reasons = check_supported(p)
    for var in ("SWE", "hru_evap", "QsiS_Var"):        # O1 already has longVt (QliVt_Var)
        assert any(var in r for r in reasons), var


def test_canopy_chain_with_snow_module_is_rejected_by_run_python():
    p = DATA / "C9_brandon_canopy3" / "project.prj"
    if not p.exists():
        pytest.skip("C9 fixture not present")
    with pytest.raises(UnsupportedModuleError) as e:
        run_python(p)
    msg = str(e.value)
    assert "evap_Resist" in msg              # evaporation is still untranslated
    assert "pbsm#1:" not in msg and "ebsm#1:" not in msg    # snow modules translated since v1.40
