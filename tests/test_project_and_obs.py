from pathlib import Path

import numpy as np
import pytest

from crhmpy.core.observations import read_obs
from crhmpy.core.project import Parameter, Project

DATA = Path(__file__).parent / "data"


def test_parse_upstream_derived_project_roundtrip(tmp_path):
    p = Project.read(DATA / "A_badlake_hourly" / "project.prj")
    assert p.nhru == 3 and p.dimensions["nlay"] == 2
    names = [m.full_name for m in p.modules]
    assert names[:5] == ["basin", "global", "obs", "calcsun", "longVt"]
    assert p.param("albedo", "Albedo_bare").as_array(3)[0].tolist() == [0.17, 0.17, 0.17]
    # module value overrides Shared (parameter inheritance)
    assert p.param("global", "hru_lat").module == "Shared"
    out = tmp_path / "x.prj"
    p.write(out)
    q = Project.read(out)
    assert q.sections == p.sections and q.order == p.order


def test_parameter_stream_fill_semantics():
    # CRHMmain::OpenProject reads one stream across rows; short layers repeat last value,
    # missing layers copy the previous layer.
    par = Parameter("obs", "HRU_OBS", None, [["1", "2"], ["3", "4"]])
    a = par.as_array(nhru=3, layers=3)
    assert a.tolist() == [[1, 2, 3], [4, 4, 4], [4, 4, 4]]
    par = Parameter("obs", "HRU_OBS", None, [["1", "2"]])
    assert par.as_array(nhru=3, layers=2).tolist() == [[1, 2, 2], [1, 2, 2]]
    par = Parameter("x", "y", None, [["1", "2", "3"]])
    assert par.as_array(3, 2).tolist() == [[1, 2, 3], [1, 2, 3]]


def test_module_variation_and_group_parsing():
    text = "\n".join(["d", "v", "Modules:", "######", "basin CRHM 02/24/12", "longVt#2 CRHM 02/10/16",
                      "Grp Macro 04/20/06", " +obs CRHM 04/20/06", "######"])
    p = Project.parse(text)
    m = p.modules
    assert (m[1].name, m[1].variation) == ("longVt", 2)
    assert m[2].kind == "Macro" and m[3].group_member


def test_obs_filters_and_rejection(tmp_path):
    o = read_obs(DATA / "A_badlake_hourly" / "badlake.obs")
    assert o.freq == 24
    raw = [ln.split() for ln in (DATA / "A_badlake_hourly" / "badlake.obs").read_text(encoding="latin-1").splitlines()[14:20]]
    assert np.isclose(o.data["Qsi"][0, 0], float(raw[0][10]) * 277.8)
    assert "ea" in o.data                       # $ea ea(t, rh)
    bad = tmp_path / "bad.obs"
    bad.write_text("x\nt 1 (C)\n$t smear(t, 2)\n####\n1973 1 1 1 0 1.0\n1973 1 1 2 0 2.0\n")
    with pytest.raises(NotImplementedError, match="smear"):
        read_obs(bad)
