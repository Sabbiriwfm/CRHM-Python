import os
from pathlib import Path

import pytest

from crhmpy.native import read_output


def test_read_output_cp1252_units(tmp_path):
    p = tmp_path / "output.txt"
    p.write_bytes("time\thru_t(1)\tSWE(1)\nunits\t(\xbaC)\t(mm)\n1973-01-01T01:00\t-15.5\t0\n1973-01-01T02:00\t-15.6\t0.1\n"
                  .encode("cp1252"))
    df, units = read_output(p)
    assert units["hru_t(1)"] == "(ºC)" and len(df) == 2 and df["SWE(1)"].iloc[1] == 0.1


def test_read_output_rejects_ragged_rows(tmp_path):
    p = tmp_path / "output.txt"
    p.write_text("time\tx(1)\nunits\t(mm)\n1973-01-01T01:00\t1\t2\n")
    with pytest.raises(ValueError):
        read_output(p)


@pytest.mark.skipif(not os.environ.get("CRHM_EXE"),
                    reason="set CRHM_EXE (historical engine) and CRHM_UPSTREAM (its checkout)")
def test_historical_native_run_reproduces_upstream_badlake(tmp_path):
    from crhmpy.native import run_project
    up = Path(os.environ["CRHM_UPSTREAM"]) / "crhmcode/system_regression_test"
    run = run_project(up / "projects/badlake.prj", [up / "projects/badlake.obs"], os.environ["CRHM_EXE"], tmp_path,
                      mapping={"prj/BadLake/Badlake73_76.obs": str(up / "projects/badlake.obs")})
    df, _ = read_output(run / "output.txt")
    ref, _ = read_output(up / "expected_output/badlake_output.txt")
    assert df.shape == ref.shape
    assert (df.columns == ref.columns).all()
    assert (df.iloc[:, 1:].to_numpy() == ref.iloc[:, 1:].to_numpy()).all()
