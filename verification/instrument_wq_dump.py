"""Make the instrumented historical engine used to compare WQ_pbsm / WQ_pbsmSnobal solute layers.

The CRHM command-line engine (both pinned commits) crashes when a layered variable is listed
for output, so the 7-substance layers are printed to stderr instead: with WQDUMP=1 set, the
patched engine writes one line per step, substance and HRU at the end of each module's run():

    WQ <step> <substance> <hru> <values, %.17g>

Usage: python verification/instrument_wq_dump.py <copy of the historical crhmcode checkout>
then build that copy as the reference engine (make in crhmcode/, prec = 17).
"""
import sys
from pathlib import Path

ORDER = {
    "ClassWQ_pbsm": ["SWE_conc", "Subl_conc", "Drift_in_conc", "Drift_out_conc", "cumSubl_mWQ",
                     "cumDriftOut_mWQ", "cumDriftIn_mWQ", "cumSno_mWQ"],
    "ClassWQ_pbsmSnobal": ["SWE_conc", "Subl_conc", "cumDriftOut_mWQ", "Drift_out_conc", "Drift_in_conc",
                           "cumSubl_mWQ", "cumDriftIn_mWQ", "cumSno_mWQ"],
}
BASIN = ["BasinSnowLoss_mWQ", "cumBasinSnowLoss_mWQ", "cumBasinSnowGain_mWQ"]


def patch(root: Path) -> None:
    for cls, names in ORDER.items():
        f = root / "crhmcode/src/modules/waterquality" / f"{cls}.cpp"
        src = f.read_text(encoding="latin-1")
        if "WQDUMP" in src:
            continue
        cols = names + BASIN
        fmt = " ".join(["%.17g"] * len(cols))
        args = ", ".join(f"{c}_lay[S][h]" for c in cols)
        line = ('    if (getenv("WQDUMP")) { for (long S = 0; S < numsubstances; ++S) for (long h = 0; h < nhru; ++h) '
                f'fprintf(stderr, "WQ %ld %ld %ld {fmt}\\n", getstep(), S, h, {args}); }}\n')
        marker = f"void {cls}::finish(bool good)"
        i = src.index(marker)
        j = src.rindex("}", 0, i)                     # closing brace of run()
        src = src[:j] + line + src[j:]
        if "#include <cstdio>" not in src:
            src = "#include <cstdio>\n#include <cstdlib>\n" + src
        f.write_text(src, encoding="latin-1")
        print("patched", f)


if __name__ == "__main__":
    patch(Path(sys.argv[1]))
