#!/usr/bin/env bash
# Build the pinned upstream CRHM engines used as references.
#   historical (72c845a9) 17 digits - THE verification reference (default since v1.22)
#   historical (72c845a9) 7 digits  - reproduces upstream regression outputs byte for byte
#   modern     (a41bf5af) 7 / 17    - pinned modern engine; 17 digits verifies compat="modern"
# Pass "reference" as the second argument to build only the verification reference.
# v1.40: the WQ solute-layer comparison uses an instrumented copy of the historical engine;
# make it with: python verification/instrument_wq_dump.py <copy of the historical checkout>, then build.
# Needs: git, g++ (C++14), make, cmake, Boost headers (apt-get install libboost-dev)
set -euo pipefail
BASE=${1:-crhm_build}
HERE=$(cd "$(dirname "$0")/.." && pwd)
WHAT=${2:-all}
python3 - "$BASE" "$HERE" "$WHAT" <<'PY'
import sys
sys.path.insert(0, sys.argv[2])
from crhmpy.native import build_engine
todo = [("historical", 17)]
if sys.argv[3] != "reference":
    todo += [("historical", 7), ("modern", 7), ("modern", 17)]
for which, prec in todo:
    print(which, prec, build_engine(sys.argv[1], which, prec, jobs=4))
PY
