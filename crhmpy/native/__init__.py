"""Native (C++) reference backend.

Builds and runs the original CRHM engine (crhmcode, GPL-3.0) at a pinned
commit.  This backend is the *reference* against which the independent Python
engine is verified; it is not replaced by Python code.

Fixes relative to v1.20:
* ``prepare_native`` no longer calls ``crhm -h`` as a health check
  (upstream ``CRHMArguments.cpp`` exits with status 1 after printing help, so
  v1.20 always raised ``CalledProcessError`` after a successful build).
* The engine is always run with ``TZ=UTC``: upstream date encoding uses
  ``mktime``/``gmtime`` and is time-zone sensitive.
* Output files are decoded as Latin-1/CP1252 (upstream unit strings contain the
  degree sign as byte 0xBA/0xB0, which made v1.20 ``read_output`` raise
  ``UnicodeDecodeError`` on the Bad Lake regression output).
* Two pinned engines are offered: ``historical`` (reproduces the upstream
  regression outputs exactly) and ``modern`` (newer modules, but does not
  reproduce its own repository's expected outputs; see docs/AUDIT_v1.20.md).
* ``precision=17`` builds a verification engine whose only change is the
  number of significant digits written to the output file.

Reference engine (decided for v1.22): ``historical`` (72c845a9) built with
``precision=17`` defines "original CRHM" for numerical verification
(``REFERENCE``).  The modern engine stays available for comparison.
"""
from .build import COMMITS, build_engine  # noqa: F401
from .run import read_output, run_project  # noqa: F401

REFERENCE = dict(which="historical", precision=17)


def build_reference(base="crhm_build", jobs: int = 2):
    """Build the verification reference engine (historical 72c845a9, 17 digits)."""
    return build_engine(base, jobs=jobs, **REFERENCE)

