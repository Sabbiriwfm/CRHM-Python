"""Parser and writer for CRHM ``.prj`` project files.

The layout follows ``CRHMmain::OpenProject`` / ``SaveProject`` in upstream
``core/CRHMmain.cpp``: a description line, a version line, then named sections
``Name:`` delimited by ``######`` lines.  Every section is preserved verbatim
so that unsupported content can be reported rather than silently dropped.

Nothing here is watershed specific: dimensions, HRU counts, dates and
parameters are taken from the file.
"""
from __future__ import annotations

import re
import shlex
from dataclasses import dataclass, field
from pathlib import Path
from typing import Dict, List, Optional, Tuple

import numpy as np

SEP = "######"
# CRHMmain::OpenProject flag sections: a name followed by a single '######'
FLAG_SECTIONS = {"Auto_Run", "Auto_Exit", "Log_All", "Log_Last", "Summarize_all",
                 "Summary_Screen", "Calendar_year", "Daily", "Monthly_summary"}
# Sections written without a trailing colon
NO_COLON = {"Initial_State", "Final_State", "Summary_period", "Log_Time_Format"} | FLAG_SECTIONS


def read_text(path) -> Tuple[str, str]:
    b = Path(path).read_bytes()
    for enc in ("utf-8", "cp1252", "latin-1"):
        try:
            return b.decode(enc), enc
        except UnicodeDecodeError:
            continue
    raise ValueError(f"Cannot decode {path}")


@dataclass
class ModuleEntry:
    """One line of the ``Modules:`` section."""
    raw: str
    name: str            # e.g. 'longVt'
    variation: int       # '#2' -> 2, none -> 0
    kind: str            # 'CRHM' or 'Macro' (or other label)
    version: str
    group_member: bool   # line starts with '+' (member of a group/struct macro)

    @property
    def full_name(self) -> str:
        return self.name + (f"#{self.variation}" if self.variation else "")


@dataclass
class Parameter:
    module: str          # 'Shared' or module name
    name: str
    bounds: Optional[Tuple[str, str]]
    rows: List[List[str]]  # value tokens, one list per row (layer)

    def is_text(self) -> bool:
        return any(t.startswith("'") for r in self.rows for t in r)

    def as_array(self, nhru: int, layers: int = 1) -> np.ndarray:
        """Numeric parameter as (layers, nhru) array.

        Reproduces CRHMmain::OpenProject: all value rows are concatenated into
        one stream and read layer by layer, ``nhru`` values per layer.  When the
        stream runs short, the rest of the current layer repeats the previous
        HRU value; once the stream has failed, every remaining layer is a copy
        of the previous layer.  Rows in the file are therefore *not* layers.
        """
        if self.is_text():
            raise TypeError(f"{self.module} {self.name} is a text parameter")
        stream = [float(v) for r in self.rows for v in r]
        if not stream:
            raise ValueError(f"Parameter {self.module} {self.name} has no values")
        out = np.empty((layers, nhru), float)
        pos = 0
        failed = False
        for ll in range(layers):
            cols = 0
            if not failed:
                while cols < nhru and pos < len(stream):
                    out[ll, cols] = stream[pos]
                    pos += 1
                    cols += 1
                if cols < nhru:
                    failed = True
            if cols == nhru:
                continue
            if cols > 0:
                out[ll, cols:] = out[ll, cols - 1]
            else:
                out[ll] = out[ll - 1]
        return out

    def as_text(self) -> List[str]:
        toks: List[str] = []
        for r in self.rows:
            toks.extend(t.strip("'") for t in r)
        return toks


_PARAM_HEAD = re.compile(r"^(\S+)\s+(\S+)(?:\s+<\s*(\S+)\s+to\s+(\S+)\s*>)?\s*$")


@dataclass
class Project:
    path: Optional[Path]
    description: str
    version_line: str
    sections: Dict[str, List[str]]
    order: List[str]
    encoding: str = "utf-8"
    _params: Optional[Dict[Tuple[str, str], Parameter]] = field(default=None, repr=False)

    # ------------------------------------------------------------------ parse
    @classmethod
    def read(cls, path) -> "Project":
        text, enc = read_text(path)
        p = cls.parse(text)
        p.path = Path(path)
        p.encoding = enc
        return p

    @classmethod
    def parse(cls, text: str) -> "Project":
        lines = text.splitlines()
        if len(lines) < 2:
            raise ValueError("Project file too short")
        description, version_line = lines[0], lines[1]
        sections: Dict[str, List[str]] = {}
        order: List[str] = []
        i = 2
        while i < len(lines):
            head = lines[i].strip()
            if not head:
                i += 1
                continue
            if head.startswith(SEP):   # stray separator (e.g. after TChart)
                i += 1
                continue
            name = head[:-1] if head.endswith(":") else head
            if not re.fullmatch(r"[A-Za-z_]\w*", name):
                raise ValueError(f"Line {i + 1}: expected a section name, got {lines[i]!r}")
            if name in sections:
                raise ValueError(f"Duplicate section {name}")
            if name in FLAG_SECTIONS:
                # flag sections are written as 'Name' followed by one '######'
                sections[name] = []
                order.append(name)
                i += 2 if (i + 1 < len(lines) and lines[i + 1].startswith(SEP)) else 1
                continue
            if i + 1 >= len(lines) or not lines[i + 1].startswith(SEP):
                sections[name] = []
                order.append(name)
                i += 1
                continue
            j = i + 2
            while j < len(lines) and not lines[j].startswith(SEP):
                j += 1
            if j >= len(lines):
                raise ValueError(f"Unterminated section {name}")
            sections[name] = lines[i + 2:j]
            order.append(name)
            i = j + 1
        return cls(None, description, version_line, sections, order)

    # ------------------------------------------------------------- accessors
    def body(self, name: str) -> List[str]:
        return [x for x in self.sections.get(name, []) if x.strip()]

    @property
    def dimensions(self) -> Dict[str, int]:
        d = {}
        for x in self.body("Dimensions"):
            k, v = x.split()[:2]
            d[k] = int(v)
        return d

    @property
    def nhru(self) -> int:
        return self.dimensions["nhru"]

    @property
    def nlay(self) -> int:
        return self.dimensions.get("nlay", 1)

    @property
    def nobs(self) -> int:
        return self.dimensions.get("nobs", 1)

    @property
    def observations(self) -> List[str]:
        return [x.strip() for x in self.body("Observations")]

    def observation_paths(self) -> List[Path]:
        """Observation paths; relative paths resolve against the project folder first."""
        out = []
        for o in self.observations:
            q = Path(o.strip("'\""))
            if not q.is_absolute() and self.path is not None and (self.path.parent / q).exists():
                q = self.path.parent / q
            out.append(q)
        return out

    @property
    def dates(self) -> Tuple[Tuple[int, ...], Tuple[int, ...]]:
        b = self.body("Dates")
        if len(b) < 2:
            raise ValueError("Dates section needs start and end lines")
        return tuple(int(v) for v in b[0].split()), tuple(int(v) for v in b[1].split())

    @property
    def macros(self) -> List[str]:
        return self.body("Macros")

    @property
    def modules(self) -> List[ModuleEntry]:
        out = []
        for raw in self.body("Modules"):
            s = raw.strip()
            member = s.startswith("+")
            s = s.lstrip("+").strip()
            toks = s.split()
            nm = toks[0]
            var = 0
            if "#" in nm:
                nm, v = nm.split("#", 1)
                var = int(v)
            out.append(ModuleEntry(raw, nm, var, toks[1] if len(toks) > 1 else "",
                                   toks[2] if len(toks) > 2 else "", member))
        return out

    def parameters(self) -> Dict[Tuple[str, str], Parameter]:
        if self._params is not None:
            return self._params
        params: Dict[Tuple[str, str], Parameter] = {}
        cur: Optional[Parameter] = None
        for raw in self.sections.get("Parameters", []):
            if not raw.strip():
                continue
            m = _PARAM_HEAD.match(raw.strip())
            first = raw.strip().split()[0]
            is_head = (m is not None and not _looks_like_value(first)
                       and not raw.lstrip().startswith("'"))
            if is_head:
                key = (m.group(1), m.group(2))
                if key in params:
                    raise ValueError(f"Duplicate parameter {key}")
                b = (m.group(3), m.group(4)) if m.group(3) else None
                cur = Parameter(m.group(1), m.group(2), b, [])
                params[key] = cur
            else:
                if cur is None:
                    raise ValueError(f"Parameter value before header: {raw!r}")
                cur.rows.append(_tokens(raw))
        self._params = params
        return params

    def param(self, module: str, name: str) -> Optional[Parameter]:
        """Module-specific value overrides 'Shared' (CRHM parameter inheritance)."""
        ps = self.parameters()
        return ps.get((module, name)) or ps.get(("Shared", name))

    def display_variables(self) -> List[Tuple[str, str, List[int]]]:
        out = []
        for x in self.body("Display_Variable"):
            t = x.split()
            out.append((t[0], t[1], [int(v) for v in t[2:]]))
        return out

    # ----------------------------------------------------------------- write
    def to_text(self) -> str:
        out = [self.description, self.version_line]
        for name in self.order:
            out.append(name if name in NO_COLON else name + ":")
            out.append(SEP)
            if name in FLAG_SECTIONS:
                continue
            out.extend(self.sections[name])
            out.append(SEP)
        return "\n".join(out) + "\n"

    def write(self, path) -> None:
        Path(path).write_bytes(self.to_text().encode(self.encoding))

    def set_section(self, name: str, lines: List[str], after: Optional[str] = None) -> None:
        if name not in self.sections:
            if after and after in self.order:
                self.order.insert(self.order.index(after) + 1, name)
            else:
                self.order.append(name)
        self.sections[name] = list(lines)
        self._params = None


def _looks_like_value(tok: str) -> bool:
    try:
        float(tok)
        return True
    except ValueError:
        return False


def _tokens(line: str) -> List[str]:
    """Split a parameter value row; quoted strings ('a b') stay single tokens."""
    if "'" not in line:
        return line.split()
    lex = shlex.shlex(line, posix=False)
    lex.whitespace_split = True
    lex.quotes = "'"
    return list(lex)
