"""ORCA native Hirshfeld population parser and fragment charge-transfer calculator."""

from __future__ import annotations

import re
from dataclasses import dataclass
from pathlib import Path
from typing import Iterable

from .io_utils import normalize_element

# Matches ORCA 6 Hirshfeld lines:
#   "   0 Cd   0.451234   0.000000"  or  "   0 Cd   0.451234"
_HIRSH_ROW_RE = re.compile(
    r"^\s*(\d+)\s+([A-Za-z]{1,2})\s+(-?\d+\.\d+)(?:\s+(-?\d+\.\d+))?\s*$"
)


@dataclass(frozen=True)
class HirshfeldAtom:
    """Single atom entry from ORCA's native HIRSHFELD ANALYSIS block."""

    index: int  # 0-based ORCA atom index
    element: str
    charge: float
    spin: float | None = None


def parse_hirshfeld(out_path: str | Path) -> list[HirshfeldAtom]:
    """Parse the last ``HIRSHFELD ANALYSIS`` block from an ORCA ``.out`` file."""
    p = Path(out_path)
    lines = p.read_text(encoding="utf-8", errors="ignore").splitlines()

    last_start: int | None = None
    for i, ln in enumerate(lines):
        if "HIRSHFELD ANALYSIS" in ln:
            last_start = i

    if last_start is None:
        raise ValueError(f"No 'HIRSHFELD ANALYSIS' block found in {p}.")

    atoms: list[HirshfeldAtom] = []
    started_rows = False
    for ln in lines[last_start + 1 :]:
        m = _HIRSH_ROW_RE.match(ln)
        if m:
            started_rows = True
            idx = int(m.group(1))
            el = normalize_element(m.group(2))
            q = float(m.group(3))
            spin = float(m.group(4)) if m.group(4) is not None else None
            atoms.append(HirshfeldAtom(index=idx, element=el, charge=q, spin=spin))
        elif started_rows and (not ln.strip() or ln.strip().startswith("---") or "TOTAL" in ln.upper()):
            break

    if not atoms:
        raise ValueError(f"Found 'HIRSHFELD ANALYSIS' header in {p} but parsed 0 atom rows.")
    return atoms


def summarize_fragment(
    atoms: list[HirshfeldAtom],
    elements: Iterable[str] | None = None,
    indices: Iterable[int] | None = None,
) -> float:
    """Sum Hirshfeld charges for a fragment selected by element symbols and/or 0-based indices."""
    el_set = {normalize_element(e) for e in elements} if elements else None
    idx_set = set(indices) if indices is not None else None

    selected: list[HirshfeldAtom] = []
    for atom in atoms:
        if el_set is not None and atom.element not in el_set:
            continue
        if idx_set is not None and atom.index not in idx_set:
            continue
        selected.append(atom)

    if not selected:
        raise ValueError("No atoms matched the requested fragment filter.")
    return sum(a.charge for a in selected)


def compute_charge_transfer(
    complex_out: str | Path,
    ref_out: str | Path,
    elements: Iterable[str] | None = None,
    indices: Iterable[int] | None = None,
) -> tuple[float, float, float]:
    """Return ``(q_complex, q_ref, delta_q)`` where ``delta_q = q_complex - q_ref``."""
    c_atoms = parse_hirshfeld(complex_out)
    r_atoms = parse_hirshfeld(ref_out)
    q_complex = summarize_fragment(c_atoms, elements=elements, indices=indices)
    q_ref = summarize_fragment(r_atoms, elements=elements, indices=None if elements else indices)
    return q_complex, q_ref, q_complex - q_ref
