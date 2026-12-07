"""Shared I/O helpers, trajectory parsing, and def2-ECP electron tables."""

from __future__ import annotations

import re
from dataclasses import dataclass
from pathlib import Path
from typing import Iterable

Atom = tuple[str, tuple[float, float, float]]


@dataclass(frozen=True)
class Frame:
    """Single frame parsed from an XYZ trajectory."""

    index: int  # 1-based frame index
    energy: float | None
    comment: str
    raw_lines: list[str]
    atoms: list[Atom]


# All-electron counts for H-Kr (Z = 1..36) plus standard def2-ECP valence
# electron counts for 4d/5p/5d heavy elements (ORCA default def2-ECP).
DEF2_ECP_ELECTRONS: dict[str, int] = {
    "H": 1, "He": 2,
    "Li": 3, "Be": 4, "B": 5, "C": 6, "N": 7, "O": 8, "F": 9, "Ne": 10,
    "Na": 11, "Mg": 12, "Al": 13, "Si": 14, "P": 15, "S": 16, "Cl": 17, "Ar": 18,
    "K": 19, "Ca": 20, "Sc": 21, "Ti": 22, "V": 23, "Cr": 24, "Mn": 25, "Fe": 26,
    "Co": 27, "Ni": 28, "Cu": 29, "Zn": 30, "Ga": 31, "Ge": 32, "As": 33, "Se": 34,
    "Br": 35, "Kr": 36,
    # 5th period (28-electron ECP core)
    "Rb": 9, "Sr": 10, "Y": 11, "Zr": 12, "Nb": 13, "Mo": 14, "Tc": 15, "Ru": 16,
    "Rh": 17, "Pd": 18, "Ag": 19, "Cd": 20, "In": 21, "Sn": 22, "Sb": 23, "Te": 24,
    "I": 25, "Xe": 26,
    # Common 6th period (60-electron ECP core)
    "Cs": 9, "Ba": 10, "Hf": 12, "Ta": 13, "W": 14, "Re": 15, "Os": 16, "Ir": 17,
    "Pt": 18, "Au": 19, "Hg": 20, "Tl": 21, "Pb": 22, "Bi": 23,
}

_ENERGY_COMMENT_RE = re.compile(r"\bE\s+(-?\d+\.\d+)")
_FLOAT_FALLBACK_RE = re.compile(r"(-?\d+\.\d{4,})")


def normalize_element(symbol: str) -> str:
    """Normalize an element symbol (e.g. 'cd' -> 'Cd', 'H1' -> 'H')."""
    cleaned = "".join(ch for ch in symbol.strip() if ch.isalpha())
    if not cleaned:
        raise ValueError(f"Invalid element symbol: {symbol!r}")
    return cleaned[0].upper() + cleaned[1:].lower()


def read_xyz(path: str | Path) -> tuple[str, list[str], list[Atom]]:
    """Read a single-frame XYZ file, preserving original coordinate lines."""
    p = Path(path)
    lines = p.read_text(encoding="utf-8", errors="ignore").splitlines()
    non_empty = [ln for ln in lines if ln.strip()]
    if len(non_empty) < 3:
        raise ValueError(f"XYZ file {p} has too few lines.")
    nat = int(non_empty[0].split()[0])
    comment = non_empty[1]
    raw_lines = non_empty[2 : 2 + nat]
    if len(raw_lines) != nat:
        raise ValueError(f"Expected {nat} atom lines in {p}, found {len(raw_lines)}.")
    atoms: list[Atom] = []
    for ln in raw_lines:
        parts = ln.split()
        el = normalize_element(parts[0])
        coords = (float(parts[1]), float(parts[2]), float(parts[3]))
        atoms.append((el, coords))
    return comment, raw_lines, atoms


def parse_energy_from_comment(comment: str) -> float | None:
    """Extract frame energy from an ORCA trajectory XYZ comment line."""
    m = _ENERGY_COMMENT_RE.search(comment)
    if not m:
        m = _FLOAT_FALLBACK_RE.search(comment)
    return float(m.group(1)) if m else None


def read_trajectory(path: str | Path) -> list[Frame]:
    """Read a single- or multi-frame XYZ trajectory file."""
    p = Path(path)
    lines = p.read_text(encoding="utf-8", errors="ignore").splitlines()
    frames: list[Frame] = []
    i = 0
    n_lines = len(lines)
    while i < n_lines:
        if not lines[i].strip():
            i += 1
            continue
        nat = int(lines[i].split()[0])
        comment = lines[i + 1] if i + 1 < n_lines else ""
        raw_lines = lines[i + 2 : i + 2 + nat]
        if len(raw_lines) != nat:
            raise ValueError(
                f"Truncated frame {len(frames) + 1} in {p}: expected {nat} atoms, got {len(raw_lines)}."
            )
        atoms: list[Atom] = []
        for ln in raw_lines:
            parts = ln.split()
            el = normalize_element(parts[0])
            atoms.append((el, (float(parts[1]), float(parts[2]), float(parts[3]))))
        frames.append(
            Frame(
                index=len(frames) + 1,
                energy=parse_energy_from_comment(comment),
                comment=comment,
                raw_lines=raw_lines,
                atoms=atoms,
            )
        )
        i += 2 + nat
    if not frames:
        raise ValueError(f"No frames parsed from {p}.")
    return frames


def count_electrons(
    elements: Iterable[str],
    charge: int = 0,
    electron_map: dict[str, int] | None = None,
) -> int:
    """Return total active electrons under def2-ECP (or custom map) for a given charge."""
    table = electron_map or DEF2_ECP_ELECTRONS
    total = 0
    for el in elements:
        sym = normalize_element(el)
        if sym not in table:
            raise KeyError(f"Element {sym!r} is missing from electron count table.")
        total += table[sym]
    return total - charge


def check_spin_parity(n_electrons: int, multiplicity: int) -> bool:
    """Return True if electron count parity matches spin multiplicity (2S + 1)."""
    if multiplicity < 1:
        return False
    return (n_electrons % 2 == 0) == (multiplicity % 2 == 1)
