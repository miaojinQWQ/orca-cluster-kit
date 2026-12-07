"""Geometry auditing for metal-ligand bond lengths and H-capping artifacts."""

from __future__ import annotations

import math
from dataclasses import dataclass
from pathlib import Path
from typing import Iterable

from .io_utils import Atom, normalize_element, read_trajectory

DEFAULT_XH_LIMITS: dict[str, float] = {
    "S": 1.50,
    "Zn": 1.70,
    "Cd": 1.85,
    "C": 1.20,
    "N": 1.20,
    "O": 1.15,
    "I": 1.75,
}


@dataclass(frozen=True)
class BondAuditResult:
    """Metal-ligand coordination and bond-length statistics."""

    per_metal: list[tuple[int, str, int, list[float]]]
    interior_bonds: list[float]
    surface_bonds: list[float]
    ref_range: tuple[float, float] | None
    interior_in_range: bool | None


@dataclass(frozen=True)
class HydrogenAuditResult:
    """Hydrogen detachment and H2 formation diagnostic result."""

    total_atoms: int
    total_hydrogens: int
    stretched: list[tuple[int, str, float]]
    detached: list[tuple[int, str, float]]
    h2_pairs: list[tuple[int, int, float]]

    @property
    def is_clean(self) -> bool:
        return not self.stretched and not self.detached and not self.h2_pairs


def audit_bonds(
    atoms: list[Atom],
    metals: Iterable[str],
    ligands: Iterable[str] = ("S",),
    cutoff: float = 3.0,
    interior_cn: int = 4,
    ref_range: tuple[float, float] | None = None,
) -> BondAuditResult:
    """Inspect metal-ligand coordination numbers and bond length distributions."""
    metal_set = {normalize_element(m) for m in metals}
    ligand_set = {normalize_element(l) for l in ligands}

    ligand_pts = [(idx, pos) for idx, (el, pos) in enumerate(atoms) if el in ligand_set]
    per_metal: list[tuple[int, str, int, list[float]]] = []
    interior: list[float] = []
    surface: list[float] = []

    for idx, (el, pos_m) in enumerate(atoms):
        if el not in metal_set:
            continue
        bonds = sorted(
            math.dist(pos_m, pos_l)
            for _, pos_l in ligand_pts
            if math.dist(pos_m, pos_l) < cutoff
        )
        per_metal.append((idx, el, len(bonds), bonds))
        if len(bonds) >= interior_cn:
            interior.extend(bonds)
        else:
            surface.extend(bonds)

    in_range: bool | None = None
    if ref_range is not None and interior:
        avg = sum(interior) / len(interior)
        in_range = ref_range[0] <= avg <= ref_range[1]

    return BondAuditResult(
        per_metal=per_metal,
        interior_bonds=interior,
        surface_bonds=surface,
        ref_range=ref_range,
        interior_in_range=in_range,
    )


def audit_hydrogens(
    atoms: list[Atom],
    bond_limits: dict[str, float] | None = None,
    stretch_cutoff: float = 2.20,
    h2_cutoff: float = 1.00,
) -> HydrogenAuditResult:
    """Detect stretched/detached capping hydrogens and H2 reductive-elimination pairs."""
    limits = {**DEFAULT_XH_LIMITS, **(bond_limits or {})}
    heavy = [(idx, el, pos) for idx, (el, pos) in enumerate(atoms) if el != "H"]
    hydrogens = [(idx, pos) for idx, (el, pos) in enumerate(atoms) if el == "H"]

    stretched: list[tuple[int, str, float]] = []
    detached: list[tuple[int, str, float]] = []

    if heavy:
        for h_idx, h_pos in hydrogens:
            _, host_el, host_pos = min(heavy, key=lambda item: math.dist(h_pos, item[2]))
            d = math.dist(h_pos, host_pos)
            lim = limits.get(host_el, 2.00)
            if d > stretch_cutoff:
                detached.append((h_idx, host_el, d))
            elif d > lim:
                stretched.append((h_idx, host_el, d))

    h2_pairs: list[tuple[int, int, float]] = []
    for i in range(len(hydrogens)):
        idx_i, pos_i = hydrogens[i]
        for j in range(i + 1, len(hydrogens)):
            idx_j, pos_j = hydrogens[j]
            d = math.dist(pos_i, pos_j)
            if d < h2_cutoff:
                h2_pairs.append((idx_i, idx_j, d))

    return HydrogenAuditResult(
        total_atoms=len(atoms),
        total_hydrogens=len(hydrogens),
        stretched=stretched,
        detached=detached,
        h2_pairs=h2_pairs,
    )


def audit_trajectory_hydrogens(
    trj_path: str | Path,
    bond_limits: dict[str, float] | None = None,
    stretch_cutoff: float = 2.20,
    h2_cutoff: float = 1.00,
) -> list[tuple[int, HydrogenAuditResult]]:
    """Scan all frames of a trajectory and return frames with H or H2 anomalies."""
    frames = read_trajectory(trj_path)
    anomalies: list[tuple[int, HydrogenAuditResult]] = []
    for frame in frames:
        res = audit_hydrogens(
            frame.atoms,
            bond_limits=bond_limits,
            stretch_cutoff=stretch_cutoff,
            h2_cutoff=h2_cutoff,
        )
        if not res.is_clean:
            anomalies.append((frame.index, res))
    return anomalies
