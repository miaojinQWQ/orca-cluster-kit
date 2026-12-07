"""Automated tetrahedral hydrogen passivation with hard even-electron enforcement."""

from __future__ import annotations

import math
from dataclasses import dataclass
from pathlib import Path
from typing import Iterable

from .io_utils import DEF2_ECP_ELECTRONS, Atom, count_electrons, normalize_element, read_xyz

DEFAULT_H_LENGTHS: dict[str, float] = {
    "Cd": 1.70,
    "Zn": 1.60,
    "S": 1.34,
    "Se": 1.46,
    "Te": 1.66,
    "O": 0.96,
    "N": 1.01,
    "C": 1.09,
    "P": 1.42,
}


@dataclass(frozen=True)
class CapResult:
    """Summary of a hydrogen capping run."""

    output_path: Path
    original_atoms: int
    added_hydrogens: int
    total_electrons: int
    parity_fixed: bool
    warnings: list[str]
    actions: list[str]


def _vnorm(v: list[float]) -> list[float]:
    n = math.sqrt(sum(x * x for x in v))
    return [x / n for x in v] if n > 1e-12 else [0.0, 0.0, 0.0]


def _vadd(a: list[float], b: list[float]) -> list[float]:
    return [a[0] + b[0], a[1] + b[1], a[2] + b[2]]


def _vsub(a: tuple[float, float, float], b: tuple[float, float, float]) -> list[float]:
    return [a[0] - b[0], a[1] - b[1], a[2] - b[2]]


def _vscale(a: list[float], s: float) -> list[float]:
    return [a[0] * s, a[1] * s, a[2] * s]


def _vdot(a: list[float], b: list[float]) -> float:
    return a[0] * b[0] + a[1] * b[1] + a[2] * b[2]


def _vcross(a: list[float], b: list[float]) -> list[float]:
    return [
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    ]


def tetra_dirs(existing: list[list[float]]) -> list[list[float]]:
    """Return 4-k tetrahedral unit vectors opposite to ``existing`` bond unit vectors."""
    k = len(existing)
    if k == 0:
        return [[0.0, 0.0, 1.0]]
    if k == 1:
        d0 = _vscale(existing[0], -1.0)
        tmp = [1.0, 0.0, 0.0] if abs(d0[0]) < 0.9 else [0.0, 1.0, 0.0]
        e1 = _vnorm(_vcross(d0, tmp))
        e2 = _vcross(d0, e1)
        cos_t, sin_t = -1.0 / 3.0, math.sqrt(8.0 / 9.0)
        dirs = [d0]
        for phi in (0.0, 2.0 * math.pi / 3.0, 4.0 * math.pi / 3.0):
            tangential = _vadd(_vscale(e1, math.cos(phi)), _vscale(e2, math.sin(phi)))
            dirs.append(_vadd(_vscale(d0, cos_t), _vscale(tangential, sin_t)))
        return dirs
    if k == 2:
        v1, v2 = existing
        s = _vadd(v1, v2)
        c = _vdot(v1, v2)
        if abs(1.0 + c) < 0.05:
            # Nearly collinear bonds: place two perpendicular vectors.
            axis = _vnorm(s) if math.sqrt(_vdot(s, s)) > 1e-6 else [0.0, 0.0, 1.0]
            tmp = [1.0, 0.0, 0.0] if abs(axis[0]) < 0.9 else [0.0, 1.0, 0.0]
            w = _vnorm(_vcross(axis, tmp))
            return [w, _vscale(w, -1.0)]
        alpha = -1.0 / (3.0 * (1.0 + c))
        beta = math.sqrt(max(1.0 - alpha * alpha * (2.0 + 2.0 * c), 0.0))
        w = _vnorm(_vcross(v1, v2))
        if beta < 1e-3 or math.sqrt(_vdot(w, w)) < 1e-6:
            return [_vscale(_vnorm(s), -1.0)]
        return [
            _vadd(_vscale(s, alpha), _vscale(w, beta)),
            _vadd(_vscale(s, alpha), _vscale(w, -beta)),
        ]
    if k == 3:
        s = [0.0, 0.0, 0.0]
        for v in existing:
            s = _vadd(s, v)
        if math.sqrt(_vdot(s, s)) < 1e-6:
            normal = _vnorm(_vcross(existing[0], existing[1]))
            return [normal if math.sqrt(_vdot(normal, normal)) > 1e-6 else [0.0, 0.0, 1.0]]
        return [_vscale(_vnorm(s), -1.0)]
    return []


def best_gap_dir(
    center: tuple[float, float, float],
    all_pts: list[tuple[float, float, float]],
    bond_len: float,
    n_samples: int = 90,
) -> list[float]:
    """Sample a Fibonacci sphere around ``center`` to maximize nearest-neighbor clearance."""
    best = [0.0, 0.0, 1.0]
    best_score = -1.0
    golden_angle = math.pi * (3.0 - math.sqrt(5.0))
    for m in range(n_samples):
        y = 1.0 - 2.0 * (m + 0.5) / n_samples
        rr = math.sqrt(max(0.0, 1.0 - y * y))
        phi = m * golden_angle
        d = [rr * math.cos(phi), y, rr * math.sin(phi)]
        pos = (
            center[0] + d[0] * bond_len,
            center[1] + d[1] * bond_len,
            center[2] + d[2] * bond_len,
        )
        score = min(math.dist(pos, p) for p in all_pts) if all_pts else bond_len
        if score > best_score:
            best = d
            best_score = score
    return best


def cap_cluster(
    input_path: str | Path,
    output_path: str | Path,
    metals: Iterable[str],
    bond_cutoff: float = 2.90,
    target_metal_cn: int = 4,
    target_nonmetal_cn: int = 4,
    skip_top_metals: bool = True,
    top_tol: float = 0.30,
    h_lengths: dict[str, float] | None = None,
    charge: int = 0,
    enforce_even_electrons: bool = True,
) -> CapResult:
    """Passivate undercoordinated cluster edge atoms with H, preserving original lines."""
    metal_set = {normalize_element(m) for m in metals}
    lengths = {**DEFAULT_H_LENGTHS, **(h_lengths or {})}
    comment, orig_lines, atoms = read_xyz(input_path)

    def heavy_neighbors(idx: int) -> list[int]:
        pos_i = atoms[idx][1]
        out: list[int] = []
        for j, (el_j, pos_j) in enumerate(atoms):
            if j == idx or el_j == "H":
                continue
            if math.dist(pos_i, pos_j) < bond_cutoff:
                out.append(j)
        return out

    metal_zs = [pos[2] for el, pos in atoms if el in metal_set]
    z_top = max(metal_zs) if metal_zs else 0.0

    new_h: list[Atom] = []
    h_owner: dict[int, int] = {}
    actions: list[str] = []

    for i, (el, pos_i) in enumerate(atoms):
        if el == "H":
            continue
        nb = heavy_neighbors(i)
        cn = len(nb)
        if el in metal_set:
            if skip_top_metals and pos_i[2] >= z_top - top_tol:
                actions.append(
                    f"SKIP {el} #{i + 1} (top-layer metal z={pos_i[2]:.2f} A, CN={cn})"
                )
                continue
            target = target_metal_cn
        else:
            target = target_nonmetal_cn
        need = target - cn
        if need <= 0:
            continue
        vecs = [_vnorm(_vsub(atoms[j][1], pos_i)) for j in nb]
        dirs = tetra_dirs(vecs)[:need]
        blen = lengths.get(el, 1.50)
        for dvec in dirs:
            h_pos = (
                pos_i[0] + dvec[0] * blen,
                pos_i[1] + dvec[1] * blen,
                pos_i[2] + dvec[2] * blen,
            )
            new_h.append(("H", h_pos))
        h_owner[i] = h_owner.get(i, 0) + len(dirs)
        actions.append(f"CAP  {el} #{i + 1} CN {cn}->{cn + len(dirs)} (+{len(dirs)} H)")

    parity_fixed = False
    base_elements = [el for el, _ in atoms]
    n_elec = count_electrons(base_elements + ["H"] * len(new_h), charge=charge)

    if enforce_even_electrons and n_elec % 2 == 1:
        cands: list[tuple[bool, int, int]] = []
        for i, (el, pos_i) in enumerate(atoms):
            if el == "H":
                continue
            if el in metal_set and skip_top_metals and pos_i[2] >= z_top - top_tol:
                continue
            total_cn = len(heavy_neighbors(i)) + h_owner.get(i, 0)
            cands.append((el in metal_set, total_cn, i))
        cands.sort()
        if not cands:
            raise ValueError(
                "Total electron count is odd and no eligible non-top heavy atom exists for parity H."
            )
        all_pts = [pos for _, pos in atoms] + [pos for _, pos in new_h]
        chosen_idx = cands[0][2]
        chosen_clearance = -1.0
        for _, _, idx in cands[:8]:
            el, pos_i = atoms[idx]
            blen = lengths.get(el, 1.34)
            dvec = best_gap_dir(pos_i, all_pts, blen)
            cand_pos = (
                pos_i[0] + dvec[0] * blen,
                pos_i[1] + dvec[1] * blen,
                pos_i[2] + dvec[2] * blen,
            )
            clearance = min(math.dist(cand_pos, p) for p in all_pts)
            if clearance >= 0.90:
                chosen_idx = idx
                chosen_clearance = clearance
                new_h.append(("H", cand_pos))
                parity_fixed = True
                actions.append(
                    f"PARITY +1 H on {el} #{idx + 1} (clearance {clearance:.2f} A)"
                )
                break
        if not parity_fixed:
            el, pos_i = atoms[chosen_idx]
            blen = lengths.get(el, 1.34)
            dvec = best_gap_dir(pos_i, all_pts, blen)
            cand_pos = (
                pos_i[0] + dvec[0] * blen,
                pos_i[1] + dvec[1] * blen,
                pos_i[2] + dvec[2] * blen,
            )
            chosen_clearance = min(math.dist(cand_pos, p) for p in all_pts)
            new_h.append(("H", cand_pos))
            parity_fixed = True
            actions.append(
                f"PARITY +1 H on {el} #{chosen_idx + 1} (tight clearance {chosen_clearance:.2f} A)"
            )

    n_elec = count_electrons(base_elements + ["H"] * len(new_h), charge=charge)
    if enforce_even_electrons and n_elec % 2 == 1:
        raise ValueError(
            f"Electron count remains odd ({n_elec}) after parity fix; refusing to write {output_path}."
        )

    out_p = Path(output_path)
    out_p.parent.mkdir(parents=True, exist_ok=True)
    with out_p.open("w", encoding="utf-8", newline="\n") as fh:
        fh.write(f"{len(atoms) + len(new_h)}\n{comment} + H saturation (orca-cluster-kit)\n")
        for ln in orig_lines:
            fh.write(ln + "\n")
        for el, (x, y, z) in new_h:
            fh.write(f"{el:2s} {x:14.6f} {y:14.6f} {z:14.6f}\n")

    # Readback verification & steric clash check
    _, _, chk_atoms = read_xyz(out_p)
    readback_e = sum(DEF2_ECP_ELECTRONS[el] for el, _ in chk_atoms) - charge
    if enforce_even_electrons and readback_e % 2 == 1:
        raise ValueError(f"Post-write readback failed even-electron check ({readback_e}).")

    warnings: list[str] = []
    for i, (el_i, pos_i) in enumerate(chk_atoms):
        if el_i != "H":
            continue
        for j, (el_j, pos_j) in enumerate(chk_atoms):
            if i == j:
                continue
            d = math.dist(pos_i, pos_j)
            limit = 0.70 if el_j == "H" else 0.90
            if d < limit:
                warnings.append(f"Close contact: H[{i}] - {el_j}[{j}] = {d:.2f} A (< {limit:.2f} A)")

    return CapResult(
        output_path=out_p,
        original_atoms=len(atoms),
        added_hydrogens=len(new_h),
        total_electrons=readback_e,
        parity_fixed=parity_fixed,
        warnings=warnings,
        actions=actions,
    )
