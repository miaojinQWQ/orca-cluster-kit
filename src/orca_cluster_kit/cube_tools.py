"""Gaussian cube validator and electron-density integral diagnostics."""

from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path

BOHR_TO_ANGSTROM = 0.529177249


@dataclass(frozen=True)
class CubeSummary:
    """Diagnostic statistics for a Gaussian ``.cube`` volumetric grid."""

    path: Path
    natoms: int
    grid: tuple[int, int, int]
    voxel_volume_bohr3: float
    min_val: float
    max_val: float
    abs_max: float
    pos_integral: float
    neg_integral: float
    net_integral: float
    likely_total_density: bool


def _det3(a: list[float], b: list[float], c: list[float]) -> float:
    return (
        a[0] * (b[1] * c[2] - b[2] * c[1])
        - a[1] * (b[0] * c[2] - b[2] * c[0])
        + a[2] * (b[0] * c[1] - b[1] * c[0])
    )


def inspect_cube(path: str | Path, total_density_threshold: float = 10.0) -> CubeSummary:
    """Parse a Gaussian ``.cube`` file, validate voxel count, and compute integrals."""
    p = Path(path)
    lines = p.read_text(encoding="utf-8", errors="ignore").splitlines()
    if len(lines) < 7:
        raise ValueError(f"Cube file {p} is too short.")

    header_parts = lines[2].split()
    natoms_raw = int(header_parts[0])
    natoms = abs(natoms_raw)

    axes: list[tuple[int, list[float]]] = []
    for k in range(3):
        parts = lines[3 + k].split()
        nk = int(parts[0])
        vec = [float(parts[1]), float(parts[2]), float(parts[3])]
        if nk < 0:
            # Negative count denotes Angstrom units in cube spec; convert to Bohr.
            nk = abs(nk)
            vec = [v / BOHR_TO_ANGSTROM for v in vec]
        axes.append((nk, vec))

    nx, vx = axes[0]
    ny, vy = axes[1]
    nz, vz = axes[2]
    expected = nx * ny * nz
    voxel_vol = abs(_det3(vx, vy, vz))

    data_start = 6 + natoms
    values: list[float] = []
    for ln in lines[data_start:]:
        if ln.strip():
            values.extend(float(tok) for tok in ln.split())

    if len(values) != expected:
        raise ValueError(
            f"Voxel count mismatch in {p}: expected {nx}x{ny}x{nz}={expected}, got {len(values)}."
        )

    min_v = min(values)
    max_v = max(values)
    abs_max = max(abs(min_v), abs(max_v))
    pos_sum = sum(v for v in values if v > 0.0)
    neg_sum = sum(v for v in values if v < 0.0)

    return CubeSummary(
        path=p,
        natoms=natoms,
        grid=(nx, ny, nz),
        voxel_volume_bohr3=voxel_vol,
        min_val=min_v,
        max_val=max_v,
        abs_max=abs_max,
        pos_integral=pos_sum * voxel_vol,
        neg_integral=neg_sum * voxel_vol,
        net_integral=(pos_sum + neg_sum) * voxel_vol,
        likely_total_density=abs_max > total_density_threshold,
    )
