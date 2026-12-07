"""PDOS band-center integration and Molden HOMO/LUMO extraction."""

from __future__ import annotations

import re
from dataclasses import dataclass
from pathlib import Path

HARTREE_TO_EV = 27.211386245988

_RE_ENE = re.compile(r"Ene=\s*([-\d.Ee+]+)")
_RE_OCC = re.compile(r"Occup=\s*([-\d.Ee+]+)")


@dataclass(frozen=True)
class ElectronicLevels:
    """Frontier orbital energies (eV) extracted from an ORCA Molden file."""

    homo_ev: float
    lumo_ev: float | None
    gap_ev: float | None
    ef_proxy_ev: float


def parse_molden_homo_lumo(molden_path: str | Path) -> ElectronicLevels:
    """Parse ``[MO]`` orbital energies and occupations from a Molden input file."""
    p = Path(molden_path)
    lines = p.read_text(encoding="utf-8", errors="ignore").splitlines()
    in_mo = False
    energies_ha: list[float] = []
    occs: list[float] = []

    for ln in lines:
        s = ln.strip()
        if s.startswith("["):
            in_mo = s.upper() == "[MO]"
            continue
        if not in_mo:
            continue
        m_e = _RE_ENE.match(s)
        if m_e:
            energies_ha.append(float(m_e.group(1)))
            continue
        m_o = _RE_OCC.match(s)
        if m_o:
            occs.append(float(m_o.group(1)))

    if not energies_ha or len(energies_ha) != len(occs):
        raise ValueError(f"Could not parse matched Ene=/Occup= pairs in [MO] of {p}.")

    occ_ev = [e * HARTREE_TO_EV for e, o in zip(energies_ha, occs) if o > 0.5]
    unocc_ev = [e * HARTREE_TO_EV for e, o in zip(energies_ha, occs) if o <= 0.5]
    if not occ_ev:
        raise ValueError(f"No occupied orbitals found in {p}.")

    homo = max(occ_ev)
    lumo = min(unocc_ev) if unocc_ev else None
    gap = (lumo - homo) if lumo is not None else None
    ef_proxy = 0.5 * (homo + lumo) if lumo is not None else homo
    return ElectronicLevels(homo_ev=homo, lumo_ev=lumo, gap_ev=gap, ef_proxy_ev=ef_proxy)


def _trapz(xs: list[float], ys: list[float]) -> float:
    if len(xs) < 2:
        return 0.0
    total = 0.0
    for i in range(len(xs) - 1):
        total += 0.5 * (ys[i] + ys[i + 1]) * (xs[i + 1] - xs[i])
    return total


def integrate_band_center(
    dos_path: str | Path,
    column: int = 3,
    ef_ev: float = 0.0,
    emin: float | None = None,
    emax: float | None = None,
    occupied_only: bool = False,
    align_ef: bool = True,
) -> float:
    """Compute trapezoidal PDOS band center ``int(E * rho(E) dE) / int(rho(E) dE)``."""
    p = Path(dos_path)
    energies: list[float] = []
    weights: list[float] = []

    for ln in p.read_text(encoding="utf-8", errors="ignore").splitlines():
        s = ln.strip()
        if not s or s.startswith("#"):
            continue
        parts = s.split()
        if len(parts) <= column:
            continue
        e_raw = float(parts[0])
        e_rel = (e_raw - ef_ev) if align_ef else e_raw
        if occupied_only and e_rel > 0.0:
            continue
        if emin is not None and e_rel < emin:
            continue
        if emax is not None and e_rel > emax:
            continue
        energies.append(e_rel)
        weights.append(float(parts[column]))

    if len(energies) < 2:
        raise ValueError(f"Insufficient PDOS points in selected window for {p}.")

    den = _trapz(energies, weights)
    if abs(den) < 1e-12:
        return float("nan")
    num = _trapz(energies, [e * w for e, w in zip(energies, weights)])
    return num / den
