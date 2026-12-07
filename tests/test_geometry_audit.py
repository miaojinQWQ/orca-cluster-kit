from __future__ import annotations

from pathlib import Path

from orca_cluster_kit.geometry_audit import (
    audit_bonds,
    audit_hydrogens,
    audit_trajectory_hydrogens,
)


def test_audit_bonds_interior_and_surface() -> None:
    atoms = [
        ("Cd", (0.0, 0.0, 0.0)),
        ("S", (2.52, 0.0, 0.0)),
        ("S", (-2.52, 0.0, 0.0)),
        ("S", (0.0, 2.52, 0.0)),
        ("S", (0.0, -2.52, 0.0)),
        ("Cd", (5.0, 0.0, 0.0)),
    ]
    res = audit_bonds(atoms, metals=["Cd"], ligands=["S"], cutoff=2.9, ref_range=(2.45, 2.60))
    assert len(res.interior_bonds) == 4
    assert len(res.surface_bonds) == 1
    assert res.interior_in_range is True


def test_audit_hydrogens_detects_h2_and_detachment(tmp_path: Path) -> None:
    clean_atoms = [
        ("S", (0.0, 0.0, 0.0)),
        ("H", (1.34, 0.0, 0.0)),
        ("H", (-1.34, 0.0, 0.0)),
    ]
    assert audit_hydrogens(clean_atoms).is_clean is True

    bad_atoms = [
        ("S", (0.0, 0.0, 0.0)),
        ("H", (3.00, 0.0, 0.0)),
        ("H", (3.74, 0.0, 0.0)),
    ]
    res = audit_hydrogens(bad_atoms)
    assert res.is_clean is False
    assert len(res.detached) == 2
    assert len(res.h2_pairs) == 1

    trj = tmp_path / "opt_trj.xyz"
    trj.write_text(
        "3\nf1\nS 0 0 0\nH 1.34 0 0\nH -1.34 0 0\n"
        "3\nf2\nS 0 0 0\nH 3.00 0 0\nH 3.74 0 0\n",
        encoding="utf-8",
    )
    anomalies = audit_trajectory_hydrogens(trj)
    assert len(anomalies) == 1
    assert anomalies[0][0] == 2
