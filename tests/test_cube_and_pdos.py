from __future__ import annotations

import math
from pathlib import Path

import pytest

from orca_cluster_kit.cube_tools import inspect_cube
from orca_cluster_kit.pdos_tools import integrate_band_center, parse_molden_homo_lumo


def test_inspect_cube_valid_and_total_density_flag(tmp_path: Path) -> None:
    cdd = tmp_path / "cdd.cube"
    cdd.write_text(
        "title1\ntitle2\n"
        "  1 0.0 0.0 0.0\n"
        "  2 0.5 0.0 0.0\n"
        "  2 0.0 0.5 0.0\n"
        "  2 0.0 0.0 0.5\n"
        "  1 1.0 0.0 0.0 0.0\n"
        "0.01 -0.01 0.02 -0.02 0.01 -0.01 0.02 -0.02\n",
        encoding="utf-8",
    )
    s = inspect_cube(cdd)
    assert s.grid == (2, 2, 2)
    assert math.isclose(s.voxel_volume_bohr3, 0.125)
    assert math.isclose(s.net_integral, 0.0, abs_tol=1e-9)
    assert s.likely_total_density is False

    bad = tmp_path / "bad.cube"
    bad.write_text(cdd.read_text(encoding="utf-8") + "0.5\n", encoding="utf-8")
    with pytest.raises(ValueError, match="Voxel count mismatch"):
        inspect_cube(bad)


def test_molden_and_pdos_band_center(tmp_path: Path) -> None:
    mol = tmp_path / "sys.molden.input"
    mol.write_text(
        "[Molden Format]\n[MO]\n"
        "Ene= -0.2000\nOccup= 2.0\n"
        "Ene= -0.1000\nOccup= 0.0\n",
        encoding="utf-8",
    )
    lvl = parse_molden_homo_lumo(mol)
    assert math.isclose(lvl.gap_ev, 0.1 * 27.211386245988, rel_tol=1e-6)

    dos = tmp_path / "pdos.txt"
    # Symmetric around E_F - 1.0 eV -> band center should equal -1.0 eV
    dos.write_text(
        f"{lvl.ef_proxy_ev - 2.0:.6f} 1.0 0.0 1.0\n"
        f"{lvl.ef_proxy_ev - 1.0:.6f} 2.0 0.0 2.0\n"
        f"{lvl.ef_proxy_ev + 0.0:.6f} 1.0 0.0 1.0\n",
        encoding="utf-8",
    )
    bc = integrate_band_center(dos, column=3, ef_ev=lvl.ef_proxy_ev, emin=-3.0, emax=3.0)
    assert math.isclose(bc, -1.0, abs_tol=1e-5)
