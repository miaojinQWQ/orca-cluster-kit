from __future__ import annotations

from pathlib import Path

import pytest

from orca_cluster_kit.traj_restart import generate_restart


def _write_trj(path: Path) -> None:
    path.write_text(
        "2\nCoordinates from ORCA-job t E -100.000000\n"
        "H   0.000000   0.000000   0.000000\n"
        "H   0.740000   0.000000   0.000000\n"
        "2\nCoordinates from ORCA-job t E -100.100000\n"
        "H   0.000000   0.000000   0.000000\n"
        "H   0.750000   0.000000   0.000000\n"
        "2\nCoordinates from ORCA-job t E -100.600000\n"
        "H   0.000000   0.000000   0.000000\n"
        "H   1.500000   0.000000   0.000000\n",
        encoding="utf-8",
    )


def test_restart_detects_jump_and_honors_manual_frame(tmp_path: Path) -> None:
    trj = tmp_path / "h2_trj.xyz"
    _write_trj(trj)

    res_auto = generate_restart(trj, tmp_path / "r1.inp", recipe="small-gap")
    assert res_auto.selected_frame == 3
    assert res_auto.energy_jump_frames == [3]
    inp_txt = (tmp_path / "r1.inp").read_text(encoding="utf-8")
    assert "StrongSCF KDIIS SOSCF" in inp_txt
    assert "CNVDamp true" in inp_txt

    res_manual = generate_restart(trj, tmp_path / "r2.inp", frame_no=2, opt_h_only=True)
    assert res_manual.selected_frame == 2
    assert "optimizehydrogens true" in (tmp_path / "r2.inp").read_text(encoding="utf-8")


def test_restart_rejects_bad_parity_and_mutually_exclusive_flags(tmp_path: Path) -> None:
    trj = tmp_path / "h2_trj.xyz"
    _write_trj(trj)

    with pytest.raises(ValueError, match="mutually exclusive"):
        generate_restart(trj, tmp_path / "bad.inp", opt_h_only=True, frozen_elements=["H"])

    with pytest.raises(ValueError, match="parity mismatch"):
        generate_restart(trj, tmp_path / "bad2.inp", charge=-1, multiplicity=1)
