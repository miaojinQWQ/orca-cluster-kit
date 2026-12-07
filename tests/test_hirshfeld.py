from __future__ import annotations

from pathlib import Path

from orca_cluster_kit.hirshfeld import (
    compute_charge_transfer,
    parse_hirshfeld,
    summarize_fragment,
)


def test_hirshfeld_uses_last_block_and_computes_delta_q(tmp_path: Path) -> None:
    c_out = tmp_path / "complex.out"
    c_out.write_text(
        "HIRSHFELD ANALYSIS\n"
        "  0 Cd   0.9999   0.0000\n"
        "  1 I   -0.9999   0.0000\n\n"
        "HIRSHFELD ANALYSIS\n"
        "-----------------\n"
        "  ATOM   ELEMENT   CHARGE     SPIN\n"
        "    0    Cd        0.4100   0.0000\n"
        "    1    S        -0.1500   0.0000\n"
        "    2    I        -0.1300   0.0000\n"
        "    3    I        -0.1300   0.0000\n\n"
        "  TOTAL             0.0000   0.0000\n",
        encoding="utf-8",
    )
    r_out = tmp_path / "ref.out"
    r_out.write_text(
        "HIRSHFELD ANALYSIS\n"
        "    0    I         0.0000   0.0000\n"
        "    1    I         0.0000   0.0000\n",
        encoding="utf-8",
    )

    atoms = parse_hirshfeld(c_out)
    assert len(atoms) == 4
    assert abs(summarize_fragment(atoms, elements=["I"]) - (-0.26)) < 1e-6

    qc, qr, dq = compute_charge_transfer(c_out, r_out, elements=["I"])
    assert abs(qc - (-0.26)) < 1e-6
    assert abs(qr - 0.0) < 1e-6
    assert abs(dq - (-0.26)) < 1e-6
