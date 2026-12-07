from __future__ import annotations

from pathlib import Path

from orca_cluster_kit.cli import main


def test_cli_end_to_end(tmp_path: Path, capsys) -> None:
    xyz = tmp_path / "toy.xyz"
    xyz.write_text(
        "3\ntoy\n"
        "Zn 0.0 0.0 0.0\n"
        "S 1.95 0.0 -1.2\n"
        "S -1.95 0.0 -1.2\n",
        encoding="utf-8",
    )
    capped = tmp_path / "toy_H.xyz"
    assert main(["cap-h", str(xyz), "-o", str(capped), "--metals", "Zn"]) == 0
    assert main(["audit-geom", str(capped), "--metals", "Zn", "--strict"]) == 0

    out_log = tmp_path / "job.out"
    out_log.write_text(
        "FINAL SINGLE POINT ENERGY -50.123456\nORCA TERMINATED NORMALLY\n",
        encoding="utf-8",
    )
    assert main(["monitor", str(out_log), "--json"]) == 0
    captured = capsys.readouterr()
    assert "[OK]" in captured.out
