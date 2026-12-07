from __future__ import annotations

import json
import os
import time
from pathlib import Path

from orca_cluster_kit.opt_monitor import (
    format_status_csv,
    format_status_json,
    probe_orca_output,
)


def test_probe_orca_output_states_and_final_energy(tmp_path: Path) -> None:
    missing = probe_orca_output(tmp_path / "missing_job")
    assert missing.status == "[WAIT]"

    ok_out = tmp_path / "ok_job.out"
    ok_out.write_text(
        "TOTAL SCF ENERGY  -999.000000\n"
        "GEOMETRY OPTIMIZATION CYCLE   1\n"
        "FINAL SINGLE POINT ENERGY     -100.12345678\n"
        "GEOMETRY OPTIMIZATION CYCLE   2\n"
        "FINAL SINGLE POINT ENERGY     -100.23456789\n"
        "                         Energy change         -0.00000050    0.00000500    YES\n"
        "                         RMS gradient           0.00005000    0.00010000    YES\n"
        "                         MAX gradient           0.00010000    0.00030000    YES\n"
        "                         RMS step               0.00050000    0.00200000    YES\n"
        "                         MAX step               0.00100000    0.00400000    YES\n"
        "THE OPTIMIZATION HAS CONVERGED\n"
        "ORCA TERMINATED NORMALLY\n",
        encoding="utf-8",
    )
    st_ok = probe_orca_output(ok_out)
    assert st_ok.status == "[OK]"
    assert st_ok.cycle == 2
    assert abs(st_ok.latest_energy - (-100.23456789)) < 1e-8
    assert st_ok.n_energies == 2

    err_out = tmp_path / "err_job.out"
    err_out.write_text("ORCA finished by error termination in SCF", encoding="utf-8")
    assert probe_orca_output(err_out).status == "[ERR]"

    stale_out = tmp_path / "stale_job.out"
    stale_out.write_text("GEOMETRY OPTIMIZATION CYCLE   1\n", encoding="utf-8")
    old = time.time() - 3600
    os.utime(stale_out, (old, old))
    assert probe_orca_output(stale_out, stale_minutes=15.0).status == "[DEAD]"

    parsed_json = json.loads(format_status_json([st_ok]))
    assert parsed_json[0]["status"] == "[OK]"
    csv_txt = format_status_csv([st_ok])
    assert "ok_job,[OK],True,2,-100.2345678900" in csv_txt
