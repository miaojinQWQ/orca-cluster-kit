from __future__ import annotations

import math
from pathlib import Path

from orca_cluster_kit.cap_hydrogen import cap_cluster, tetra_dirs
from orca_cluster_kit.io_utils import read_xyz


def test_tetra_dirs_counts_and_unit_norms() -> None:
    for k, vecs in [
        (0, []),
        (1, [[0.0, 0.0, 1.0]]),
        (2, [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0]]),
        (2, [[1.0, 0.0, 0.0], [-1.0, 0.0, 0.0]]),  # collinear fallback
        (3, [[1.0, 0.0, 0.0], [-0.5, 0.8660254, 0.0], [-0.5, -0.8660254, 0.0]]),
    ]:
        dirs = tetra_dirs(vecs)
        expected = 1 if k == 0 else (4 - k)
        assert len(dirs) >= expected
        for d in dirs[:expected]:
            assert math.isclose(math.sqrt(sum(x * x for x in d)), 1.0, rel_tol=1e-6)


def test_cap_cluster_even_electrons_and_verbatim_lines(tmp_path: Path) -> None:
    inp = tmp_path / "cluster.xyz"
    orig_lines = [
        "Zn   0.000000   0.000000   0.000000",
        "S    1.950000   0.000000  -1.200000",
        "S   -1.950000   0.000000  -1.200000",
    ]
    inp.write_text("3\ntoy cluster\n" + "\n".join(orig_lines) + "\n", encoding="utf-8")
    out = tmp_path / "cluster_H.xyz"

    res = cap_cluster(inp, out, metals=["Zn"], bond_cutoff=2.90, skip_top_metals=True)
    assert res.total_electrons % 2 == 0
    assert res.added_hydrogens == 6  # two S atoms each CN 1 -> 4
    assert res.warnings == []

    written = out.read_text(encoding="utf-8").splitlines()
    assert written[2:5] == orig_lines
    _, _, atoms = read_xyz(out)
    assert len(atoms) == 9


def test_cap_cluster_parity_fix_on_odd_electron_cluster(tmp_path: Path) -> None:
    inp = tmp_path / "odd.xyz"
    # N(7) + C(6) = 13 electrons; capping C(CN1->+3H) and N(CN1->+3H) gives 13+6=19 (odd) -> parity fix adds 1 H -> 20 (even)
    inp.write_text(
        "2\nodd test\n"
        "C   0.000000   0.000000   0.000000\n"
        "N   1.450000   0.000000   0.000000\n",
        encoding="utf-8",
    )
    out = tmp_path / "odd_H.xyz"
    res = cap_cluster(inp, out, metals=[], bond_cutoff=2.0, target_nonmetal_cn=4)
    assert res.parity_fixed is True
    assert res.total_electrons % 2 == 0
