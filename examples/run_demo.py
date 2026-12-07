"""Self-contained synthetic demo exercising all 7 ``orca-cluster-kit`` subcommands."""

from __future__ import annotations

import tempfile
from pathlib import Path

from orca_cluster_kit.cap_hydrogen import cap_cluster
from orca_cluster_kit.cube_tools import inspect_cube
from orca_cluster_kit.geometry_audit import audit_bonds, audit_hydrogens
from orca_cluster_kit.hirshfeld import compute_charge_transfer
from orca_cluster_kit.io_utils import read_xyz
from orca_cluster_kit.opt_monitor import format_status_table, probe_orca_output
from orca_cluster_kit.pdos_tools import integrate_band_center, parse_molden_homo_lumo
from orca_cluster_kit.traj_restart import generate_restart


def main() -> None:
    with tempfile.TemporaryDirectory() as tmp:
        root = Path(tmp)

        # 1. Toy tetrahedral Zn-S fragment (1 Zn + 2 S) -> cap with H
        raw_xyz = root / "toy_cluster.xyz"
        raw_xyz.write_text(
            "3\nsynthetic ZnS2 fragment\n"
            "Zn   0.000000   0.000000   0.000000\n"
            "S    1.950000   0.000000  -1.200000\n"
            "S   -1.950000   0.000000  -1.200000\n",
            encoding="utf-8",
            newline="\n",
        )
        capped_xyz = root / "toy_cluster_H.xyz"
        cap_res = cap_cluster(raw_xyz, capped_xyz, metals=["Zn"], bond_cutoff=2.90)
        print(f"[1] cap-h: added {cap_res.added_hydrogens} H, total e- = {cap_res.total_electrons}")

        # 2. Audit capped geometry
        _, _, atoms = read_xyz(capped_xyz)
        h_res = audit_hydrogens(atoms)
        b_res = audit_bonds(atoms, metals=["Zn"], ligands=["S"], cutoff=2.90)
        print(f"[2] audit-geom: clean={h_res.is_clean}, metals_checked={len(b_res.per_metal)}")

        # 3. Monitor synthetic ORCA log
        out_log = root / "toy_job.out"
        out_log.write_text(
            "GEOMETRY OPTIMIZATION CYCLE   1\n"
            "FINAL SINGLE POINT ENERGY     -123.45678901\n"
            "                         Energy change         -0.00000010    0.00000500    YES\n"
            "                         RMS gradient           0.00005000    0.00010000    YES\n"
            "                         MAX gradient           0.00010000    0.00030000    YES\n"
            "                         RMS step               0.00050000    0.00200000    YES\n"
            "                         MAX step               0.00100000    0.00400000    YES\n"
            "THE OPTIMIZATION HAS CONVERGED\n"
            "ORCA TERMINATED NORMALLY\n",
            encoding="utf-8",
            newline="\n",
        )
        print("[3] monitor:\n" + format_status_table([probe_orca_output(out_log)]))

        # 4. Restart from synthetic 2-frame trajectory
        trj_xyz = root / "toy_trj.xyz"
        fr_body = "\n".join(capped_xyz.read_text(encoding="utf-8").splitlines()[2:])
        trj_xyz.write_text(
            f"{cap_res.original_atoms + cap_res.added_hydrogens}\nCoordinates from ORCA-job toy E -123.400000\n{fr_body}\n"
            f"{cap_res.original_atoms + cap_res.added_hydrogens}\nCoordinates from ORCA-job toy E -123.456789\n{fr_body}\n",
            encoding="utf-8",
            newline="\n",
        )
        rst = generate_restart(
            trj_xyz, root / "toy_restart.inp", recipe="small-gap", frozen_elements=["Zn", "S"]
        )
        print(f"[4] restart: frame={rst.selected_frame}, frozen={rst.frozen_count}, file={rst.inp_path.name}")

        # 5. Hirshfeld charge transfer
        c_out = root / "complex.out"
        r_out = root / "ref.out"
        c_out.write_text("HIRSHFELD ANALYSIS\n  0 Zn  0.4200  0.0000\n  1 Cl -0.4200  0.0000\n", encoding="utf-8")
        r_out.write_text("HIRSHFELD ANALYSIS\n  0 Cl  0.0000  0.0000\n", encoding="utf-8")
        qc, qr, dq = compute_charge_transfer(c_out, r_out, elements=["Cl"])
        print(f"[5] hirshfeld: q_complex={qc:+.3f}, q_ref={qr:+.3f}, delta_q={dq:+.3f} e")

        # 6. Cube check
        cub = root / "toy_cdd.cube"
        cub.write_text(
            "Toy CDD cube\nGenerated for demo\n"
            "    1    0.000000    0.000000    0.000000\n"
            "    2    0.500000    0.000000    0.000000\n"
            "    2    0.000000    0.500000    0.000000\n"
            "    2    0.000000    0.000000    0.500000\n"
            "    1    1.000000    0.000000    0.000000    0.000000\n"
            "  0.0020 -0.0020  0.0010 -0.0010\n"
            "  0.0010 -0.0010  0.0020 -0.0020\n",
            encoding="utf-8",
            newline="\n",
        )
        cs = inspect_cube(cub)
        print(f"[6] cube-check: grid={cs.grid}, net_integral={cs.net_integral:+.4f} e, total_density={cs.likely_total_density}")

        # 7. Molden E_F + PDOS band center
        mol = root / "toy.molden.input"
        mol.write_text(
            "[Molden Format]\n[MO]\n"
            "Ene= -0.2000\nOccup= 2.0\n"
            "Ene= -0.1000\nOccup= 0.0\n",
            encoding="utf-8",
            newline="\n",
        )
        lvl = parse_molden_homo_lumo(mol)
        dos = root / "toy_pdos.txt"
        dos.write_text(
            "# E(eV) TDOS OPDOS PDOS1\n"
            f"{lvl.ef_proxy_ev - 2.0:.4f} 1.0 0.0 0.5\n"
            f"{lvl.ef_proxy_ev - 1.0:.4f} 2.0 0.0 1.5\n"
            f"{lvl.ef_proxy_ev + 0.0:.4f} 1.0 0.0 0.5\n"
            f"{lvl.ef_proxy_ev + 1.0:.4f} 0.5 0.0 0.1\n",
            encoding="utf-8",
            newline="\n",
        )
        bc = integrate_band_center(dos, column=3, ef_ev=lvl.ef_proxy_ev, emin=-3.0, emax=3.0)
        print(f"[7] pdos-center: gap={lvl.gap_ev:.3f} eV, band_center={bc:+.4f} eV")


if __name__ == "__main__":
    main()
