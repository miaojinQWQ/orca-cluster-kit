"""Unified ``orca-kit`` CLI entry point."""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

from . import __version__
from .cap_hydrogen import cap_cluster
from .cube_tools import inspect_cube
from .geometry_audit import audit_bonds, audit_hydrogens, audit_trajectory_hydrogens
from .hirshfeld import compute_charge_transfer, parse_hirshfeld, summarize_fragment
from .io_utils import read_xyz
from .opt_monitor import (
    format_status_csv,
    format_status_json,
    format_status_table,
    probe_orca_output,
)
from .pdos_tools import integrate_band_center, parse_molden_homo_lumo
from .traj_restart import DEFAULT_METHOD, generate_restart


def _parse_int_list(raw: str | None) -> list[int] | None:
    if not raw:
        return None
    out: list[int] = []
    for part in raw.split(","):
        p = part.strip()
        if not p:
            continue
        if "-" in p:
            lo, hi = p.split("-", 1)
            out.extend(range(int(lo), int(hi) + 1))
        else:
            out.append(int(p))
    return out


def _cmd_cap_h(args: argparse.Namespace) -> int:
    res = cap_cluster(
        input_path=args.input,
        output_path=args.output,
        metals=args.metals,
        bond_cutoff=args.bond_cutoff,
        target_metal_cn=args.metal_cn,
        target_nonmetal_cn=args.nonmetal_cn,
        skip_top_metals=not args.cap_top_metals,
        top_tol=args.top_tol,
        charge=args.charge,
        enforce_even_electrons=not args.allow_odd,
    )
    for act in res.actions:
        print(act)
    print(
        f"Summary: orig={res.original_atoms}, added_H={res.added_hydrogens}, "
        f"total_e={res.total_electrons}, parity_fixed={res.parity_fixed} -> {res.output_path}"
    )
    for w in res.warnings:
        print(f"WARNING: {w}")
    return 0


def _cmd_audit_geom(args: argparse.Namespace) -> int:
    p = Path(args.input)
    if args.trajectory:
        anomalies = audit_trajectory_hydrogens(
            p, stretch_cutoff=args.stretch_cutoff, h2_cutoff=args.h2_cutoff
        )
        if not anomalies:
            print(f"Trajectory {p.name}: clean across all frames (no H detachment or H2 formation).")
            return 0
        print(f"Trajectory {p.name}: found {len(anomalies)} anomalous frame(s).")
        first_idx, first_res = anomalies[0]
        print(
            f"Earliest anomaly at frame {first_idx}: "
            f"stretched={len(first_res.stretched)}, detached={len(first_res.detached)}, "
            f"h2_pairs={len(first_res.h2_pairs)}"
        )
        return 1 if args.strict else 0

    _, _, atoms = read_xyz(p)
    h_res = audit_hydrogens(
        atoms, stretch_cutoff=args.stretch_cutoff, h2_cutoff=args.h2_cutoff
    )
    print(
        f"Hydrogen audit ({p.name}): {h_res.total_hydrogens} H atoms | "
        f"stretched={len(h_res.stretched)}, detached={len(h_res.detached)}, "
        f"H2_pairs={len(h_res.h2_pairs)}"
    )
    for idx, host, d in h_res.stretched + h_res.detached:
        print(f"  H[{idx}] -> {host}: {d:.3f} A")
    for i, j, d in h_res.h2_pairs:
        print(f"  H2 artifact: H[{i}] - H[{j}] = {d:.3f} A")

    if args.metals:
        ref = tuple(args.ref_range) if args.ref_range else None
        b_res = audit_bonds(
            atoms,
            metals=args.metals,
            ligands=args.ligands,
            cutoff=args.bond_cutoff,
            ref_range=ref,
        )
        if b_res.interior_bonds:
            avg = sum(b_res.interior_bonds) / len(b_res.interior_bonds)
            verdict = ""
            if b_res.interior_in_range is not None:
                verdict = " [IN RANGE]" if b_res.interior_in_range else " [OUT OF RANGE]"
            print(
                f"Interior M-L bonds (n={len(b_res.interior_bonds)}): "
                f"mean={avg:.3f} A, range={min(b_res.interior_bonds):.3f}..{max(b_res.interior_bonds):.3f} A{verdict}"
            )
    return 1 if (args.strict and not h_res.is_clean) else 0


def _cmd_monitor(args: argparse.Namespace) -> int:
    statuses = [probe_orca_output(target, stale_minutes=args.stale_minutes) for target in args.jobs]
    if args.json:
        print(format_status_json(statuses))
    elif args.csv:
        print(format_status_csv(statuses), end="")
    else:
        print(format_status_table(statuses))
    return 0


def _cmd_restart(args: argparse.Namespace) -> int:
    res = generate_restart(
        traj_path=args.traj,
        out_inp=args.out_inp,
        out_xyz=args.out_xyz,
        charge=args.charge,
        multiplicity=args.mult,
        frame_no=args.frame,
        jump_threshold=args.jump_threshold,
        opt_h_only=args.opt_h_only,
        frozen_elements=args.freeze_elements,
        trust=args.trust,
        recipe=args.recipe,
        lshift=args.lshift,
        strong_damp=args.strong_damp,
        moread_gbw=args.moread,
        nprocs=args.nprocs,
        maxcore=args.maxcore,
        method=args.method,
    )
    e_str = f"{res.selected_energy:.10f} Eh" if res.selected_energy is not None else "N/A"
    print(
        f"Generated {res.inp_path} & {res.xyz_path} | "
        f"frame {res.selected_frame}/{res.total_frames} (E={e_str}), "
        f"electrons={res.n_electrons}, frozen={res.frozen_count}"
    )
    if res.energy_jump_frames:
        print(f"WARNING: sharp energy drops (> {args.jump_threshold} Eh) at frame(s): {res.energy_jump_frames}")
    return 0


def _cmd_hirshfeld(args: argparse.Namespace) -> int:
    indices = _parse_int_list(args.indices)
    if args.ref:
        q_c, q_r, dq = compute_charge_transfer(
            args.complex_out, args.ref, elements=args.elements, indices=indices
        )
        print(f"q_complex={q_c:+.4f} e | q_ref={q_r:+.4f} e | delta_q={dq:+.4f} e")
    else:
        atoms = parse_hirshfeld(args.complex_out)
        q_c = summarize_fragment(atoms, elements=args.elements, indices=indices)
        print(f"q_fragment={q_c:+.4f} e ({len(atoms)} total atoms parsed)")
    return 0


def _cmd_cube_check(args: argparse.Namespace) -> int:
    s = inspect_cube(args.cube, total_density_threshold=args.threshold)
    print(
        f"Cube {s.path.name}: grid={s.grid[0]}x{s.grid[1]}x{s.grid[2]}, "
        f"natoms={s.natoms}, dV={s.voxel_volume_bohr3:.5f} bohr^3"
    )
    print(
        f"Values: min={s.min_val:.6f}, max={s.max_val:.6f}, abs_max={s.abs_max:.6f} | "
        f"pos_int={s.pos_integral:+.4f}, neg_int={s.neg_integral:+.4f}, net={s.net_integral:+.4f} e"
    )
    if s.likely_total_density:
        print("WARNING: abs_max exceeds threshold; this looks like total electron density rather than CDD.")
        return 1 if args.strict else 0
    return 0


def _cmd_pdos_center(args: argparse.Namespace) -> int:
    ef = args.ef
    if args.molden:
        lvl = parse_molden_homo_lumo(args.molden)
        ef = lvl.ef_proxy_ev
        gap_s = f"{lvl.gap_ev:.3f} eV" if lvl.gap_ev is not None else "N/A"
        lumo_s = f"{lvl.lumo_ev:.3f} eV" if lvl.lumo_ev is not None else "N/A"
        print(f"Molden levels: HOMO={lvl.homo_ev:.3f} eV, LUMO={lumo_s}, gap={gap_s}, E_F_proxy={ef:.3f} eV")

    center = integrate_band_center(
        dos_path=args.dos,
        column=args.col,
        ef_ev=ef,
        emin=args.emin,
        emax=args.emax,
        occupied_only=args.occ_only,
        align_ef=not args.no_align,
    )
    print(f"Band center (col={args.col}): {center:+.4f} eV")
    return 0


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        prog="orca-kit",
        description="Practical CLI toolkit for ORCA 6 finite-cluster DFT workflows.",
    )
    parser.add_argument("--version", action="version", version=f"%(prog)s {__version__}")
    sub = parser.add_subparsers(dest="command", required=True)

    # cap-h
    p_cap = sub.add_parser("cap-h", help="Tetrahedral H-capping with hard even-electron enforcement.")
    p_cap.add_argument("input", help="Input uncapped cluster XYZ file.")
    p_cap.add_argument("-o", "--output", required=True, help="Output H-capped XYZ file.")
    p_cap.add_argument("--metals", nargs="+", required=True, help="Metal element symbols (e.g. Cd Zn).")
    p_cap.add_argument("--bond-cutoff", type=float, default=2.90, help="Heavy-atom bond cutoff (A).")
    p_cap.add_argument("--metal-cn", type=int, default=4, help="Target coordination number for non-top metals.")
    p_cap.add_argument("--nonmetal-cn", type=int, default=4, help="Target coordination number for nonmetals.")
    p_cap.add_argument("--cap-top-metals", action="store_true", help="Also cap top-layer metal atoms.")
    p_cap.add_argument("--top-tol", type=float, default=0.30, help="z tolerance (A) for top-layer metals.")
    p_cap.add_argument("--charge", type=int, default=0, help="Cluster charge for electron parity check.")
    p_cap.add_argument("--allow-odd", action="store_true", help="Allow odd electron count without parity fix.")
    p_cap.set_defaults(func=_cmd_cap_h)

    # audit-geom
    p_aud = sub.add_parser("audit-geom", help="Check M-L bond lengths, H detachment, and H2 artifacts.")
    p_aud.add_argument("input", help="XYZ file (or _trj.xyz when --trajectory is set).")
    p_aud.add_argument("--trajectory", action="store_true", help="Scan all frames of a trajectory XYZ.")
    p_aud.add_argument("--metals", nargs="+", default=[], help="Optional metal symbols for bond stats.")
    p_aud.add_argument("--ligands", nargs="+", default=["S"], help="Ligand symbols for bond stats.")
    p_aud.add_argument("--bond-cutoff", type=float, default=3.0, help="M-L bond cutoff (A).")
    p_aud.add_argument("--ref-range", nargs=2, type=float, metavar=("LO", "HI"), help="Reference M-L range (A).")
    p_aud.add_argument("--stretch-cutoff", type=float, default=2.20, help="X-H detachment threshold (A).")
    p_aud.add_argument("--h2-cutoff", type=float, default=1.00, help="H-H artifact threshold (A).")
    p_aud.add_argument("--strict", action="store_true", help="Exit with code 1 if any H/H2 anomaly is found.")
    p_aud.set_defaults(func=_cmd_audit_geom)

    # monitor
    p_mon = sub.add_parser("monitor", help="Inspect ORCA .out logs (FINAL SINGLE POINT ENERGY & status).")
    p_mon.add_argument("jobs", nargs="+", help="ORCA job stems or .out file paths.")
    p_mon.add_argument("--stale-minutes", type=float, default=15.0, help="Stale threshold for [DEAD] status.")
    p_mon.add_argument("--json", action="store_true", help="Output JSON.")
    p_mon.add_argument("--csv", action="store_true", help="Output CSV.")
    p_mon.set_defaults(func=_cmd_monitor)

    # restart
    p_rst = sub.add_parser("restart", help="Generate ORCA restart .inp from a trajectory or XYZ.")
    p_rst.add_argument("traj", help="Input _trj.xyz or .xyz file.")
    p_rst.add_argument("-o", "--out-inp", required=True, help="Output ORCA .inp file.")
    p_rst.add_argument("--out-xyz", help="Optional extracted frame .xyz path.")
    p_rst.add_argument("--charge", type=int, default=0, help="Total system charge.")
    p_rst.add_argument("--mult", type=int, default=1, help="Spin multiplicity.")
    p_rst.add_argument("--frame", type=int, help="Explicit 1-based frame index (default: lowest energy).")
    p_rst.add_argument("--jump-threshold", type=float, default=0.30, help="Energy drop alert threshold (Eh).")
    p_rst.add_argument("--opt-h-only", action="store_true", help="Set optimizehydrogens true in %geom.")
    p_rst.add_argument("--freeze-elements", nargs="+", default=[], help="Freeze heavy elements via Constraints.")
    p_rst.add_argument("--trust", type=float, default=0.10, help="Initial geometry trust radius.")
    p_rst.add_argument("--recipe", choices=["standard", "small-gap"], default="standard", help="SCF recipe.")
    p_rst.add_argument("--lshift", type=float, help="Optional SCF LShift value (Eh).")
    p_rst.add_argument("--strong-damp", action="store_true", help="Enable DampFac 0.5 in standard recipe.")
    p_rst.add_argument("--moread", help="Optional .gbw path for MORead orbital restart.")
    p_rst.add_argument("--nprocs", type=int, default=12, help="ORCA %pal nprocs.")
    p_rst.add_argument("--maxcore", type=int, default=1600, help="ORCA %maxcore (MB).")
    p_rst.add_argument("--method", default=DEFAULT_METHOD, help="ORCA keyword line (without '!').")
    p_rst.set_defaults(func=_cmd_restart)

    # hirshfeld
    p_hir = sub.add_parser("hirshfeld", help="Parse ORCA native Hirshfeld charges and delta-q.")
    p_hir.add_argument("complex_out", help="Complex ORCA .out file.")
    p_hir.add_argument("--ref", help="Optional reference fragment ORCA .out file for delta-q.")
    p_hir.add_argument("--elements", nargs="+", help="Filter fragment by element symbols.")
    p_hir.add_argument("--indices", help="Filter by 0-based ORCA atom indices (e.g. '0-3,7').")
    p_hir.set_defaults(func=_cmd_hirshfeld)

    # cube-check
    p_cub = sub.add_parser("cube-check", help="Validate Gaussian .cube grid and integrate density.")
    p_cub.add_argument("cube", help="Input .cube/.cub file.")
    p_cub.add_argument("--threshold", type=float, default=10.0, help="Abs-max warning threshold for CDD.")
    p_cub.add_argument("--strict", action="store_true", help="Exit with code 1 if warning triggers.")
    p_cub.set_defaults(func=_cmd_cube_check)

    # pdos-center
    p_pdo = sub.add_parser("pdos-center", help="Compute PDOS band centers with optional Molden E_F alignment.")
    p_pdo.add_argument("dos", help="Multiwfn-style DOS/PDOS text file.")
    p_pdo.add_argument("--col", type=int, default=3, help="0-based PDOS column index (default: 3).")
    p_pdo.add_argument("--molden", help="Optional ORCA .molden.input for E_F=(HOMO+LUMO)/2 alignment.")
    p_pdo.add_argument("--ef", type=float, default=0.0, help="Manual Fermi energy (eV) if --molden is omitted.")
    p_pdo.add_argument("--emin", type=float, help="Lower integration bound (eV).")
    p_pdo.add_argument("--emax", type=float, help="Upper integration bound (eV).")
    p_pdo.add_argument("--occ-only", action="store_true", help="Integrate only occupied states (E <= E_F).")
    p_pdo.add_argument("--no-align", action="store_true", help="Do not subtract E_F from energy column.")
    p_pdo.set_defaults(func=_cmd_pdos_center)

    return parser


def main(argv: list[str] | None = None) -> int:
    parser = build_parser()
    args = parser.parse_args(argv)
    return int(args.func(args))


if __name__ == "__main__":
    sys.exit(main())
