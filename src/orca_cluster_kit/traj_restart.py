"""ORCA trajectory-based restart input generator with parity & jump guards."""

from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path
from typing import Iterable

from .io_utils import (
    check_spin_parity,
    count_electrons,
    normalize_element,
    read_trajectory,
)

DEFAULT_METHOD = "wB97X-D3 ma-def2-SVP def2/J RIJCOSX TightSCF Opt"


@dataclass(frozen=True)
class RestartResult:
    """Result of generating a trajectory restart input."""

    inp_path: Path
    xyz_path: Path
    selected_frame: int
    selected_energy: float | None
    total_frames: int
    n_electrons: int
    energy_jump_frames: list[int]
    frozen_count: int


def generate_restart(
    traj_path: str | Path,
    out_inp: str | Path,
    out_xyz: str | Path | None = None,
    charge: int = 0,
    multiplicity: int = 1,
    frame_no: int | None = None,
    jump_threshold: float = 0.30,
    opt_h_only: bool = False,
    frozen_elements: Iterable[str] = (),
    trust: float | None = 0.10,
    recipe: str = "standard",
    lshift: float | None = None,
    strong_damp: bool = False,
    moread_gbw: str | None = None,
    nprocs: int = 12,
    maxcore: int = 1600,
    method: str = DEFAULT_METHOD,
    geom_maxiter: int = 300,
) -> RestartResult:
    """Pick a clean trajectory frame and write an ORCA restart ``.inp`` and ``.xyz``."""
    frozen_set = {normalize_element(e) for e in frozen_elements}
    if opt_h_only and frozen_set:
        raise ValueError("opt_h_only and frozen_elements are mutually exclusive.")
    if recipe not in ("standard", "small-gap"):
        raise ValueError(f"Unsupported SCF recipe: {recipe!r}. Expected 'standard' or 'small-gap'.")

    frames = read_trajectory(traj_path)
    base_elements = sorted(el for el, _ in frames[0].atoms)
    for fr in frames[1:]:
        if sorted(el for el, _ in fr.atoms) != base_elements:
            raise ValueError(
                f"Element composition mismatch in frame {fr.index} of {traj_path}."
            )

    jump_frames: list[int] = []
    prev_e: float | None = None
    auto_idx: int | None = None
    auto_e: float | None = None
    for idx0, fr in enumerate(frames):
        if fr.energy is not None:
            if prev_e is not None and (fr.energy - prev_e) < -abs(jump_threshold):
                jump_frames.append(fr.index)
            if auto_e is None or fr.energy < auto_e:
                auto_e = fr.energy
                auto_idx = idx0
            prev_e = fr.energy

    if frame_no is not None:
        if not (1 <= frame_no <= len(frames)):
            raise ValueError(f"frame_no={frame_no} out of range 1..{len(frames)}.")
        chosen_idx0 = frame_no - 1
    elif auto_idx is not None:
        chosen_idx0 = auto_idx
    else:
        chosen_idx0 = len(frames) - 1

    chosen = frames[chosen_idx0]
    n_elec = count_electrons((el for el, _ in chosen.atoms), charge=charge)
    if not check_spin_parity(n_elec, multiplicity):
        raise ValueError(
            f"Electron/spin parity mismatch: {n_elec} electrons with multiplicity {multiplicity}."
        )

    # Assemble ORCA keyword line
    tokens = method.split()
    if recipe == "small-gap":
        for kw in ("StrongSCF", "KDIIS", "SOSCF"):
            if kw not in tokens:
                tokens.append(kw)
    if moread_gbw and "MORead" not in tokens:
        tokens.append("MORead")

    header_lines = [
        f"! {' '.join(tokens)}",
        f"%pal nprocs {nprocs} end",
        f"%maxcore {maxcore}",
    ]
    if moread_gbw:
        header_lines.append(f'%moinp "{moread_gbw}"')

    # %geom block
    geom_lines = ["%geom", f"  MaxIter {geom_maxiter}"]
    if trust is not None:
        geom_lines.append(f"  Trust {trust}")
    if opt_h_only:
        geom_lines.append("  optimizehydrogens true")
    frozen_count = 0
    if frozen_set:
        frozen_indices = [i for i, (el, _) in enumerate(chosen.atoms) if el in frozen_set]
        if not frozen_indices:
            raise ValueError(f"No atoms matching frozen_elements={sorted(frozen_set)} found.")
        frozen_count = len(frozen_indices)
        geom_lines.append("  Constraints")
        for idx in frozen_indices:
            geom_lines.append(f"    {{ C {idx} C }}")
        geom_lines.append("  end")
    geom_lines.append("end")

    # %scf block
    scf_lines = ["%scf"]
    if recipe == "small-gap":
        scf_lines.extend([
            "  MaxIter 1500",
            "  SOSCFStart 0.01",
            "  CNVDamp true",
            "  DampFac 0.5",
            "  DampErr 0.01",
            "  DirectResetFreq 1",
        ])
    else:
        scf_lines.append("  MaxIter 500")
        if strong_damp:
            scf_lines.extend(["  DampFac 0.5", "  DampErr 0.5"])
    if lshift is not None:
        scf_lines.extend([f"  LShift {lshift}", "  ShiftErr 0.01"])
    scf_lines.append("end")

    inp_p = Path(out_inp)
    inp_p.parent.mkdir(parents=True, exist_ok=True)
    with inp_p.open("w", encoding="utf-8", newline="\n") as fh:
        fh.write("\n".join(header_lines + geom_lines + scf_lines) + "\n\n")
        fh.write(f"* xyz {charge} {multiplicity}\n")
        fh.write("\n".join(chosen.raw_lines))
        fh.write("\n*\n")

    xyz_p = Path(out_xyz) if out_xyz else inp_p.with_name(f"{inp_p.stem}_frame{chosen.index}.xyz")
    xyz_p.parent.mkdir(parents=True, exist_ok=True)
    e_str = f" E {chosen.energy:.10f}" if chosen.energy is not None else ""
    with xyz_p.open("w", encoding="utf-8", newline="\n") as fh:
        fh.write(f"{len(chosen.raw_lines)}\n")
        fh.write(f"frame {chosen.index} from {Path(traj_path).name}{e_str}\n")
        fh.write("\n".join(chosen.raw_lines) + "\n")

    return RestartResult(
        inp_path=inp_p,
        xyz_path=xyz_p,
        selected_frame=chosen.index,
        selected_energy=chosen.energy,
        total_frames=len(frames),
        n_electrons=n_elec,
        energy_jump_frames=jump_frames,
        frozen_count=frozen_count,
    )
