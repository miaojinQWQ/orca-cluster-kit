"""ORCA 6 output log monitor: FINAL SINGLE POINT ENERGY & convergence status."""

from __future__ import annotations

import csv
import io
import json
import re
import time
from dataclasses import asdict, dataclass
from pathlib import Path

_RE_CYCLE = re.compile(r"GEOMETRY OPTIMIZATION CYCLE\s+(\d+)")
_RE_FINAL_ENERGY = re.compile(r"FINAL SINGLE POINT ENERGY\s+(-?\d+\.\d+)")
_RE_CONV_ROW = re.compile(
    r"^\s*(Energy change|RMS gradient|MAX gradient|RMS step|MAX step)"
    r"\s+(-?\d+\.\d+)\s+(\d+\.\d+)\s+(YES|NO)\s*$",
    re.M,
)

CONV_KEYS = ("Energy change", "RMS gradient", "MAX gradient", "RMS step", "MAX step")


@dataclass(frozen=True)
class JobStatus:
    """Parsed ORCA job status."""

    job: str
    path: str
    status: str  # [WAIT] | [RUN] | [OK] | [ERR] | [DEAD]
    is_optimization: bool
    cycle: int | None
    latest_energy: float | None
    n_energies: int
    convergence: dict[str, tuple[float, str]]
    age_minutes: float | None
    note: str


def probe_orca_output(path_or_stem: str | Path, stale_minutes: float = 15.0) -> JobStatus:
    """Inspect an ORCA ``.out`` file and return structured progress/energy status."""
    raw = str(path_or_stem)
    p = Path(raw if raw.endswith(".out") else f"{raw}.out")
    job_name = p.stem

    if not p.exists():
        return JobStatus(
            job=job_name,
            path=str(p),
            status="[WAIT]",
            is_optimization=False,
            cycle=None,
            latest_energy=None,
            n_energies=0,
            convergence={},
            age_minutes=None,
            note="Output file does not exist yet.",
        )

    txt = p.read_text(encoding="utf-8", errors="ignore")
    age_min = (time.time() - p.stat().st_mtime) / 60.0

    cycles = _RE_CYCLE.findall(txt)
    energies = [float(x) for x in _RE_FINAL_ENERGY.findall(txt)]
    is_opt = bool(cycles) or ("Geometry Optimization" in txt)

    rows = _RE_CONV_ROW.findall(txt)
    conv: dict[str, tuple[float, str]] = {}
    for name, val, _tol, yn in rows[-5:]:
        conv[name] = (float(val), yn)

    lower_txt = txt.lower()
    if "orca finished by error termination" in lower_txt or "aborting the run" in lower_txt:
        status = "[ERR]"
        note = "ORCA terminated with an error; inspect log tail."
    elif "orca terminated normally" in lower_txt:
        if is_opt and "THE OPTIMIZATION HAS CONVERGED" not in txt:
            status = "[ERR]"
            note = "ORCA terminated normally but optimization did not converge."
        else:
            status = "[OK]"
            note = "Converged and terminated normally." if is_opt else "Single-point converged."
    elif age_min > stale_minutes:
        status = "[DEAD]"
        note = f"No output update for {age_min:.0f} min (stale > {stale_minutes:.0f} min)."
    else:
        status = "[RUN]"
        note = f"Running (updated {age_min:.1f} min ago)."

    return JobStatus(
        job=job_name,
        path=str(p),
        status=status,
        is_optimization=is_opt,
        cycle=int(cycles[-1]) if cycles else None,
        latest_energy=energies[-1] if energies else None,
        n_energies=len(energies),
        convergence=conv,
        age_minutes=round(age_min, 2),
        note=note,
    )


def format_status_table(statuses: list[JobStatus]) -> str:
    """Format a list of ``JobStatus`` entries into an aligned terminal table."""
    header = (
        f"{'Job':<20}{'Status':<8}{'Cyc':>5}  {'FINAL Energy (Eh)':>20}  "
        f"{'dE':<4}{'RMSg':<5}{'MAXg':<5}{'RMSs':<5}{'MAXs':<5}  Note"
    )
    sep = "-" * 112
    lines = [header, sep]
    for st in statuses:
        cyc_s = str(st.cycle) if st.cycle is not None else "-"
        e_s = f"{st.latest_energy:.8f}" if st.latest_energy is not None else "-"
        cells = [
            f"{st.convergence[k][1]:<4}" if k in st.convergence else "-   "
            for k in CONV_KEYS
        ]
        lines.append(
            f"{st.job:<20}{st.status:<8}{cyc_s:>5}  {e_s:>20}  "
            f"{''.join(c[:5].ljust(5) for c in cells)}  {st.note}"
        )
    lines.append(sep)
    n_ok = sum(1 for st in statuses if st.status == "[OK]")
    lines.append(f"Total {len(statuses)} jobs: {n_ok} completed ([OK]), {len(statuses) - n_ok} remaining.")
    return "\n".join(lines)


def format_status_json(statuses: list[JobStatus]) -> str:
    """Serialize ``JobStatus`` list to formatted JSON."""
    payload = [asdict(st) for st in statuses]
    return json.dumps(payload, indent=2, ensure_ascii=False)


def format_status_csv(statuses: list[JobStatus]) -> str:
    """Serialize ``JobStatus`` list to CSV."""
    buf = io.StringIO()
    writer = csv.writer(buf, lineterminator="\n")
    writer.writerow(["job", "status", "is_optimization", "cycle", "latest_energy_Eh", "n_energies", "note"])
    for st in statuses:
        writer.writerow([
            st.job,
            st.status,
            st.is_optimization,
            st.cycle if st.cycle is not None else "",
            f"{st.latest_energy:.10f}" if st.latest_energy is not None else "",
            st.n_energies,
            st.note,
        ])
    return buf.getvalue()
