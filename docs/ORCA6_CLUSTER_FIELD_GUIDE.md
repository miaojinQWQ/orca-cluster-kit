# ORCA 6 Finite-Cluster DFT Field Guide

Practical engineering notes for running reliable finite-cluster DFT calculations on semiconductor/metal-chalcogenide surfaces and molecular adsorbates with ORCA 6.

---

## 1. Dangling-Bond Passivation & the H₂ Elimination Artifact

Finite cluster models cut from bulk crystals expose undercoordinated edge atoms. Saturating dangling bonds with pseudohydrogen atoms (`cap-h`) restores local tetrahedral valence, **provided two invariants hold**:

1. **Even-electron closed-shell parity**: For neutral closed-shell clusters, the total active electron count (after accounting for ECP cores such as `def2-ECP`) must be even. A single uncompensated dangling bond flips parity to odd and causes ORCA to reject singlet input.
2. **No H₂ reductive elimination or layer delamination**: When capping hydrogens on polar or small-gap clusters are left unconstrained during optimization, adjacent edge H atoms can migrate, form H–H pairs (`< 1.0 Å`), or detach completely (`> 2.2 Å`), while surface metal–ligand layers may peel away.
   - Always run `orca-kit audit-geom <traj_or_xyz> --trajectory` after optimization.
   - If edge artifacts appear, switch to a constrained-cluster protocol (`--opt-h-only` for bare host relaxation, or `--freeze-elements` for adsorbate-only relaxation on a fixed crystallographic cluster).

## 2. SCF Convergence vs. Clean Geometry

**"Converged" does not automatically mean "physically clean".**

- For small-gap clusters, standard DIIS often oscillates. A robust fallback recipe (`--recipe small-gap`) combines:
  - `StrongSCF KDIIS SOSCF`
  - `SOSCFStart 0.01`, `CNVDamp true`, `DampFac 0.5`, `DampErr 0.01`, `DirectResetFreq 1`
  - Optional `LShift` (e.g., `0.5 Eh` with `ShiftErr 0.01`) and `MORead` from a converged checkpoint.
- **Avoid `SmearTemp`** on ORCA 6.1 workflows where fractional-occupation property steps can abort downstream analysis.

## 3. Reading Energies & Trajectory Restarts Safely

- **Always parse `FINAL SINGLE POINT ENERGY`**: The last line of an SCF iteration table can differ substantially from the finalized energy (especially when `RIJCOSX` grid corrections or final energy evaluations are applied). `orca-kit monitor` strictly extracts `FINAL SINGLE POINT ENERGY`.
- **Guard against electronic-state jumps in trajectories**: When restarting an interrupted optimization (`orca-kit restart`), picking the lowest-energy frame blindly can select a frame where the calculation jumped into a distorted or different electronic basin (`ΔE < -0.30 Eh` in a single step). Inspect flagged jump frames and override with `--frame N` if needed.

## 4. ECP Consistency in Charge & Density Analysis

When heavy elements (e.g., 4d/5p/5d metals or heavy main-group elements) use effective core potentials (`def2-ECP`):

- **Use ORCA's native Hirshfeld analysis** (`%output Print[P_Hirshfeld] 1 end` with `NoIter` on a converged `.gbw`). ORCA generates atomic reference densities self-consistently with the exact same basis set and ECP.
- **Avoid mixing all-electron built-in atomic densities with ECP electron densities** in external post-processors for quantitative Hirshfeld/ADCH/Bader charges, as core-region mismatch introduces systematic bias.
- For charge density difference (CDD) `.cube` files, always validate grid counts and check `abs_max` (`orca-kit cube-check`): a value `> 10` usually indicates total electron density rather than `Δρ`.

## 5. Windows Workstation & Encoding Tips

- Always read and write `.xyz` and `.inp` files in **UTF-8** (`newline="\n"` or `\r\n`)—default locale encodings on Windows (`GBK`/`cp936`) fail on non-ASCII comment lines.
- When launching ORCA from a terminal on Windows, prefer **`cmd.exe`** (`orca.exe job.inp > job.out`) rather than PowerShell `>`, because older Windows PowerShell redirects output as UTF-16LE, which breaks downstream UTF-8 parsers.
