# orca-cluster-kit

Practical, zero-dependency Python CLI toolkit for **ORCA 6 finite-cluster DFT workflows** — covering tetrahedral hydrogen passivation, geometry & H₂-artifact auditing, log monitoring, trajectory restart generation, native Hirshfeld charge-transfer parsing, Gaussian `.cube` validation, and PDOS band-center integration.

> **Pure Python 3.10+ stdlib core** · Designed for semiconductor/chalcogenide cluster modeling, small-gap SCF recovery, and automated QC post-processing pipelines.

---

## Features

| Subcommand | Purpose | Key Safeguards |
|---|---|---|
| `orca-kit cap-h` | Tetrahedral hydrogen passivation for cut crystal clusters | Hard even-electron parity enforcement (`def2-ECP`), verbatim coordinate preservation, post-write readback & steric clash check |
| `orca-kit audit-geom` | Metal–ligand bond & capping-H geometry audit | Detects H detachment (`> 2.20 Å`), H₂ reductive-elimination pairs (`< 1.00 Å`), and scans full `_trj.xyz` trajectories |
| `orca-kit monitor` | Batch ORCA `.out` progress & energy monitor | Strictly extracts `FINAL SINGLE POINT ENERGY` (never SCF table tails); `[WAIT]`/`[RUN]`/`[OK]`/`[ERR]`/`[DEAD]`; JSON & CSV export |
| `orca-kit restart` | Trajectory-based ORCA `.inp` restart generator | Flags sharp energy drops (`ΔE < -0.30 Eh`), checks spin/electron parity, supports `standard` & `small-gap` (`KDIIS+SOSCF+CNVDamp`) SCF recipes |
| `orca-kit hirshfeld` | ORCA native Hirshfeld population & `Δq` parser | Parses the final `HIRSHFELD ANALYSIS` block and computes `Δq = q_complex - q_ref` for element/index fragments |
| `orca-kit cube-check` | Gaussian `.cube` validator & volumetric integrator | Verifies `nx × ny × nz` voxel count, integrates positive/negative/net charge, flags total-density cubes (`abs_max > 10`) |
| `orca-kit pdos-center` | PDOS band-center integration with Molden `E_F` alignment | Parses `[MO]` HOMO/LUMO from `.molden.input`, aligns to `E_F = (HOMO + LUMO)/2`, trapezoidal integration over custom energy windows |

---

## Installation

```bash
git clone https://github.com/miaojinQWQ/orca-cluster-kit.git
cd orca-cluster-kit
pip install -e .
```

For development and running tests:

```bash
pip install -e ".[dev]"
pytest -v
```

---

## Quick Start (CLI)

```bash
# 1. Passivate an uncapped cluster with tetrahedral H (leaving top-layer metals bare)
orca-kit cap-h cluster_raw.xyz -o cluster_H.xyz --metals Cd Zn --bond-cutoff 2.90

# 2. Audit an optimization trajectory for H detachment or H2 elimination artifacts
orca-kit audit-geom cluster_opt_trj.xyz --trajectory --strict

# 3. Monitor multiple ORCA jobs (aligned table / JSON / CSV)
orca-kit monitor job1 job2 job3
orca-kit monitor job1.out job2.out --json

# 4. Restart an interrupted optimization with small-gap SCF recipe & frozen host atoms
orca-kit restart cluster_opt_trj.xyz -o cluster_opt2.inp \
  --charge -1 --mult 1 --recipe small-gap --freeze-elements Cd Zn S --trust 0.10

# 5. Compute fragment charge transfer (Δq = q_complex - q_ref) from ORCA Hirshfeld logs
orca-kit hirshfeld complex_sp.out --ref adsorbate_sp.out --elements I

# 6. Validate a charge density difference (CDD) cube file
orca-kit cube-check cdd_diff.cube --strict

# 7. Compute occupied PDOS band center aligned to Molden E_F = (HOMO+LUMO)/2
orca-kit pdos-center pdos_curve.txt --col 3 --molden system.molden.input --emin -3 --emax 3
```

Run the self-contained synthetic demo (no ORCA installation required):

```bash
python examples/run_demo.py
```

---

## Project Layout

```text
orca-cluster-kit/
├── docs/
│   └── ORCA6_CLUSTER_FIELD_GUIDE.md   # Finite-cluster DFT pitfalls & SCF/ECP notes
├── examples/
│   └── run_demo.py                    # End-to-end synthetic workflow demo
├── src/orca_cluster_kit/
│   ├── __init__.py
│   ├── __main__.py
│   ├── cap_hydrogen.py                # Tetrahedral H-capping + even-electron guard
│   ├── cli.py                         # Unified `orca-kit` CLI
│   ├── cube_tools.py                  # Gaussian .cube validation & integration
│   ├── geometry_audit.py              # M-L bond stats, H detachment & H2 checks
│   ├── hirshfeld.py                   # ORCA native Hirshfeld parser & Δq
│   ├── io_utils.py                    # XYZ/trajectory I/O & def2-ECP electron table
│   ├── opt_monitor.py                 # ORCA .out monitor (FINAL SINGLE POINT ENERGY)
│   ├── pdos_tools.py                  # Molden HOMO/LUMO & PDOS band-center integral
│   └── traj_restart.py                # Trajectory restart generator + SCF recipes
├── tests/                             # Unit & CLI integration tests (pytest)
├── LICENSE
└── pyproject.toml
```

---

## 中文简介

`orca-cluster-kit` 是一套面向 **ORCA 6 有限团簇 DFT 计算工作流** 的轻量级 Python 命令行工具包（核心零第三方依赖），涵盖：

- **团簇自动封端加氢 (`cap-h`)**：基于四面体配位几何补氢，内置 `def2-ECP` 价电子奇偶硬约束与回读校验；
- **几何与假象体检 (`audit-geom`)**：批量检测金属–配体键长分布、封端 H 脱离与 H₂ 还原消除假象（支持整条 `_trj.xyz` 轨迹扫描）；
- **计算日志监控 (`monitor`)**：严格提取 `FINAL SINGLE POINT ENERGY` 与收敛五项状态，输出对齐表格、JSON 与 CSV；
- **轨迹断点续算 (`restart`)**：自动选帧并预警能量突降（电子态跳变），支持小带隙 SCF 收敛配方（`KDIIS + SOSCF + CNVDamp`）与宿主冻结约束；
- **电子结构后处理 (`hirshfeld` / `cube-check` / `pdos-center`)**：ORCA 原生 Hirshfeld 电荷转移计算、`.cube` 网格完整性与总密度误判检查、Molden 费米能级对齐与 PDOS 带中心积分。

实战避坑指南见 [ORCA 6 Finite-Cluster DFT Field Guide](docs/ORCA6_CLUSTER_FIELD_GUIDE.md)。

---

## License

MIT License — see [LICENSE](LICENSE).
