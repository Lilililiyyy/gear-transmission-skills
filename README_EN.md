# Gear Transmission Skills

[简体中文](README.md) · **English**

[![Python](https://img.shields.io/badge/Python-3.10%2B-3776ab?logo=python&logoColor=white)](https://www.python.org/) [![License: AGPL-3.0-only](https://img.shields.io/badge/License-AGPL--3.0--only-blue.svg)](LICENSE) [![GitHub Release](https://img.shields.io/github/v/release/Lilililiyyy/gear-transmission-skills)](https://github.com/Lilililiyyy/gear-transmission-skills/releases)

Use a local Python solver via CLI or an AI agent to **analyse cylindrical gear LTCA, adaptive mesh convergence and shaft deflection**, **check straight and spiral bevel geometry, strength and contact**, or **size and verify single-/two-stage NGW planetary robot joint actuators**. Each run saves normalized inputs, English or Chinese figures, a report and raw data for deterministic `replay` verification.

> **Open-Source Gear & Actuator Suite**: [Gear Transmission Skills (Unified Skills & Replay CLI)](https://github.com/Lilililiyyy/gear-transmission-skills) · [Cylindrical Gear LTCA](https://github.com/Lilililiyyy/Cylindrical-Gear-LTCA) · [Bevel Gear Design](https://github.com/Lilililiyyy/Bevel-Gear-Design) · [Robot Joint Design](https://github.com/Lilililiyyy/robot-joint-design)

[Capabilities](#capabilities) · [Available skills](#available-skills) · [Installation](#installation) · [Examples](#usage) · [Outputs and validation](#outputs-and-validation) · [Documentation](#documentation-and-development) · [Changelog](#changelog)

![Tooth-pass pressure envelopes at 80 N·m and 12 μm misalignment for a 28/56 spur pair. Lead crowning increases from 0 to 8 to 12 μm from left to right.](docs/readme/en/crown-80.png)

**Can lead crowning reduce both peak pressure and transmission error?** At 80 N·m with 12 μm misalignment, increasing the crown from 0 to 8 μm lowers peak pressure **from 1,004.3 to 878.5 MPa** while peak-to-peak normal transmission error (TE) rises **from 2.900 to 3.089 μm**. [Compare all three loads](#c01)

## Capabilities

| Design task | Results | Example |
| --- | --- | --- |
| Loaded tooth contact analysis (LTCA) for cylindrical gears | Load distribution, instantaneous pressure bands, tooth-pass pressure envelopes, normal TE and mesh stiffness | [Single run](#single-run) · [18/77 helical](#c03) |
| Dual-axis adaptive mesh convergence & local bisection | Automatic strip and phase refinement with convergence checks, plots and deterministic replay | [C06 Adaptive check](#c06) |
| Compare modifications and misalignment | Contact maps on a common scale, pressure and TE by load, non-dominated designs among the candidates | [C01 Lead crowning](#c01) |
| Couple stepped shafts and linear bearings | Tooth loads with shaft compliance, nodal displacements, rotations and bearing reactions at each phase | [C02 Shaft response](#c02) |
| Recalculate cylindrical gear strength | ISO 6336:2006 stresses using explicit rating factors and material limits, with a matched reference comparison | [C03 Full case](#c03) |
| Check bevel geometry and strength | Pitch cones, tooth dimensions, three force components, contact and root stresses, safety factors | [C04 Spiral bevel](#c04) |
| Build bevel solids and check unloaded tooth contact (TCA) | STEP parts and assembly, BREP parts, first contact positions and unloaded TE | [C05 Assembly](#c05) |
| Analyse loaded bevel contact | Nodal finite element results for load sharing, loaded TE, incremental wheel-axis torsional stiffness and contact facets | [C05 Loaded contact](#c05) |
| Size & verify NGW planetary robot joints | Requirements-driven tooth/package search, planet load sharing, sun–planet & planet–ring LTCA, stiffness, motor/thermal screening and two-stage series checks | [C07 Robot joints](#c07) |

## Available skills

<!-- skills:start -->

| Skill | Gear types | Kernel version | Independent project |
| --- | --- | --- | --- |
| [cylindrical-gear-analysis](skills/cylindrical-gear-analysis/SKILL.md) | External and internal spur or helical pairs | 0.5.0 | [Cylindrical Gear LTCA](https://github.com/Lilililiyyy/Cylindrical-Gear-LTCA) |
| [bevel-gear-design](skills/bevel-gear-design/SKILL.md) | Zero-offset straight and spiral bevel gears on intersecting axes | 0.10.0 | [Bevel Gear Design](https://github.com/Lilililiyyy/Bevel-Gear-Design) |
| [robot-joint-design](skills/robot-joint-design/SKILL.md) | Single- and two-stage NGW planetary robot joint actuators | 0.8.2 | [Robot Joint Design](https://github.com/Lilililiyyy/robot-joint-design) |
<!-- skills:end -->

All three kernels are bundled. The default installation (`numpy`, `scipy`, `matplotlib`) runs C01–C04, C06, and C07 with English or Chinese figures (`--lang en|zh`). CAD, TCA and finite element analysis in [C05](#c05) require extra dependencies and retain their original Chinese-labelled figures below. The bevel workflow excludes hypoid gears; the robot joint workflow targets zero-shift spur NGW planetary stages.

## Installation

### Install through an agent

On a computer with Git and Python 3.10–3.12, send this request to Codex or Claude Code with local command execution enabled.

```text
Install all three skills from https://github.com/Lilililiyyy/gear-transmission-skills.git
Clone to a permanent directory or reuse an existing checkout. From the repository root, run
bash scripts/update-codex-skills.sh --pull
In Windows PowerShell use .\scripts\update-codex-skills.ps1 --pull instead.
Run --check through the same entry point. Keep the checkout and the complete skill directories.
Use the reported Python interpreter to run single_case.json with English plots (--lang en), then run replay.
Return the interpreter path, the report path and the passed field from replay.json.
```

<details>
<summary>Install or update Codex skills from the command line</summary>

```bash
git clone https://github.com/Lilililiyyy/gear-transmission-skills.git
cd gear-transmission-skills
```

**Windows PowerShell**

```powershell
.\scripts\update-codex-skills.ps1 --pull
.\scripts\update-codex-skills.ps1 --check
```

**macOS, Linux or Git Bash**

```bash
bash scripts/update-codex-skills.sh --pull
bash scripts/update-codex-skills.sh --check
```

The scripts create the project `.venv` and sync both skills to `~/.agents/skills/`. For updates, repeat the two commands for your platform in the same checkout. `--pull` requires a clean tree and a fast-forward update. `--check` verifies installed files and kernel identity. Run the example below to exercise the solver.

</details>

**Claude Code, WorkBuddy and Cursor** users can run `python -m pip install -c constraints.txt -e ".[plots]"` in the project virtual environment and [register the complete skill directories](docs/installation_EN.md#agent-registration). Claude Code uses `~/.claude/skills/`. Import and enable a local package in WorkBuddy, or use the Skills CLI for Cursor.

## Usage

### Single run

Call `$cylindrical-gear-analysis` or `$bevel-gear-design` in Codex, use a `/` prefix in Claude Code, or send the following request. For your own pair include tooth counts, module, face width, pressure angle, signed helix angles, material properties, torque and modifications with units.

> Use cylindrical-gear-analysis to run the bundled single-condition example. Report peak pressure and peak-to-peak normal TE. Show the instantaneous pressure band and tooth-pass pressure envelope separately. Save the report and raw arrays, then rerun the calculation and report whether it passed.

Run commands from the repository root. Use the Python interpreter reported by the installer or activate the project environment. Each run and replay needs a new output directory.

```bash
python -m gear_transmission run skills/cylindrical-gear-analysis/assets/single_case.json --output output/single --plots
python -m gear_transmission replay output/single --output output/single-replay
```

The [single-run input](skills/cylindrical-gear-analysis/assets/single_case.json) includes 8 μm lead crowning and 6 μm tip relief. C01 isolates lead crowning, so the two examples have different results.

<a name="c01"></a>

### C01 · Lead crowning on a 28/56 spur pair

> Use cylindrical-gear-analysis to run crown_study.json. Which crown minimises peak pressure and which minimises TE variation at 20, 80 and 120 N·m? Show contact maps on a common scale and rerun the study.

The [study](skills/cylindrical-gear-analysis/assets/crown_study.json) fixes normal misalignment across the face at 12 μm and uses 32 phases and 21 strips. Each entry shows **peak strip-centre pressure (MPa) / peak-to-peak normal TE (μm)**.

| Pinion lead crown | 20 N·m | 80 N·m | 120 N·m |
| ---: | ---: | ---: | ---: |
| 0 μm | 712.3 / 1.524 | 1,004.3 / 2.900 | 1,121.5 / 3.708 |
| 8 μm | 535.0 / 1.129 | 878.5 / 3.089 | 1,022.4 / 4.139 |
| 12 μm | 572.9 / 1.286 | 913.6 / 3.168 | 1,057.5 / 4.272 |

The 8 μm crown gives the lowest peak pressure at all three loads. It also minimises TE variation at 20 N·m. The uncrowned pinion has the lowest TE variation at 80 and 120 N·m. The opening figure records the maximum pressure at each location over a tooth pass. The coloured region cannot be used as an instantaneous contact area.

<details>
<summary>Reproduce all nine solves and the opening figure</summary>

```bash
python -m gear_transmission run skills/cylindrical-gear-analysis/assets/crown_study.json --output output/crown --plots
python -m gear_transmission replay output/crown --output output/crown-replay
```

See `study.json` for individual results and `plots/point_002/07_contact_pass_comparison.png` for the opening figure. Both 0 and 8 μm are non-dominated when comparing worst-case peak pressure and worst-case peak-to-peak TE across these loads.

</details>

<a name="c02"></a>

### C02 · Shaft response of a 28/56 helical pair

The [shaft example](skills/cylindrical-gear-analysis/assets/shaft_bearing_case.json) couples two stepped shafts and linear bearings at 80 N·m. It exports 96 node records across 16 phases. Parentheses give the zero-based node and phase indices, in that order.

| Shaft | Peak displacement (μm) | Peak rotation (mrad) | Peak bearing reaction (N) |
| --- | ---: | ---: | ---: |
| Pinion | 42.263 (2, 9) | 1.269 (2, 9) | 3,560.09 (1, 9) |
| Wheel | 8.390 (1, 9) | 0.680 (0, 9) | 1,744.63 (2, 14) |

<details>
<summary>Run the shaft example and locate peak values</summary>

```bash
python -m gear_transmission run skills/cylindrical-gear-analysis/assets/shaft_bearing_case.json --output output/shaft
python -m gear_transmission replay output/shaft --output output/shaft-replay
```

Match the shaft, node and phase index in `report.md` to `cases/case_001/shaft_nodes.csv`. The report shows peak vector magnitudes. The CSV preserves signed components and leaves reaction fields blank for nodes without a bearing.

Skills has bundled [Cylindrical-Gear-LTCA v0.4.0](https://github.com/Lilililiyyy/Cylindrical-Gear-LTCA/releases/tag/v0.4.0) since v0.7.0. The shaft example uses the same solver inputs with an outer `schema` and `case` request wrapper.

</details>

<a name="c03"></a>

### C03 · Strength and contact checks for an 18/77 helical pair

At 100% load, all 12 geometry and 14 strength fields in the [full case](packages/cylindrical-gear-ltca/examples/helical_18_77_case.json) agree with the bundled MASTA reference within tolerance. Peak-to-peak normal TE is **0.0341 μm** in the main run. The strength calculation uses the supplied rating factors and material stress limits.

| Instantaneous pressure at the same phase and tooth pair | Loaded TE, stiffness, peak pressure and normal force |
| :---: | :---: |
| ![MASTA reference above and calculated pressure band below](docs/readme/en/helical-band.png) | ![Reference and calculated curves over three repetitions of one steady cycle](docs/readme/en/helical-cycle.png) |

The left plot uses mm along the contact line and μm across the band. The right plot repeats one steady cycle three times. Click either figure for the full resolution.

<details>
<summary>Reproduce the main run, three sensitivity cases and comparison plots</summary>

```bash
python -m gear_transmission case --output output/helical --plots
python -m gear_transmission replay output/helical --output output/helical-replay
```

See `workflow_summary.json`, `strength.json`, `ltca/` and `sensitivity/`. The [full workflow guide](skills/cylindrical-gear-analysis/references/new-workflow.md) defines the plots. Use `run` for custom conditions. The reference is specific to the bundled case.

</details>

<a name="c04"></a>

### C04 · Forces and nominal strength for a 17/47 spiral bevel pair

> Use bevel-gear-design to run the 17/47 spiral bevel example. Report all three mesh force components and the contact and root safety factors. Check the design targets and reference agreement separately, then run an independent replay.

The [case](skills/bevel-gear-design/assets/spiral_17_47_case.json) uses a pinion torque magnitude of 64 N·m at 1,500 r/min. The pinion tangential force is **2,214.53 N**. The safety factors for contact, pinion root and wheel root are **1.976, 2.418 and 2.060** respectively. All meet the specified minima. All [129 nominal geometry and strength fields](skills/bevel-gear-design/assets/spiral_17_47_reference.json) agree with the reference within tolerance.

| Pitch cones, dimensions and mesh forces | Stress comparison, relative differences and safety factors |
| :---: | :---: |
| ![Pitch cones, principal dimensions and tangential, radial and axial forces](docs/readme/en/spiral-forces.png) | ![Stress differences against MASTA and safety factors against design minima](docs/readme/en/spiral-strength.png) |

<details>
<summary>Check the input, calculate nominal strength and replay</summary>

```bash
python -m gear_transmission.bevel_cli check skills/bevel-gear-design/assets/spiral_17_47_case.json
python -m gear_transmission.bevel_cli run skills/bevel-gear-design/assets/spiral_17_47_case.json --output output/spiral --plots --reference skills/bevel-gear-design/assets/spiral_17_47_reference.json
python -m gear_transmission.bevel_cli replay output/spiral --output output/spiral-replay
```

The default final stage is `strength`. Keep the relative `request_file` paths to both manufacturing inputs when copying the case. Remove `--reference` and its path after changing the conditions. Without a reference, `reference_comparison` is `null`.

</details>

<a name="c05"></a>

### C05 · Assembly and loaded contact for a 16/32 straight bevel pair

At 40 N·m pinion torque, the nodal finite element solver met its convergence criteria at **all nine sampled positions** from −11.25° to +11.25° in the [straight bevel case](skills/bevel-gear-design/assets/straight_16_32_case.json). Incremental wheel-axis torsional stiffness ranged from **265.2 to 368.3 kN·m/rad**. This model fixes both bores and excludes the shaft and bearing compliance used in C02. Mesh and phase convergence of local pressure peaks and cycle responses remain unverified.

| Assembly, working flanks and root connections | First contact and unloaded TE |
| :---: | :---: |
| ![16/32 straight bevel assembly, spherical involute flanks and engineering root connections](docs/readme/straight-geometry.png) | ![Unloaded contact branches, first contact envelope and contact locations](docs/readme/straight-tca.png) |

<details>
<summary>Install optional dependencies and run by stage</summary>

```bash
python -m pip install -e ".[bevel-contact,plots]"
python -m gear_transmission.bevel_cli run skills/bevel-gear-design/assets/straight_16_32_case.json --through tca --plots --output output/straight-tca
python -m gear_transmission.bevel_cli run skills/bevel-gear-design/assets/straight_16_32_case.json --through ltca --output output/straight
python -m gear_transmission.bevel_cli replay output/straight --output output/straight-replay
```

The first run produces the figures above and `output/straight-tca/calculation/cad/pair.step`. Use `--through cad` for solids alone. The second run starts from the original input and continues through LTCA. Inspect `ltca.results` in `output/straight/calculation/workflow.json` for phase data.

</details>

> [!IMPORTANT]
> In v0.8.0, using `--through ltca --plots` or `--contact-diagnostics` for this nine-position case can stop plotting when the TE components fail the total TE check. The commands above separate unloaded plotting from the loaded solve. The figures show unloaded contact. Use the numerical output for loaded results.

<a name="c06"></a>

### C06 · Dual-axis adaptive discretisation check for cylindrical LTCA

Bundling [Cylindrical Gear LTCA 0.5.0](https://github.com/Lilililiyyy/Cylindrical-Gear-LTCA) adds `gear-design adaptive` to sweep strip count and mesh phases automatically until consecutive changes on both axes meet the relative + absolute tolerances. On the [single-condition case](skills/cylindrical-gear-analysis/assets/single_case.json) (`space_levels=[11, 21, 41, 81]`, `phase_levels=[8, 16, 32, 64]`, 2% relative tolerance), convergence passes in round 1 (5 unique solves) at **41 strips × 32 phases** (max tolerance ratio `0.3279` in strips and `0.7008` in phases): **878.43 MPa** strip-centre peak pressure, **2.952 μm** peak-to-peak normal TE, and **508.96 N/μm** mean normal stiffness, with `replay` verified.

![Dual-axis strip and phase adaptive convergence check on the 28/56 spur case](docs/readme/en/adaptive-convergence.png)

<details>
<summary>Run adaptive convergence and replay</summary>

```bash
python -m gear_transmission adaptive skills/cylindrical-gear-analysis/assets/single_case.json --output output/adaptive --plots --lang en
python -m gear_transmission replay output/adaptive --output output/adaptive-replay
```

Inspect `adaptive/report.md`, `adaptive/study.json`, and `plots/08_adaptive_convergence.png`.

</details>

<a name="c07"></a>

### C07 · NGW planetary robot joint sizing and duty-cycle verification

The new `robot-joint-design` skill bundles [Robot Joint Design 0.8.2](https://github.com/Lilililiyyy/robot-joint-design) (sharing this library's verified `gear_contact 0.5.0` snapshot) for requirements-driven NGW sizing, single-stage duty-cycle analysis, and two-stage series calculations using only default dependencies.

- **Requirements-driven sizing (MN8014 7.2:1, 18 N·m peak, Ø112 × 73 mm envelope)**: [mn8014_design_requirements.json](skills/robot-joint-design/assets/mn8014_design_requirements.json) enumerates **288** combinations and fully evaluates **7** in rank order (the first 6 exceed the 60 MPa flank pressure ceiling) to select **`g0146` (25/65/155 teeth, 3 planets, m = 0.5 mm, b = 16 mm)**: Ø96.75 × 63.5 mm envelope, **79.86 g** gear blank mass, **57.88 MPa** peak contact pressure, and **428.40 N·m/rad** minimum output stiffness. Independent replay verifies all 24 contact arrays.
- **34-segment duty cycle (DFKI 6:1 pendulum)**: [dfki_pendulum_case.json](skills/robot-joint-design/assets/dfki_pendulum_case.json) (20/40/100 teeth, 3 planets, m = 0.5 mm, b = 5 mm) converges across all 34 operating points and passes all 14 configured checks: max load-share factor **1.844**, peak contact pressure **827.2 MPa** (sun–planet) / **334.5 MPa** (planet–ring), min. output stiffness **23,432 N·m/rad**, deterministic angle budget **5.99 arcmin**, and periodic peak motor/gearbox temperatures **28.94 / 27.64 °C**. Independent replay verifies all **204** contact arrays.

| MN8014 candidate screening (288 → 7 evaluated → selected) | DFKI 6:1 peak-load tooth-pass contact maps (4 flanks) |
| :---: | :---: |
| ![MN8014 requirements-driven NGW selection trade-off](docs/readme/en/robot-joint-design.png) | ![DFKI 6:1 tooth-pass contact pressure maps across sun, planet and ring flanks](docs/readme/en/robot-joint-contact.png) |

<details>
<summary>Run requirements sizing, DFKI duty-cycle analysis, two-stage NGW and replay</summary>

```bash
# 1) Requirements-driven sizing + replay (24 contact arrays checked)
gear-robot-joint run skills/robot-joint-design/assets/mn8014_design_requirements.json --output output/mn8014 --plots --lang en
gear-robot-joint replay output/mn8014 --output output/mn8014-replay

# 2) DFKI 6:1 pendulum full 34-segment check + replay (204 contact arrays checked; full run takes a few minutes)
gear-robot-joint run skills/robot-joint-design/assets/dfki_pendulum_case.json --output output/dfki --plots --lang en
gear-robot-joint replay output/dfki --output output/dfki-replay

# 3) Two-stage series NGW check (20:1 ratio) + replay
gear-robot-joint run skills/robot-joint-design/assets/two_stage_ngw.json --output output/two-stage
gear-robot-joint replay output/two-stage --output output/two-stage-replay
```

</details>

## Outputs and validation

| Question | Where to look |
| --- | --- |
| Did the calculation finish and what inputs did it use? | Start with `run.json` and `report.md` in the original run directory. Check for `status=completed`. |
| Where are the cylindrical loads and pressures? | See `cases/case_NNN/arrays.npz` and `diagnostics.json` for standard runs. To redraw saved data, use `python -m gear_transmission plot output/single --output output/redraw`. |
| Which bevel stages finished and did the design meet the targets? | Check `completed_stages` and `strength_assessment` in `calculation/workflow.json`. Interpret nominal contact stress separately from local LTCA pressure. |
| Can the result be reproduced? | Check `passed` and the differences in the replay directory's `replay.json`. |

> [!NOTE]
> `replay` checks the saved files, code and numerical environment, then solves again from the input. A pass establishes numerical reproducibility in that environment. Mesh convergence, physical validation and service life require separate evidence.

## Documentation and development

| Topic | Resources |
| --- | --- |
| Installation and maintenance | [Installation](docs/installation_EN.md) · [Development](docs/development_EN.md) · [Contributing](CONTRIBUTING.md) · [Citation](CITATION.cff) · [v0.9.0 checks](evaluations/skill-update-0.9.0.json) |
| Cylindrical gears (Chinese) | [Inputs and units](skills/cylindrical-gear-analysis/references/input-contract.md) · [Results](skills/cylindrical-gear-analysis/references/results.md) · [Plots and full case](skills/cylindrical-gear-analysis/references/new-workflow.md) |
| Bevel gears (Chinese) | [Inputs and stages](skills/bevel-gear-design/references/input-contract.md) · [Runtime](skills/bevel-gear-design/references/runtime.md) · [Results and limits](skills/bevel-gear-design/references/results.md) · [Source map](docs/bevel-source-map.json) |
| Robot joints (Chinese) | [Inputs and modes](skills/robot-joint-design/references/input-contract.md) · [Runtime](skills/robot-joint-design/references/runtime.md) · [Results and limits](skills/robot-joint-design/references/results.md) · [Source map](docs/robot-joint-source-map.json) |

## License and commercial licensing

This project is licensed under [AGPL-3.0-only](LICENSE). For proprietary or closed-source integration, see [COMMERCIAL.md](COMMERCIAL.md) or [contact the author](https://github.com/Lilililiyyy).

## Changelog

- **2026-12-27 · v0.9.0**
  - Added the third core skill `robot-joint-design`, bundling [Robot Joint Design 0.8.2](https://github.com/Lilililiyyy/robot-joint-design) (commit `e996078`, sharing this library's verified `gear_contact 0.5.0` snapshot) with the `gear-robot-joint` CLI for single-stage NGW analysis, requirements-driven sizing, two-stage series checks, and full contact-array replay.
  - Updated the cylindrical LTCA kernel to `0.5.0` (commit `9f7c9d6`), adding `gear-design adaptive` dual-axis strip/phase convergence checks with plots, `case.refine_boundaries` local boundary bisection, and strong-misalignment Newton-direction fixes.
  - Added `--lang zh|en` bilingual plotting across all three skills (verified zero untranslated CJK text in English SVGs), refreshed `README_EN.md` figures in English, upgraded `scripts/run_*.py` launchers for automatic installed/venv interpreter discovery, added `.claude-plugin/plugin.json`, `CITATION.cff`, `COMMERCIAL.md`, and `CONTRIBUTING.md`, and enabled Python 3.12 CI support.

- **2026-12-12 · v0.8.0**
  - Corrected bearing stiffness conversion. Rerun original requests that used `stiffness_n_per_mm` or `stiffness_n_per_um`. Direct N/m inputs are unaffected.
  - Recorded material defaults for each shaft segment, exported node data to CSV and added peak locations to the report. Replaying a full case with plots preserves the original set of conditions.
  - Updated the bevel snapshot to `e476547` within kernel version 0.10.0, including blank geometry, contact boundary and pressure display fixes. Added contact diagnostics, restored straight bevel transmission error plots and strengthened replay file checks.

- **2026-11-15 · v0.7.0**

  - Updated the cylindrical LTCA kernel to 0.4.0. Use `shaft_system` in a standard LTCA request to include stepped-shaft and linear-bearing deformation in the tooth load distribution.
  - Save and replay phase-by-phase bearing reactions, shaft nodal displacements and rotations, and strip normal displacements. [Shaft-bearing example](skills/cylindrical-gear-analysis/assets/shaft_bearing_case.json)

- **2026-11-12 · v0.6.0**

  - Integrated cylindrical LTCA 0.3.0 while keeping fixed-version response regression, multi-case convergence matrices, and original-component benchmarks recorded separately.
  - Added `study.pressure_metric=center|endpoint` (default `center`) to comparison requests; the selected metric drives constraints, Pareto screening, reports, comparison plots, independent reruns, and read-only replotting.
  - Rejected endpoint selection explicitly when real endpoint data are missing while keeping original centre/endpoint arrays and units unchanged; pinned snapshots by source commit, per-file SHA256, and function line ranges.
  - Read snapshot bytes directly from pinned Git commits so checkout line-ending conversion cannot alter source hashes. [Local acceptance](evaluations/ltca-first-round-0.6.0.json): 103 kernel tests, 50 adapter tests, and 10 response regressions passed; three sensitive regimes retained unconverged status.

- **2026-11-12 · v0.5.1**

  - Aligned release checks with the README layout: kept the Release badge and four-column skill table without requiring removed library-version blocks or status columns.
  - Kept kernel versions synchronized from snapshots, retained pinned commits and file hashes in snapshot manifests, and continued listing kernel commits in release notes.
  - Added regression checks for the four-column table, read-only validation, and idempotent synchronization; computational kernels and historical release records were unchanged.

- **2026-11-02 · v0.5.0**

  - Release all skills under one library version; remove per-skill versions. Maintain the version only in the root `pyproject.toml` and read it from distribution metadata at runtime.
  - Generate the integrated kernel version and pinned commit in both skill tables from the existing snapshot manifests. Kernels retain their independent releases and validation.
  - Add metadata consistency checks and release tooling. Successful main-branch CI creates the version tag and bilingual GitHub Release while preserving historical tags and acceptance records.

- **2026-11-02 · v0.4.1**

  - Correct the contact display interval and retain finite centre-cell display support without changing raw pressure or PPTE.
  - Share the upstream contact display code across ordinary plots, benchmark cases and common-scale design comparisons.
  - Add hash-verified, read-only `plot` replotting, separate from solving and numerical replay. See the [0.4.1 acceptance record](evaluations/contact-display-0.4.1.json).

- **2026-11-02 · v0.3.0**

  - Include complete case orchestration, plotting helpers, and public benchmark inputs; record and verify all 47 upstream runtime files.
  - Add `case`, directly invoking the preserved upstream workflow for explicit-factor strength, instantaneous comparisons, tooth-pass pressure maps, and sensitivity cases.
  - Apply updated plotting to ordinary inputs, keeping centre pressure, endpoint pressure, instantaneous bands, and cycle envelopes distinct, with three-cycle display and SI plotting data.
  - Add complete-resource synchronization checks, array and strength reruns, source figure comparisons, and wheel distribution checks.

- **2026-11-01 · v0.2.0**

  - Integrate cylindrical gear kernel `0.2.0`, refreshing 21 files, source hashes, and function mappings from the clean working tree at commit `c63030d`.
  - Include ISO curvature handling for unloaded contact points and extended-contact CSV flags, with regression coverage for both.
  - Align library, skill, and kernel versions; correct the skill entry's license identifier and difference diagnostics for matching infinities, then repeat installation, source-consistency, and independent-rerun checks.

- **2026-10-30 · v0.1.0**

  - First runnable skill, `cylindrical-gear-analysis`: preserved cylindrical gear LTCA kernel, single-condition analysis, modification comparisons, reports, plots, and independent reruns.
  - Cross-platform Codex installation: `--pull` updates and installs; `--check` verifies complete resources and the runtime, while protecting existing same-named skills and local changes.
  - Bilingual READMEs, installation guides, and development notes; detailed computational models remain documented in the independent project.
  - First GitHub publication, passing four CI configurations across Windows / Linux and Python 3.10 / 3.11.
