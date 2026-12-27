# COMPAct 7.2:1 hardware benchmark

[中文](compact_sspg.md) · [English](compact_sspg.en.md)

Singh et al. fabricated and tested the MN8014 single-stage actuator with a fixed ring, sun input and carrier output. The case uses independently calculated geometry, load sharing and loaded tooth contact, compared with the published bench records and the CAD of the same design. Sources are pinned to [revision a328689](https://github.com/singhaman1750/COMPAct/tree/a328689a2799f959efeab0588ea17ef347c4774c). The hardware methods are in [ICRA paper §V-B](https://arxiv.org/html/2510.07197v2).

![Measured torsion, backlash and power ratio](../benchmarks/results/compact_sspg/benchmark_en.png)

|Item|Recalculated result|Evidence|
|---|---|---|
|Geometry|25/65/155 teeth, three equally spaced planets, 0.5 mm module, 20° pressure angle, 7.2:1 ratio|45.000 mm carrier pitch diameter agrees with CAD. 22.1348 mm planet face width agrees with the STL axial envelope|
|No-load backlash|0.010308 rad (0.5906°)|6,492 dual-encoder samples exactly reproduce the published backlash column|
|Full torque sweep|235.3 / 248.3 N·m/rad|One 3,203-point trace. The published forward/reverse values are 238.4 / 247.0 N·m/rad|
|Ten loaded model points|Maximum torque residual 1.78×10⁻¹⁵ N·m, maximum path residual 1.63 nm|Both LTCA meshes, predicted sharing and contact pressure are numerical results|
|90 steady power conditions|51.2%–79.8% relative to command power and 9.8%–48.4% relative to electrical input|1–18 N·m, 10–50 rpm, using the source analysis window|

## Torsional comparison

The source test locks the output and ramps the motor torque command. The motor encoder angle is divided by 7.2. The two encoders have opposite polarities in the no-load test. The peak-to-peak relative angle is computed after matching their signs. The torque axis represents the output-referred command, with an independent force measurement needed for a measured reaction-torque comparison.

The source-method replay fits by torque sign over the complete −20 to +20 N·m sweep. For the model comparison, we average the two samples at each of ±2, ±5, ±10, ±15 and ±20 N·m. The model uses the CAD planet face width for both meshes, assumed isotropic PLA properties (E = 3 GPa, ν = 0.35), and nominal pin and sun radial stiffnesses of 100 MN/m. It uses the separate no-load backlash as input and applies half the backlash with the torque sign. Assembly path errors are set to zero. Carrier, housing and fixture compliance remain unspecified.

On the same five torque points per direction, the bench fits are **251.2 / 276.6 N·m/rad** and the nominal mesh-and-path fits are about **11,183 N·m/rad** on both sides. After alignment of one common angular zero, the angle RMSE is **0.0630 rad**. A further series-compliance fit of **0.00504 rad/(N·m)** reduces the error to **0.0121 rad** on the same trace. These are within-run results. An independent torsion run and fixture characterization are needed to verify repeatability and attribute compliance. Separate measurements are required to validate individual planet reactions and contact stress.

A supplemental calculation retains the nominal no-load backlash and uses only ±2, ±10 and ±20 N·m from the same sweep to fit the common angular zero and an additional compliance of **0.00481 rad/(N·m)**. Across the four held-out points at ±5 and ±15 N·m, angle RMSE falls from **0.0623 rad** to **0.0131 rad**. The equivalent parameter describes the combined assembly and fixture response. Repeatability requires a separate trial. [Torque split and results](../benchmarks/results/case_coverage_supplement.json)

## Power ratios

Use the source analysis window 10 ≤ t < 20 s. Compute output power from the load-cell torque magnitude and measured output speed magnitude, each averaged over the window. Divide by commanded torque times commanded speed for the command-referenced ratio, or by mean voltage times mean current for the overall ratio. The command-referenced metric includes command tracking. The complete table retains the low-load ratios below the paper's approximate 60%–80% summary.

Fit a constant to 45 even-torque conditions (65.8%) and evaluate on the 40 odd-torque conditions within the trained torque range. RMSE is **7.49 percentage points** for the constant and **5.02 percentage points** for interpolation between adjacent even-torque points at the same speed. Five 1 N·m runs lie below the fitted range and retain their observed values. The comparison supports a table within the measured domain. Reverse power flow, regeneration and thermal behavior require additional data.

## Development priorities

The trial workflow now imports full time sequences and separates loading and unloading on both flanks. [Replay and acquisition template](torsion_trials.en.md)

1. **Define the torsion test contract and independent verification.** Record which end is locked, command and measured reaction torque, encoder polarity, loading and unloading segments, fixture compliance and trial ID. Compare complete repeated runs at matched conditions.
2. **Connect structural compliance with traceable boundary conditions.** Start with fixture, housing, carrier and pin support. Verify the condensed flexibility against a new run under the same torque window. Individual planet and contact verification requires dedicated observables.
3. **Add a bounded torque–speed efficiency table.** Retain the electrical measurement definition, power-flow direction and valid domain. Use complete held-out conditions and reject extrapolation. Separate motor, electronics and gearbox losses before fitting a thermal model.

## Reproduce

Run from the project root. The first download is about 19 MB. Inputs are checked against the pinned revision and SHA-256. Omit `--fetch` to use a populated cache. Append `--plots` for bilingual PNG, SVG and PDF figures with CJK font support.

```bash
python -m examples.compact_sspg_benchmark --source-dir output/compact_source --fetch --output output/compact_result
```

[Source manifest](../benchmarks/reference/compact_sspg/source.json) · [Editable model inputs](../benchmarks/reference/compact_sspg/model_input.json) · [Summary](../benchmarks/results/compact_sspg/summary.json) · [Matched torsion points](../benchmarks/results/compact_sspg/torsion_points.csv) · [Efficiency condition table](../benchmarks/results/compact_sspg/efficiency_conditions.csv)
