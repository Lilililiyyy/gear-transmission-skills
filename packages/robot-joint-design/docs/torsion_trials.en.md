# Bidirectional torsion trials

[中文](torsion_trials.md) · [English](torsion_trials.en.md)

Keep each run in time order and treat positive loading, positive unloading, negative loading and negative unloading as separate branches. The [previous calibration interface](torsion_calibration.en.md) accepts selected loaded points. The trial workflow adds raw CSV mapping and test boundary metadata.

## Input

Copy the [two-run study template](../examples/torsion_trial_template/study.json) and its two CSVs. Map the existing CSV headers in the study configuration.

|Field|Convention|
|---|---|
|`time_s`|Strictly increasing time in s|
|`torque_n_m`|Signed output-referred torque in N·m, with explicit `torque_polarity` of +1 or −1|
|`input_encoder_rad` / `output_encoder_rad`|Unwrapped encoder angles in rad. Provide the moving-end encoder, and the locked-end encoder when available|
|`phase`|`loading`, `unloading`, `hold`, `transition`. Label actual reaction-torque records from control events or reviewed annotations|
|`trial_id`, `specimen_id`, `setup_id`, `angle_reference_id`|Complete trial, specimen, mounting setup and common angle reference identifiers|
|`locked_port`, `gear_ratio`, `encoder_polarity`|Locked end, positive reduction ratio and sign of each supplied encoder|
|`torque_source`, `data_kind`, `source_ref`|Measured reaction or command, bench or synthetic, and source record|
|`fixture_compliance_rad_per_n_m`, `fixture_calibration_ref`|Output-referred fixture compliance and calibration record. Use null for unknown fixture compliance and its reference|

The relative angle is `θin/i − θout` after applying encoder polarity. When the locked encoder is unavailable, its angle contribution is zero. If the fixture compliance is known, subtract `Cfixture·T`; zero requires a reference documenting previous correction or negligible fixture rotation. Check that fixture correction excludes rotation already captured by the second encoder. Document any torque conversion and sensor conventions in `source_ref`.

Use approach direction to label settled step-load points when they are intended for a loading or unloading fit. Other holds and reversals retain their own stage labels. The specified zero-torque band becomes transition data. Only a command-based sweep may infer stages from changes in torque magnitude. The audit also measures signed loading/unloading angle separation at identical torques on the same flank.

## Whole-run verification

- `audit` describes one trial and can use command torque or unknown fixture compliance.
- `fit` and `verification` require distinct runs and raw signals with matched setup, angle reference and known fixture compliance. Relabeling or shifting the time origin of the same signals does not form another run. Independence relies on the acquisition and source records.
- Loading and unloading each use the existing two-flank window fits. Each fit branch requires three distinct torque levels and each verification branch needs two within its trained range.

```bash
python -m robot_joint.torsion_trial_cli --study examples/torsion_trial_template/study.json --output output/torsion_trials
```

Run outputs include `summary.json`, `normalized.csv`, optional `fit_and_verification.csv`, and input/output hashes. Append `--plots en`, `zh` or `both` to plot the first audit or fit run. A threshold failure saves the results and exits with code 1. Input or computation failure exits with code 2. Synthetic verification demonstrates the workflow. Measured verification evaluates repeatability at the declared test boundary.

## Published specimen

The pinned COMPAct 7.2:1 trace yields the following results within the 2–18 N·m magnitude window, with 641 observations per branch.

|Direction|Loading stiffness (N·m/rad)|Unloading stiffness (N·m/rad)|
|---|---:|---:|
|Positive|166.2|489.5|
|Negative|187.4|460.8|

At +2.075 N·m, the loading/unloading difference is about **4.54°**. The separate no-load measurement is **0.5906°** and has its own test definition. Repeat the torque sweeps with synchronized reaction torque and independently characterized fixture compliance before assessing a structural or history-dependent model.

![Published torsion sweep and branch fit stiffness](../benchmarks/results/compact_torsion_trial/trial_en.png)

Use the source cache from the [hardware benchmark](compact_sspg.en.md) to replay the study:

```bash
python -m robot_joint.torsion_trial_cli --study benchmarks/reference/compact_sspg/torsion_trial_study.json --source-dir output/compact_source --output output/compact_trial --plots both
```

[Branch report](../benchmarks/results/compact_torsion_trial/summary.json) · [Pinned trial configuration](../benchmarks/reference/compact_sspg/torsion_trial_study.json)
