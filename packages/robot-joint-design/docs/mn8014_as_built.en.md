# As-built inspection and duty replay for the 20 mm MN8014

[中文](mn8014_as_built.md) · [English](mn8014_as_built.en.md)

Use measured dimensions and uncertainty for an individual specimen to check overall length, local clearances, floating bearing engagement and gear face coverage. After dimensional acceptance, feed the measurement center values into the 20 mm flexible-seat model. Compare peak flank pressure, output torsional tangent stiffness and per-planet face misalignment across the original four duty segments. Dimensional inspection uses the 20 °C reference state. The [assembly stack study](mn8014_assembly.en.md) covers design corners for operating temperatures.

## Measure relative to the assembly datums

Motor mounting face **A** is zero and the positive direction points toward the output. **B** is the metal-to-metal housing and cover joint. **C** is the output-side face of the locating bearing outer ring. Use measurements from the same specimen and retain the specimen ID, measurement temperature and instrument or calibration record. Lengths and absolute measurement uncertainties are in mm.

|What to measure|Measurement reference|
|---|---|
|Motor, housing and cover|Motor projection from A, A to B, B to C, cover web and retainer thicknesses, and the effective floating bore length|
|Output shaft and bearing rings|Gear-side and output-side inner-ring widths, gear-side outer-ring width, spacer, shaft shoulder and output nose|
|Carrier plates and gears|Thickness of each carrier plate, clear distance between plates, planet and sun face widths, ring face width and its center distance from B|
|Signed offsets|Locating inner-ring output face relative to C (`locating_offset`), floating outer-ring center relative to its inner-ring center (`near_outer_offset`), and the planet and sun face centers relative to the chamber center (`planet_offset` and `sun_offset`). Positive values point toward the output|

Start with the [blank measurement template](../examples/mn8014_as_built/template.json) and fill in the specimen identifier and source. Leave unread dimensions as `null`. Use the dimension names in the [20 mm drawing input](../examples/mn8014_assembly.json). For a shimmed feature, enter the resulting installed position or spacing and retain its shim selection and measurement records. For planets and floating outer rings that can move axially, use clearance intervals that cover both ends of the installed travel and measurement error. The planets share face width and offset fields, so use intervals that cover all three planets for inspection. See the [20 mm assembly datums](mn8014_assembly.en.md#axial-stack-up) for the bearing and cover geometry.

|JSON field|Value|
|---|---|
|`schema_version`, `drawing_revision`, `datum_convention`|`1`, `mn8014_assembly_v0.8.1` and `MN8014_A_B_C_Z+`, respectively|
|`specimen_id`, `data_kind`, `source_ref`|Specimen identifier, data type and original record. Use `measured` for physical measurements and `synthetic` for acceptance examples|
|`measurement_temperature_c`, `reference_temperature_c`, `temperature_correction_ref`|Record the actual temperature and set the reference to 20. At 20 °C, set the correction reference to `null`. At other temperatures, normalize the dimensions and uncertainties to 20 °C before entry and cite the correction record|
|`dimensions`|Enter all 23 drawing dimensions. Each takes `value_mm` and a nonnegative `uncertainty_mm`, with optional `source_ref` for instrument, calibration or measurement provenance|

### Axial stops for each planet

Use drawing revision `mn8014_assembly_v0.8.1`. For each assembled planet, measure the position of its working-face center at both axial stops. Set zero at the chamber midplane between the inner faces of the carrier plates, with positive toward the output. Move the planet to the motor-side and output-side stops to record `zL` and `zR`, respectively. The signs follow the measured positions relative to the midplane. If measuring from a working-face edge, use the measured working face width to convert to the center and include the conversion and datum uncertainty for each stop. Refer the readings and their absolute uncertainties to 20 °C. [20 mm drawing input](../examples/mn8014_assembly.json)

|Planet|Motor-side stop `zL ± uL` (mm)|Output-side stop `zR ± uR` (mm)|Guide shims (side, ID, total thickness in mm)|Measurement record ID (instrument and calibration reference)|
|---|---:|---:|---|---|
|P1|—|—|—|—|
|P2|—|—|—|—|
|P3|—|—|—|—|

Use the same two readings for both checks on each planet. For axial travel `T = zR − zL`, check `T ± (uL + uR)` against **0.16–0.24 mm**. For the midpoint offset `M = (zL + zR)/2`, check `M ± (uL + uR)/2` against **±0.04 mm**. Pass when the entire interval is within the limits. Fail when the interval is disjoint from the allowed range. Remeasure when it overlaps the allowed range and crosses a limit.

After all three planets pass both checks, take the lowest motor-side lower bound `L = min(zL − uL)` and the highest output-side upper bound `H = max(zR + uR)`. Enter `(L + H)/2` and `(H − L)/2` as `dimensions.planet_offset.value_mm` and `uncertainty_mm`, respectively. Cite the stop record IDs in that entry's `source_ref`. The stack uses this envelope for clearance and face coverage checks. Its drawing range is **[−0.16, +0.16] mm**.

**Synthetic example (mm).** Both stop readings have an uncertainty of ±0.005 mm throughout.

- P1 has stops at −0.100 and +0.100. The travel interval [0.190, 0.210] and midpoint interval [−0.005, +0.005] both pass.
- P2 has stops at −0.050 and +0.150. The travel interval [0.190, 0.210] passes. The midpoint interval [+0.045, +0.055] fails.
- P3 has stops at −0.085 and +0.080. The travel interval [0.155, 0.175] crosses the lower limit and requires remeasurement. The midpoint interval [−0.0075, +0.0025] passes.

The combined stop envelope is [−0.105, +0.155] mm. Encoded as `planet_offset`, `value_mm = 0.025` and `uncertainty_mm = 0.130` lie within the drawing range. The individual records retain the failure for P2's midpoint and the remeasurement decision for P3. The specimen fails because of P2.

## Decide and replay

The center value plus or minus its absolute uncertainty defines a deterministic input interval. The calculation combines repeated terms for a dimension before propagating its interval. For example, A to B cancels when subtracting the carrier and cover positions in their clearance calculation. Checks that combine several closures use conservative intervals. Inspection applies the individual drawing tolerances, the 73 mm overall limit and the local functional closure limits.

|Decision|Meaning|
|---|---|
|Pass|The dimension intervals satisfy all applicable limits|
|Fail|At least one dimension interval is entirely on the nonconforming side. A local failure can occur within the overall envelope limit|
|Remeasure|A dimension is missing or at least one interval crosses a limit. A definite failure takes precedence|

After a pass, replay `forward`, `reverse`, `hold` and `backdrive`, with output torques of 18, −16, 10 and 7 N·m, respectively. Use the [0.8.1 nominal flexible-seat input](../examples/results/mn8014_assembly/nominal_flexible.json) as the comparison baseline. The four segment calculations use the measurement center values, a shared working face width for the three planets and the existing bearing seat model properties. Axial offsets contribute to clearance and face coverage checks. Dimensional interval acceptance and modeled duty results are reported separately.

## Three synthetic inputs

|Input|Dimensional decision|Controlling result and report|
|---|---|---|
|[Pass](../examples/mn8014_as_built/pass.json)|Pass|Overall length is 72.265–72.303 mm and motor-to-carrier clearance is 0.984–1.088 mm. [Four-segment replay](../examples/results/mn8014_as_built/pass/report.json)|
|[Local clearance failure](../examples/mn8014_as_built/interference.json)|Fail|Overall length is 72.265–72.303 mm and motor-to-carrier clearance is −0.298 to −0.194 mm. [Failure report](../examples/results/mn8014_as_built/interference/report.json)|
|[Borderline measurement](../examples/mn8014_as_built/remeasure.json)|Remeasure|A to B measures 61.329 ± 0.006 mm, crossing its 61.330 mm drawing upper limit. [Remeasurement report](../examples/results/mn8014_as_built/remeasure/report.json)|

These synthetic inputs exercise uncertainty propagation, inspection decisions and duty replay. For the passing case, the peak pressure is 56.392 MPa, 0.022 MPa above the nominal value of 56.370 MPa. Minimum output torsional tangent stiffness changes from 5017.59 to 5013.97 N·m/rad. The `delta_misalignment_m` fields in `replay.duties` contain the misalignment changes for each segment.

```bash
python -m examples.mn8014_as_built --measurement examples/mn8014_as_built/pass.json --output output/mn8014_as_built/pass
python -m examples.mn8014_as_built --measurement examples/mn8014_as_built/interference.json --output output/mn8014_as_built/interference
python -m examples.mn8014_as_built --measurement examples/mn8014_as_built/remeasure.json --output output/mn8014_as_built/remeasure
```

The `report.json` file in the output directory records dimension and closure decisions. A dimensional pass also includes `replay.joint_input` and the four-segment comparison against the nominal model. Exit code `0` indicates that dimensional and duty checks pass, `1` indicates a definite dimensional rejection or a failed duty check, `3` requests remeasurement, and `2` indicates an input or run error.
