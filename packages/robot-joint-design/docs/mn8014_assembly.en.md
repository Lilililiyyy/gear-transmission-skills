# Assembly stack-up and bearing seat feedback for the 20 mm MN8014

[中文](mn8014_assembly.md) · [English](mn8014_assembly.en.md)

The 20 mm [structural candidate](mn8014_structure.en.md) had a nominal length of 71.75 mm. With the proposed tolerances and temperature ranges, its worst motor-to-carrier clearance is −0.138 mm. Moving the housing cover datum 0.50 mm toward the output and relocating the ring and sun accordingly gives a **72.25 mm** nominal length and a **72.549 mm** upper bound. The resulting margin to the 73 mm installation limit is **0.451 mm**.

![Axial stack-up, bearing seat compliance and pressure](../examples/results/mn8014_assembly/assembly_en.png)

## Axial stack-up

Datum **A** is the motor mounting face and the positive axis points toward the output. **B** is the metal-to-metal housing and cover joint. **C** is the output-side face of the locating bearing outer ring. Assemble and inspect the signed locating inner-ring offset **e** from C. Both inner rings are fixed on the shaft. The gear-side outer ring floats axially in its bore and the output-side outer ring is located with a seat shoulder and retainer. The 3 mm cover web starts at B and occupies the same axial interval as part of the gear-side bearing, radially outside the sleeve.

|Dimension or station|Nominal (mm)|Proposed drawing or inspection range (mm)|
|---|---:|---:|
|A to B|61.250|61.170–61.330|
|B to C|9.000|8.960–9.040|
|Locating inner-ring outboard face offset e from C|0|−0.080–0.080|
|Locating inner-ring outboard face to output face|2.000|1.950–2.050|
|Motor projection from A|31.500|31.300–31.700|
|Inside distance between carrier plates|22.000|21.950–22.050|
|Carrier plate thickness, each|3.000|2.960–3.040|
|Bearing inner-ring widths, each|4.000|3.880–4.000|
|Inner-ring spacer|1.000|0.970–1.030|
|Shoulder from gear-side inner ring to carrier plate exterior|0.750|0.710–0.790|

The output station sums A to B, B to C, e and the output nose length. For the motor gap, work back from the locating inner-ring outboard face, subtract the two inner-ring widths, spacer, shoulder, both plates, planet chamber and motor projection. Shared datums cancel in relative dimensions. A to B, for example, cancels out of the cover-to-carrier gap.

The tolerances are proposed machining and incoming inspection requirements at 20 °C. Housing, rotating assembly, motor and gears each have a 0–30 K rise range. Within a group, each dimension uses the same temperature rise and its specified expansion coefficient. The calculation enumerates thermal endpoints, preserves shared terms, and selects manufacturing endpoints by coefficient sign. Operating offsets controlled by assembly or shims enter as directly inspectable requirements. Verify actual bearing fits and internal clearance for the supplied rings, materials and temperatures. [NSK fits and clearance](https://www.nsk.com/tools-resources/abc-bearings/fits-and-internal-clearance/)

|Closure|Calculated minimum (mm)|Design minimum (mm)|
|---|---:|---:|
|Motor to rotating carrier|0.362|0.250|
|Carrier to stationary cover|0.314|0.250|
|Output nose past locating bearing retainer|0.569|0.400|
|Clearance from floating ring to end of its seat|0.486|0.200|
|Axial overlap of floating outer ring and bore|3.737|3.600|
|Sun to carrier plate|0.179|0.100|
|Minimum ring overhang beyond planet working face|0.099|0|
|Minimum sun overhang beyond planet working face|0.125|0|

The sun and ring face widths are 21.1 and 21.8 mm, respectively, to cover the 20 mm planet face. Select guide shims to give 0.16–0.24 mm of total planet axial travel and keep the mid-travel position within ±0.04 mm of the chamber midplane. Shim the sun within ±0.20 mm of that plane. The contact analysis uses the actual effective planet face width, which is 19.92 mm at the reanalyzed tolerance corners.

## Cover and shared bearing sleeve

The aluminum-equivalent cover has six 8 mm wide spokes, 3 mm axial thickness and a shared sleeve with 27 mm bore and 36 mm outside diameter. The housing-side support radius is 45.5 mm. Three-dimensional Timoshenko beam elements represent the spokes and sleeve. Condense the fixed-perimeter model to five bearing outer-ring translations in the order gear-side (x,y), output-side (x,y,z). The floating ring is axially released. Add the rolling-element compliance to this matrix and assemble it into the main structural model, retaining the interaction between the two stations. [Beam stiffness formulation](https://icozct.tudelft.nl/TUD_CT/CM5/collegestof/files/notes.pdf)

The nominal radial seat compliance is **5.27 and 18.21 nm/N** on the two diagonal entries, with a **6.31 nm/N** cross term in the same direction. With assumed rolling-element radial stiffness of 20 MN/m, the combined single-station stiffnesses are **18.09 and 14.66 MN/m**. Applying an equal and opposite radial force pair gives **225.5 N·m/rad** of rocking stiffness, compared with 250.0 N·m/rad with a rigid seat. The largest outer-ring displacement component relative to the cover perimeter in the four duty segments is **0.595 µm**. Rocking stiffness and output-axis torsion are evaluated separately.

|Matched four-segment duty, 80 phases × 25 strips|Peak flank pressure (MPa)|Minimum output torsional tangent stiffness (N·m/rad)|Maximum absolute face misalignment (µm)|
|---|---:|---:|---:|
|Revised nominal geometry with rigid seat|56.29|5018|14.64|
|Revised nominal geometry with flexible seat|56.37|5018|15.10|
|Minimum motor gap corner with 19.92 mm effective width|56.37|5016|14.78|
|Maximum envelope corner with 19.92 mm effective width|56.45|5007|15.05|
|Minimum motor gap corner with 10 MN/m bearing radial stiffness|56.70|5016|15.86|

All listed reanalyses pass the configured numerical checks. Peak pressure is at most 56.70 MPa against the assumed 60 MPa limit. The stack bounds cover the declared ranges, and the load analysis covers the listed deterministic cases. Local bore ovalization, fastened cover joint compliance, actual bearing clearance and preload, and tooth-root fatigue require dedicated models or physical tests. The 0.451 mm axial margin uses the metal-to-metal joint, retainer and output face as boundaries. Dimension any fasteners, couplers or seals that project beyond this envelope.

## Reproduce and inspect

```bash
python -m examples.mn8014_assembly_review --output output/mn8014_assembly --plots both
python -m robot_joint examples/results/mn8014_assembly/nominal_flexible.json --output output/mn8014_nominal
```

- [Drawing, tolerance and thermal inputs](../examples/mn8014_assembly.json) · [Axial station coordinates](../examples/results/mn8014_assembly/station_coordinates.csv)
- [Stack equations and governing corners](../examples/results/mn8014_assembly/axial_stack.json) · [Seat matrices, reactions, misalignment and checks](../examples/results/mn8014_assembly/coupled_results.json)
- [Nominal flexible seat](../examples/results/mn8014_assembly/nominal_flexible.json) · [Maximum envelope input](../examples/results/mn8014_assembly/maximum_envelope.json) · [Reduced bearing stiffness input](../examples/results/mn8014_assembly/reduced_rolling_stiffness.json)
