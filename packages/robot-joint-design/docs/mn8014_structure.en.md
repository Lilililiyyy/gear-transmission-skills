# MN8014 structural design and coupling for two face widths

[中文](mn8014_structure.md) · [English](mn8014_structure.en.md)

See the [assembly and bearing seat study](mn8014_assembly.en.md) for the 20 mm tolerance stack and flexible-seat replay.

The 16 mm and 20 mm [independently sized candidates](requirements_design.en.md) use the same type of two-plate carrier, hollow output shaft, paired bearings and fixed-ring housing. Both retain 25/65/155 teeth, a 0.5 mm module, three planets, the original four duty segments and the original limits. The comparison uses the same member sections, material inputs, support assumptions and 80-phase × 25-strip mesh grid.

![Structural layouts, misalignment and tooth contact pressures](../examples/results/mn8014_structure/comparison_en.png)

## Structural layout

|Interface|Common design|
|---|---|
|Carrier|Two 3 mm aluminum-equivalent plates with 12 mm rim beams and 18 mm equivalent output-plate spokes. Three Ø14 mm steel ties are on a 29 mm radius, offset 60° from the planet centers|
|Planet pins|Ø6 mm with 1 mm clearance from each gear face to the plate. Pin support centroids are 21 or 25 mm apart, depending on face width|
|Output support|Hollow steel shaft, Ø20 mm outside and Ø8 mm bore. Two NSK 6704 bearings, 20 × 27 × 4 mm, at 5 mm center spacing. The gear-side bearing floats axially and the output-side bearing locates the shaft|
|Housing|Fixed at the motor-side mounting face. Aluminum-equivalent shell with a 4 mm wall and a 5 mm ring rim allowance. The bearing cover is treated as rigid across the corresponding housing sections|
|Nominal clearance|2.61 mm between a tie and the closest planet tip, 2.25 mm between the carrier outline and ring tip, and 0.475 mm radially between motor and housing|

Aluminum and steel have assumed moduli of 70 and 205 GPa. The radial bearing springs use 20 MN/m, and the locating bearing uses 12 MN/m axially. These preliminary spring values include an assumption about seat compliance. Each output bearing uses the catalog dynamic and static ratings of 1140 and 780 N. Axial forces are zero in the four duty segments. The motor and planet bearing inputs come from the independent sizing case. The gear midplane is the origin and `+z` points from the motor to the output. P1 lies at `+x`, and P2/P3 follow the right-hand convention about `+z`. The wrench is applied at each design's output face. Bearing locations come from the same axial stack definition. [Bearing catalog](https://www.nsk.com/content/dam/nsk/jp/ja/catalogs/pdf/bearings/3701.pdf)

## Structural feedback to the gear meshes

Three-dimensional Timoshenko beams represent the plates and ties, output shaft and housing. The ring follows its housing section and its cross-section is rigid. Each planet's tangential force `f_j` applies `f_j` at each of its two pin seats. The corresponding normal reaction and moment act at the ring. Bearing springs connect the shaft to the housing at their respective axial stations. The housing root is fixed. Setting output rotation about z to zero defines a gauge in which the transmitted output torque is balanced. The remaining five wrench components act at the output port. [Beam element formulation](https://icozct.tudelft.nl/TUD_CT/CM5/collegestof/files/notes.pdf)

With the path force-to-node load map `B`, constrained beam stiffness `K`, and imposed five-component load `W` mapped to beam nodes, the added path compliance is `Bᵀ K⁻¹ B` and the externally induced path gap is `Bᵀ K⁻¹ W`. The difference in transverse pin-seat displacements divided by the support span gives the planet axis slope. The relative planet-to-sun or planet-to-ring axis slope projected onto the loaded flank normal, times face width, gives the signed end-to-end gap for LTCA. A positive value opens the output-side edge. The force projections follow the active torque direction.

The coordination loop updates misalignment using its current planet forces, then solves local contact for both meshes. The path compliance carries the beam assembly's torsional deflection. Pin body flexibility continues to use the existing bending and shear calculation. The final beam reactions feed the output bearing checks. The structural stiffness in the table assumes equal planet loads from pure torque. The reported joint tangent stiffness freezes alignment and local rating parameters at the operating point.

## Matched-duty comparison

|Metric|16 mm|20 mm|
|---|---:|---:|
|Nominal envelope (mm)|Ø96.75 × 67.75|Ø96.75 × 71.75|
|Margin to 73 mm axial limit (mm)|5.25|1.25|
|Equal-share structural torsional stiffness (N·m/rad)|19,752|18,825|
|Minimum output tangent stiffness (N·m/rad)|4,681|5,018|
|Maximum angle budget (rad)|0.01000|0.00983|
|Maximum load share factor|1.048|1.044|
|Maximum static pin utilization (limit 1)|0.413|0.509|
|Peak tooth pressure (assumed limit 60 MPa)|61.64 MPa|56.29 MPa|
|Nominal assessment|Peak pressure exceeds limit|Passes configured checks|

Both peak pressures occur on the **P3 sun mesh during the +18 N·m drive segment**. Signed end-to-end gaps for that segment are listed below.

|Design and mesh (µm)|P1|P2|P3|
|---|---:|---:|---:|
|16 mm sun–planet|−11.09|−12.65|−9.78|
|16 mm planet–ring|−12.18|−11.80|−9.55|
|20 mm sun–planet|−12.95|−14.64|−12.03|
|20 mm planet–ring|−13.98|−13.94|−11.70|

The 20 mm design's longer pin and plate spans increase misalignment. Its wider effective face still reduces peak pressure by about 5.35 MPa and raises minimum joint tangent stiffness by about 7.2%. **Advance the 20 mm design** under the stated pressure criterion and check the 1.25 mm axial margin against a detailed tolerance stack.

Re-solving sharing and alignment at 18 ± 0.1 N·m with the other wrench components fixed gives central-difference output stiffnesses of 6614 and 6827 N·m/rad. These estimates update alignment and local rating with torque. The table reports the minimum frozen tangent stiffness across the full duty. Adding a 10 µm equivalent path gap at P1 in both torque directions gives peaks of 62.40 and 57.16 MPa, respectively, and preserves the selection outcome.

## Reproduce the analysis

```bash
python -m examples.mn8014_structure_comparison --output output/mn8014_structure --plots both
python -m examples.mn8014_structure_comparison --output output/mn8014_structure_gap --first-path-gap-um 10
python -m robot_joint examples/results/mn8014_structure/input_20mm.json --output output/mn8014_20mm
```

- [Dimensions and catalog references](../examples/mn8014_structure.json) · [Structural and check results](../examples/results/mn8014_structure/comparison.json) · [Alignment by duty and planet](../examples/results/mn8014_structure/planet_alignment.csv)
- [16 mm analysis input](../examples/results/mn8014_structure/input_16mm.json) · [16 mm layout coordinates](../examples/results/mn8014_structure/layout_16mm.json)
- [20 mm analysis input](../examples/results/mn8014_structure/input_20mm.json) · [20 mm layout coordinates](../examples/results/mn8014_structure/layout_20mm.json)

The analysis covers a stated carrier clocking, linear elasticity, small deformation and rigid connections. Evaluate three-dimensional pin-bore and tie-joint flexibility, additional moments from face-load eccentricity, ring ovalization, sun shaft tilt, bearing clearance and preload separately. The pressure allowable retains its preliminary assumption. Prototype acceptance still needs material and tooth-root fatigue data, detailed fits and joints, bearing seat stiffness, geometric tolerances, and measured torsion and temperature.
