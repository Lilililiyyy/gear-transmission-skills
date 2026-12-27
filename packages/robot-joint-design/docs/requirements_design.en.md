# Design a single-stage planetary joint from requirements

[中文](requirements_design.md) · [English](requirements_design.en.md)

Supply the ratio, duty cycle, installation space, module options and material inputs. The solver generates candidates with different tooth counts, planet counts and face widths. Candidates that meet the assembly and space constraints are evaluated under the same duty cycle for both gear meshes, pins, bearings, output accuracy, drive and thermal performance. The selected design includes the exact input needed to reproduce the analysis.

## Design inputs and selection

|Input group|Contents|
|---|---|
|`search`|Target ratio and absolute tolerance, integer sun and planet tooth ranges, equally spaced planet counts, modules, effective face widths and pressure angle|
|`package`|Overall diameter and axial length limits, motor dimensions, output support envelope, housing and rim allowances, bores, minimum wall and planet gap, minimum transverse contact ratio and blank density|
|`analysis`|Duty segments and six-component wrenches, mesh materials and modifications, load sharing, serial structural support, motor, thermal network, electronics, bearings and precision, using the [joint analysis API](api.en.md)|
|`required_checks`|Checks that must produce a result. Any configured failure rejects a candidate. Missing required results leave it unresolved|
|`rank_by` · `maximum_evaluations`|Ranking order and full-analysis budget. Metrics are compared in sequence after rounding SI values to 12 decimal places. Ties use generation order|

For fixed ring, sun input and carrier output, the zero-shift spur gear geometry satisfies `z_r = z_s + 2 z_p`, with ratio `i = 1 + z_r/z_s`. The solver enumerates integer tooth counts using rational ratio bounds, then checks the equal-spacing condition of integer `(z_s + z_r)/N_p`, adjacent planet tip circles, external-gear undercut, nominal transverse contact ratio and wall thickness at the bores. The overall diameter is the maximum of the motor, ring and output support envelopes. The axial allowance sums motor length, face width and the reserve for other parts. Cylindrical blank mass serves as a ranking metric.

With `planet_support`, the pin span follows each candidate's face width and end allowance. The bending and shear stiffness feeds back into load sharing. The specified loaded pin width must fit within the planet face. See the [planet support model](planet_support.en.md) for the simply supported pin assumptions. Candidates sharing a ratio use the same motor precheck and are evaluated individually for gear contact, pins, bearings and output accuracy.

The search stops at the first passing candidate in the specified finite grid. `ranking_confirmed` is false if a higher-ranked candidate did not converge or could not complete a required check. A run with no selection and unresolved checks or an exhausted analysis budget returns `inconclusive`. In Python, `rating_for_stage(stage)` can supply candidate-specific rating factors and allowables for both meshes. Designers provide the material, factors and manufacturing assumptions. Flank pressure, tooth-root fatigue and assembly life each require their own acceptance criteria.

## Independent MN8014 design at 7.2:1

This case uses a motor envelope of Ø87.8 × 31.5 mm, a target ratio of 7.2 ± 0.04 and an installation allowance of Ø112 × 73 mm. The duty includes +18 N·m at +30 rpm, reverse drive, holding and backdrive. The motor constant, equivalent resistance, thermal network, efficiencies, gear material and 60 MPa pressure limit are screening assumptions. The candidate planet bearing is the HK 0608 drawn-cup needle bearing, 6 × 10 × 8 mm, one per planet, with basic dynamic and static ratings of 2.01 and 1.73 kN. The minimum static safety factor is 3, per the catalog. A 12 mm planet bore leaves radial space for the bearing and a sleeve. Use of the catalog ratings is conditional on a suitable hardened pin raceway, an adequately supported bearing seat, appropriate fits, working clearance and lubrication. [MN8014 catalog](https://store.tmotor.com/product/mn8014-motor-antigravity-type.html) · [Needle bearing catalog, pp. 81–82](https://www.skf.com/binaries/pub12/Images/0901d196803e7d9e-Catalogue---Needle-roller-bearings-06003-EN_tcm_12-271146.pdf)

Of 288 combinations, 12 pass the geometry, envelope and motor prechecks. Seven undergo full analysis in rank order. The first six exceed the peak pressure limit. The selection has three planets, 25/65/155 teeth, a 0.5 mm module and a 16 mm effective face width. Its pin pitch circle is Ø45 mm, adjacent planet tip gap is 5.47 mm, and nominal joint envelope is Ø96.75 × 63.5 mm. Estimated gear blank mass is 79.86 g.

![Flank and structural margins of the MN8014 design](../examples/results/mn8014_design/design_en.png)

|Review case|Peak pressure (MPa)|Minimum output stiffness (N·m/rad)|Maximum angle budget (rad)|Result|
|---|---:|---:|---:|---|
|Nominal, 48 mesh phases × 17 face strips|58.52|427.96|0.04822|Pass|
|Add 10 µm to the first path gap in both torque directions|59.33|427.94|0.04829|Pass|
|Reduce structural stiffness from 460 to 368 N·m/rad|58.52|347.20|0.05800|Stiffness and angle limits exceeded|
|Target 420 N·m/rad with the same 10 µm gap|59.33|393.11|0.05202|Pass|

The angle limit is 0.053 rad and minimum total output stiffness is 350 N·m/rad. Mesh refinement increases nominal peak pressure by 0.64 MPa. With the path gap, the pressure margin is 0.67 MPa, the maximum load share factor is 1.0615, and the minimum static planet bearing safety factor is 6.31. A further refinement to 80 phases × 25 face strips gives 59.27 MPa for the 420 N·m/rad target with a path gap, and the checks still pass. These results cover the listed duties and discrete scenarios. General assembly tolerances and material allowables require separate evidence.

A diagonal structural stiffness matrix and the absence of a structure-to-mesh alignment map allow the structural stiffness requirement to be calculated for this example. For each segment, use path stiffness `K_path`, elastic path twist `θ_path`, and the fixed backlash, encoder and assembly contribution `θ_fixed`. The angle constraint requires `K_z ≥ |T|/(θ_limit − θ_fixed − |θ_path|)`. The tangent stiffness constraint requires `K_z ≥ 1/(1/K_min − 1/K_path)`. In the stated gap case, positive peak torque governs with a minimum of 410.60 N·m/rad for the angle limit. Reanalysis passes at a provisional structural target of 420 N·m/rad. Evaluate this requirement at the same output port and exclude compliance already counted in the gear paths.

The comparison reads the published COMPAct geometry after selecting the independent design. The reference also has 25/65/155 teeth, a 0.5 mm module and three planets. Its published face width is about 22.13 mm versus 16 mm in the independent design. The hardware torsion and efficiency measurements retain their original test boundaries in the separate [hardware benchmark](compact_sspg.en.md).

At the same 420 N·m/rad structural stiffness and path gap, a 20 mm option with the same tooth counts gives peak pressure of 53.05 MPa on the 80 × 25 grid. It increases the pressure margin from 0.73 to 6.95 MPa, the axial allowance from 63.5 to 67.5 mm and estimated gear blank mass by 19.97 g. The pin span rises from 21 to 25 mm and its bending and shear stiffness is recalculated. This comparison quantifies the packaging cost of more pressure margin. Each layout still needs its own structural compliance analysis.

## Reproduce and use the outputs

Run from the repository root. The basic install runs the search. Bilingual figures use the `[plots]` extra and a CJK font.

```bash
python -m robot_joint.requirements_design_cli examples/mn8014_design_requirements.json --output output/mn8014_design
python -m examples.mn8014_design_review --design-dir output/mn8014_design --output output/mn8014_review --plots both
```

The installed `robot-joint-design` command uses the same interface. Use `--full-selected` to export the full contact arrays of the selected design. Exit code 0 indicates a selection, 1 indicates no selection, and 2 indicates an input or calculation error.

- [Requirements](../examples/mn8014_design_requirements.json) · [Candidate table](../examples/results/mn8014_design/candidates.csv) · [Selection](../examples/results/mn8014_design/selection.json)
- [Selected analysis input](../examples/results/mn8014_design/selected_input.json) · [Margins and governing locations](../examples/results/mn8014_design/selected_margins.json) · [Refinement, sensitivity and structural target](../examples/results/mn8014_design/review.json)
- [Radial and axial allowances](../examples/results/mn8014_design/assembly_envelope.json) · [CAD parameters](../examples/results/mn8014_design/cad_parameters.json) · [BOM](../examples/results/mn8014_design/bom.csv) · [Layout](../examples/results/mn8014_design/layout.svg)

Detailed design still needs motor-to-sun attachment, output bearing selection and load paths, ring and housing sections, carrier deflection and bearing sleeve fits. Specify tooth roots, material processes, lubrication and tolerances before manufacturing. Assess fatigue and verify torsion, backlash and temperature with independent test runs. The exports provide parameters and a reference layout for preliminary engineering.
