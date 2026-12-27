# C05 Two-stage NGW joint layout and ratio split

[Project home](../README.en.md#c05) · [中文](two_stage_ngw.md) · [Editable inputs](../examples/two_stage_ngw.json) · [Results](../examples/results/two_stage_ngw/summary.json)

Two gearsets give the same reduction and output torque in either order. Which order better suits the joint? Start with the ideal comparison, then use one set of assumed material and support properties to see whether unequal sharing changes the choice. Finally, check radial space for a first stage inside the rotor.

The source is Archer 阿彻, *机器人关节双级 NGW 传动的构型与速比分配* (机刃智纪, 12 December 2026). Figure 2 and Table 9 describe the ideal 20:1 example. Table 3 records teardown dimensions, while §2.4 proposes an embedded variant. This project draws the figures from calculated results. The article outlines test methods in §5.3 and reports no prototype tests. The input records the PDF's SHA-256.

## Capability assessment

| Design task | Existing capability | Coverage and limits in this case |
| --- | --- | --- |
| Layout and geometry | Single-stage concentricity, assembly, adjacency, and undercut screens | Check both stages separately and screen the necessary conditions for continuous ring teeth. Profile shifts, internal mesh interference, and cutter clearance need detailed geometry. |
| Speed, torque, and ratio split | Single-stage kinematics and a joint input with one gearset | The added steady-state calculation joins the two stages rigidly under motoring power flow. Both efficiencies can be specified. The Table 9 replay uses unity. |
| Load sharing and contact | Single-stage path compliance and loaded tooth contact analysis (LTCA) for both meshes | Solve each stage at its own carrier torque using assumed material, crowning, stiffness, and errors. |
| Bearings and thin structures | Single-stage pins, carrier, and bearing seats | Check nominal radial space. A joint solution for the interstage bearing, connection, cantilevered ring, and shared housing remains open. |
| System performance and tests | Single-stage duty, losses, temperature, regeneration, and bench analysis | Detailed design needs both stages' inertias, bidirectional losses, impact spectrum, thermal boundaries, and measurements. Use these results for preliminary selection. |

## 1. Define the duty and power path

Run from the repository root. The first command produces the numerical results. With plotting dependencies installed, the second run also writes PNG, SVG, and PDF in both languages.

```bash
python -m examples.two_stage_ngw --output output/c05
python -m pip install -e ".[plots]"
python -m examples.two_stage_ngw --input examples/two_stage_ngw.json --output output/c05 --plots both
```

Edit `stages_A` in a copy of the input to try other gearsets. Design B reverses their order automatically. The file uses m, rad, and N·m. This guide displays mm, degrees, and N·m. Omit `contact_demo` to run only the nominal comparison and geometry checks. Read the results in `output/c05/summary.json`.

Both rings are held against rotation. The motor drives sun S₁, carrier H₁ drives sun S₂ through a rigid connection, and carrier H₂ delivers the output. The carriers rotate independently. Compound planets on one carrier require different kinematic constraints.

![Pitch circles, tooth counts and torque transfer in the two orders](../examples/results/two_stage_ngw/en/01_layout.png)

**Choose the overall reduction first.** Given continuous and peak motor and joint torque limits, follow Eqs. (5)–(6). Take the larger of the continuous and peak values of `joint torque / (overall efficiency × motor torque)` as the lower bound. The speed ceiling is `maximum motor speed / maximum joint speed`. The article supplies a target of 20:1 without a motor rating set. Both orders reflect the same rotor inertia of 400 Jₘ to the output. The intermediate components' contribution depends on the second-stage ratio.

## 2. Check each gearset and its assembly

Both stages have a 1 mm module and three equally spaced planets. Tooth counts are sun / planet / ring. For standard zero-shift spur gears, require `Zr = Zs + 2Zp` and an integer assembly index `(Zs + Zr)/N`. The adjacent tip clearance `2a sin(π/N) − m(Zp + 2)` must be positive.

| Teeth | Ratio | Center distance a | Assembly index | Adjacent tip clearance |
| --- | ---: | ---: | ---: | ---: |
| 18 / 27 / 72 | 5 | 22.5 mm | 30 | 9.971 mm |
| 24 / 24 / 72 | 4 | 24.0 mm | 32 | 15.569 mm |

**Choose a ring layout.** Both rings have 72 teeth, a 1 mm module, and an assumed 20° pressure angle. These nominal parameters allow consideration of a continuous tooth section. The carriers need different pin circles of Ø45 and Ø48 mm. Check long-tooth machining and heat distortion for a continuous ring, register concentricity for separate rings, and cutter runout space for two tooth sections in one body. Cost comparisons require tooling, yield, and rework data at equal production volume.

## 3. Transfer torque and compare path loads

For each stage `i = 1 + Zr/Zs`. In steady motoring, `T₂ = η₁ i₁ Tₘ` and `T_out = η₂ i₂ T₂`. The nominal tangential force per path at the second sun is `Ft₂ = 2 |T₂| / (N₂ ds₂)` with diameters in m and torque in N·m. Table 9 sets motor torque to 1 N·m and both efficiencies to 1. Under these assumptions Eq. (7) gives the independent check `2 |Tₘ| (i_total − i₁) / (N₂ dr₂)`.

| Table 9 comparison | A, 5 × 4 | B, 4 × 5 |
| --- | ---: | ---: |
| Interstage torque | 5 N·m | 4 N·m |
| Stage 2 sun / planet pitch diameters | 24 / 24 mm | 18 / 27 mm |
| Stage 2 nominal tangential force per path | 138.89 N | 148.15 N |
| Output torque | 20 N·m | 20 N·m |

A reduces the nominal stage 2 path force by 6.25% and raises interstage torque by 25%. At equal bearing OD and equal planet dedendum, A leaves 1.5 mm less radial rim thickness. Check bearing OD, root diameter, and the required rim thickness before choosing A.

![Stage 2 path loads, planet size and load sharing crossover](../examples/results/two_stage_ngw/en/02_tradeoff.png)

## 4. Revisit the choice with load sharing and tooth contact

Define `K = maximum path force / mean path force`. Here `Fmax,A / Fmax,B = 0.9375 × K_A/K_B`. When `K_A/K_B > 16/15`, A has the higher maximum path load. This threshold applies to the gearsets and conditions above.

**Synthetic extension.** The source omits face width, material, support stiffness, and microgeometry for Table 9. Both designs use an assumed 8 mm face width, 20° pressure angle, 210 GPa Young's modulus, and 0.30 Poisson ratio. Each mating flank has 1 μm of edge relief from lead crowning, with ideal axis alignment. Pin tangential stiffness, sun radial stiffness, and initial mesh stiffness are each 10⁸ N/m. Each mesh uses 64 phases and 25 face strips. The contact iteration updates the mesh stiffness.

The symmetric runs give equal sharing. Keep B symmetric and change only the equivalent tangential path gaps for planets 1, 2, and 3 of A's second stage to 0, 1.5, and 1.5 μm. Each path combines the two meshes.

| Stage 2 condition | Tangential forces / N | K | Maximum / N |
| --- | --- | ---: | ---: |
| A symmetric | 138.89 / 138.89 / 138.89 | 1.000 | 138.89 |
| B symmetric | 148.15 / 148.15 / 148.15 | 1.000 | 148.15 |
| A with assumed deviations | 152.63 / 132.02 / 132.02 | 1.099 | 152.63 |

A now exceeds B's peak by 3.03%. Resolving the reversal requires per-planet measurements. The same total output torque can mask different sharing. The `synthetic_contact` section records path forces, per-planet peak pressures for both meshes, convergence, and torque residuals.

![Stage 2 tooth passage pressures for the two symmetric synthetic cases](../examples/results/two_stage_ngw/en/03_contact.png)

The plots show planet 1 in the symmetric runs. The vertical coordinate follows the sun on the left and the planet on the right. All four panels use one pressure scale. The internal mesh governs the peak for A, the external mesh for B. These local model peaks depend on material, microgeometry, and discretization. Fatigue assessment requires allowables, a duty spectrum, and rating factors. [Contact plot definitions](contact_patterns.en.md)

For a sensitivity check, change `contact_demo.phases` and `strips` from 64 × 25 to 128 × 49 and choose a separate output directory. Each of the four symmetric stage 2 peaks changed by less than 0.2 MPa. A's perturbed maximum changed from 152.63 N to 152.61 N.

## 5. Check the embedded layout and published gearsets

**G1 knee records and proposed embedded layout.** Table 3 lists 16/20/56 teeth and 6.5 mm face width in stage 1, then 12/18/48 teeth and 8 mm in stage 2. Each has four planets. The article proposes fitting stage 1 inside the rotor with a fixed ring cantilevered from the output side. The module and hub dimensions below are assumptions for that proposal.

![Nominal radial space between the first ring and rotor hub](../examples/results/two_stage_ngw/en/04_embedded.png)

| Item | Stage 1 | Stage 2 |
| --- | ---: | ---: |
| Assumed module | 0.6 mm | 1.2 mm |
| Ring pitch diameter | 33.6 mm | 57.6 mm |
| Center distance / adjacent tip clearance | 10.8 / 2.074 mm | 18.0 / 1.456 mm |
| Assembly index / ratio | 18 / 4.5 | 15 / 5 |

The ratio is 22.5:1 and the teeth require distinct sections. At 1 mm module the first ring pitch diameter alone is 56 mm, exceeding the assumed 41.6 mm bore. At 0.6 mm module and a 40 mm ring OD, the nominal radial gap is 0.8 mm. Account for tolerances, eccentricity, support deflection, and differential thermal expansion before assessing clearance in service. Both 16- and 12-tooth suns trigger the 20° standard full-depth zero-shift undercut screen. Detailed contact design requires cutter data, profile shifts, and working center distances.

**Other source checks.** For the lower-leg records in Table 2, 18/14/60 and 16/20/60 would require 46 and 56 ring teeth for concentric zero-shift geometry. Both records list 60. Retain the separate-ring layout as a reference and exclude those tooth counts from the zero-shift analysis.

The exoskeleton in Table 6 uses 24/38/100 and 24/28/80 teeth, four planets each, 0.5/0.8 mm modules and 5/8 mm face widths. The center distances are 15.5/20.8 mm and the ring pitch diameters are 50/64 mm. The planetary stages give 22.3889:1. The original paper reports about 47.3:1 overall with a 2.11:1 input chain and allows radial float of the rings. This check covers planetary geometry only. [Nandor et al., §2.2.3 and Table 1](https://www.mdpi.com/2076-0825/10/9/203)

## 6. Move from selection to a prototype

1. Specify both gear profiles, bearing ODs, rim dimensions, and the interstage interface. With profile shift, check concentricity using the two working center distances.
2. Measure path gaps, pin-position errors, and interstage bearing stiffness. Recheck rotor clearance and main-bearing overturning moments under tolerances, operating temperatures, and load.
3. Match mounting stiffness, lubrication, temperature, and output duty. Synchronize torque and speed measurements at motor, interstage, and output shafts. Measure individual pin reactions and separate backlash from elastic twist at specified reversal loads. Temperature rise, impact, and life need independent tests.

See the [Python interface](api.en.md#two-stage-ngw) for a parameterized example with losses.
