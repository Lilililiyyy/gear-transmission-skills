# Robot Joint Design documentation

[Project home](../README.en.md) · [中文文档](index.md)

## Start a design

- Prepare material data, loads, installation conditions and acceptance criteria. [Practical joint design workflow](practical_workflow.en.md)
- Screen gear candidates against ratio, duty and packaging limits, then export the selected design. [Requirements-driven sizing](requirements_design.en.md)
- Call Python functions and look up input fields, units and outputs. [API and data contract](api.en.md)

## Worked examples

- Derive loads from a pendulum trajectory and analyze the 6:1 joint's drivetrain, supports and motor performance. [DFKI pendulum case](examples.en.md)
- Reverse the order of two planetary stages and compare path loads, contact pressure, and packaging inside the rotor. [Two-stage NGW design](two_stage_ngw.en.md)

### MN8014 design case

1. Screen gear candidates for a 7.2:1 ratio, an 18 N·m peak duty point and a specified installation envelope. [Requirements-driven sizing](requirements_design.en.md#independent-mn8014-design-at-721)
2. Compare the carrier layouts for 16 mm and 20 mm face widths and calculate misalignment and load capacity. [Structural design and misalignment feedback](mn8014_structure.en.md)
3. Check the axial stack-up and thermal expansion, then include shared bearing-seat compliance. [Assembly stack-up and bearing seats](mn8014_assembly.en.md)
4. Record 20 mm design measurements using the template, assess acceptance and rerun the four duty segments. [As-built inspection and synthetic cases](mn8014_as_built.en.md)

## Models and engineering checks

- [Models and equations](model.en.md) · [Design criteria and engineering boundaries](design_review.en.md)
- [Gear contact analysis](contact_patterns.en.md) · [Planet pins and bearings](planet_support.en.md) · [Regenerative DC bus](dc_bus.en.md)
- [Design margins and finite scenarios](design_envelope.en.md) · [Figure guide](figures.en.md)

## Benchmarks and test data

- Compare single-mesh geometry, strength, transmission error, stiffness and pressure. [MASTA benchmark and data inventory](validation.en.md)
- Reproduce published joint measurements for backlash, locked-output torsion and efficiency. [COMPAct hardware benchmark](compact_sspg.en.md)
- Calibrate bidirectional torque–angle data, correct for fixture compliance and verify loading and unloading branches on held-out trials. [Static torsion calibration](torsion_calibration.en.md) · [Whole-trial verification](torsion_trials.en.md)
- Compare module coverage, data sources and scope across the five engineering and benchmark cases. [Validation overview in the README](../README.en.md#engineering-case-studies-and-validation)

## Repository and maintenance

| Directory | Contents |
| --- | --- |
| [`robot_joint/`](../robot_joint/) | Joint modeling, sizing, engineering checks and exports |
| [`gear_contact/`](../gear_contact/) | Gear geometry, strength and contact solver |
| [`examples/`](../examples/) | Runnable inputs, scripts and worked results |
| [`benchmarks/`](../benchmarks/) | Numerical benchmarks and public hardware data |

[Version history](changelog.md#version-history) · [Roadmap](roadmap.md#roadmap) · [AGPL-3.0-only](../LICENSE) · [Third-party sources and dependencies](../THIRD_PARTY_NOTICES.md)
