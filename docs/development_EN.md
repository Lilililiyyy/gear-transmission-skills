# Development, kernel integration, and validation

[简体中文](development.md)

This library maintains agent workflows and access to computational capabilities. Independent projects maintain models, algorithms, complete APIs, and examples. The currently integrated projects are [Cylindrical Gear LTCA](https://github.com/Lilililiyyy/Cylindrical-Gear-LTCA), [Bevel Gear Design](https://github.com/Lilililiyyy/Bevel-Gear-Design), and [Robot Joint Design](https://github.com/Lilililiyyy/robot-joint-design).

## Versions and releases

The library has one public version, maintained only in the root `pyproject.toml` under `project.version`. Skills ship with the library and have no independent version in `SKILL.md`. Runtime versions come from distribution metadata. Kernels keep their own versions, pinned commits and file hashes in the existing snapshot manifests; both README skill tables display those versions automatically.

After changing the library version or synchronizing a kernel:

```bash
python scripts/release.py --sync
python scripts/release.py --check
```

`--sync` updates the project marker, Codex and Claude plugin manifests, and kernel version columns in both bilingual four-column README skill tables; capability descriptions remain maintained in each language table. Both READMEs display the released library version via the GitHub Release badge instead of separate version sections or status columns. Pinned commits and file hashes remain authoritative in the snapshot manifests and release notes. All kernel synchronization scripts call this tool automatically. `--check` performs a read-only check, and CI additionally runs `--check-installed` to verify installed metadata and imported versions.

Use patch increments for compatible fixes and minor increments for new skills, interfaces or features. During `0.x`, incompatible changes also increment the minor version and document migration. Establish `1.0.0` when the public interface is stable, then use major increments for incompatible changes. Kernel updates explain whether numerical results change and which validation applies.

Successful main-branch CI creates `vX.Y.Z` and a bilingual GitHub Release from the exact verified commit. Existing releases are preserved; a tag pointing elsewhere stops publication. Historical acceptance versions and hashes remain intact.

## Code ownership

| Location | Responsibility |
|---|---|
| `skills/<skill-name>/` | Task triggers, workflows, resources, and deliverables |
| `src/gear_transmission/` | Explicit unit conversion, input validation, function invocation, reports, and independent reruns |
| `packages/cylindrical-gear-ltca/` | Byte-preserved snapshot of the cylindrical LTCA kernel (0.5.0) |
| `packages/bevel-gear-design/` | Byte-preserved snapshot of the bevel gear design kernel (0.10.0); see `bevel-source-map.json` |
| `packages/robot-joint-design/` | Byte-preserved snapshot of the NGW robot joint kernel (0.8.2, sharing `gear_contact`); see `robot-joint-source-map.json` |
| `tests/` | Automated checks for input adaptation, raw arrays, failure states, and recomputation |
| `evaluations/` | Scenario lists, actual acceptance records, and independent agent-use records |

New code documentation and diagnostics use Chinese; user-facing entry documentation is maintained in Chinese and English. Original functions, protocol fields, units, and indices are retained. Skill scripts and workflows call the kernel without reimplementing its formulas.

## Adding a skill

Define the user task, required inputs, computational entry point, and acceptance criteria before creating `skills/<skill-name>/SKILL.md`. Use lowercase letters, digits, and hyphens in names, with a description that states when the skill applies.

Add resources as required:

```text
skills/<skill-name>/
├─ SKILL.md          # Required: name, trigger description, and essential workflow
├─ agents/           # Optional: agent presentation and invocation metadata
├─ scripts/          # Optional: repeatable executable helpers
├─ references/       # Optional: inputs, outputs, units, and conditional procedures
└─ assets/           # Optional: example inputs and output templates
```

Keep the entry point concise and move conditional details into references. State dependencies, model selection, missing-input handling, and failure behavior. Installing skill files must not be described as installing all computational dependencies.

Validate an explicit request first, then extend evaluation to implicit activation, clarification of missing information, and out-of-scope tasks. State the actual status in the README catalog; empty directories or placeholder skills do not establish an integration.

## Updating a computational kernel

Snapshot identity is stored in [kernel_snapshot.json](../src/gear_transmission/kernel_snapshot.json). Function, file-hash, and line mappings are recorded in [source-map.json](source-map.json). When the source project contains uncommitted changes, its commit identifier is background context; snapshot hashes identify the actual files.

Make algorithm changes in the independent project first, then explicitly update the integrated snapshot, mappings, and acceptance records. Preserve formulas, data layouts, units, signs, and branches. Continued upstream development does not automatically replace an accepted snapshot, and formulas should not be maintained in two locations simultaneously.

The README skill tables show the integrated versions; snapshot manifests identify the exact source commits and files. Ordinary cases and benchmarks share the upstream `gear_contact/contact_display.py` implementation. Historical records retain their original versions and identities.

From the library root, with the actual upstream checkout path:

```bash
python scripts/sync_ltca_snapshot.py --source ../cylindrical-gear-ltca
python scripts/sync_ltca_snapshot.py --source ../cylindrical-gear-ltca --check
```

The source checkout must be clean. The script maintains the complete runtime inventory, source bytes, hashes, and function locations; `--check` verifies them without writing. After syncing, reinstall and verify ordinary requests, the complete case, source comparisons, reruns, and the wheel. Copying new plotting files alone does not connect their entry points to the Skill.

The wheel's `gear_ltca_snapshot` resource package preserves the original project layout so its case scripts can execute directly. Its kernel copy and the public `gear_contact` package are built from the same snapshot source and both verified. See the [0.3.0 full synchronization record](../evaluations/full-sync-0.3.0.json).

See the [kernel snapshot README](../packages/cylindrical-gear-ltca/README.md) for integration details. Consult the independent project for models and complete interfaces. The bundled [model documentation](../packages/cylindrical-gear-ltca/docs/model.md) and [API documentation](../packages/cylindrical-gear-ltca/docs/api.md), currently in Chinese, correspond to the integrated version.

## Local checks

Run in the installed environment:

```bash
python -m unittest discover -s tests -v
```

Existing checks cover unit conversion, duplicate inputs, material and geometry types, internal helical meshing, ISO settings, zero load, output protection, solver failures, raw arrays, and independent reruns. Add behavior-focused checks when changing the input protocol or computational calls; ordinary documentation changes require link and command checks.

Execute new or modified scripts. Complex skills should also be evaluated by an independent agent using realistic requests. [scenarios.json](../evaluations/scenarios.json) lists evaluation scenarios; a listed scenario is not evidence that it has been executed.

## Initial acceptance

Actual records are in [acceptance.json](../evaluations/acceptance.json) and [forward-test.json](../evaluations/forward-test.json):

| Check | Recorded result |
|---|---|
| Computational workflow checks | 14 passed |
| Installation checks | 9 passed; complete resources, updates, read-only verification, edit protection, and Git fast-forward |
| Selected spur benchmark against the original project | 22 raw arrays identical |
| Independent single-condition rerun | 22 raw arrays passed |
| Independent rerun of 3 candidates × 3 conditions | 198 raw arrays passed |
| Independent agent using a different helical input | Actual invocation, plotting, and 22-array rerun passed |
| Execution and recomputation after wheel installation | Passed |
| Remote CI | Four Windows / Linux × Python 3.10 / 3.11 configurations passed; see the [CI record](../evaluations/ci.json) |

Record execution completion, solver termination criteria, numerical reproducibility, spatial / phase convergence, original-component response accuracy, and physical testing separately. Unperformed validation remains unverified. Check whether independent-project model changes or validation conclusions apply to the integrated snapshot and operating conditions.

## Repository conventions

The repository separates skill entry points, workflow adapters, independent computational-kernel snapshots, tests, and acceptance records. Keep skill entry points concise; place conditional details in references, repeatable helpers in scripts, and example inputs or output templates in assets. Computational algorithms are maintained by their corresponding kernel projects, while the integration layer handles parameter adaptation, unit conversion, invocation, and result delivery.
