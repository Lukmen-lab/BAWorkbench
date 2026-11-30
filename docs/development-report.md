# BAWorkbench 0.2.0.dev0 development report

## Scope and architecture

The iteration was developed in For_Github on workbench/extensible-generation, starting from BAWorkbench 0.1.0 at 89241fe719a105d378bb071c5adb9e19e266571c. The initial source, predefined chemistry and historical results remain recoverable from that base and the surrounding workspace. The [iteration plan](iteration-plan.md) records the stage sequence and baseline.

- The Streamlit app now routes to Generation, Inspection and Export. Workspace modules display their own controls while sharing selected results, curation drafts, inspection filters and approval state.
- Molecular records, a separate SQLite registry and a mapped-SMARTS graph transformation engine extend the application without modifying the historical batch reaction code.
- A background worker handles generation. The targeted workflow reports progress by opportunity and supports cancellation between attempts.
- The targeted generator supplies the existing candidate schema, with provenance and mapped product fields added to its tables and JSON. Its outcome file distinguishes unique, duplicate, invalid, unsupported and execution-failure results.
- The source wheel contains a small example and a loopback-only Workbench launcher. Settings and user libraries are outside installation directories.

## Verification

132 tests passed on Windows 10 build 19045 using conda-forge Python 3.11.15, RDKit 2026.03.2, Streamlit 1.58.0 and SQLite 3.53.2.

| Area | What was exercised |
| --- | --- |
| Baseline and regression | 104 baseline tests passed. The full predefined broad-mode generation produced 1,783 candidates, zero invalid and 16 excluded. The post-change reference SHA-256 matched the initial digest b9ffddcb4a3bf0cfd7a27894bc57a733143a05d61b9dac2c88bd0f5223f41249. |
| Targeted chemistry | Tests covered invalid SMILES and products, both ester orientations and amides, sulfate and phosphate condensation, neutral/charged/isotopic structures, tetrahedral and alkene stereochemistry, conventional BA labels, exact approved sites, duplicate products and pathway correspondence. |
| Local persistence | Tests covered immediate writes, fresh Workbench sessions, spaces and Unicode, unavailable UNC path strings, malformed settings, settings reset with a custom library, SQLite history and backup/restore, immediate process exit after commit, and a generated product registered with its stable atom IDs. |
| GUI | Streamlit interaction tests covered workspace navigation, curation draft preservation and retaining approvals until the site selection changed. A Windows browser test verified numbered depictions, zoom, selection of O:3, narrowing from two opportunities to one, stale approval reset, and exactly one product opening in Inspection with a provenance panel. |
| Packaging and licensing | Built a clean source archive and pure-Python wheel. Installed the wheel offline with existing dependencies on Windows and loaded the eight-row example outside the checkout. The installed engine generated the expected amide. The archives contained the expected notices and excluded local research files. See the [build guide](build.md), [license audit](../LICENSE_AUDIT.md), [notices](../THIRD_PARTY_NOTICES.md), and [SBOM](../release/baworkbench.cdx.json). The SBOM conformed to the official CycloneDX 1.6 schema with 59 component references and no dangling dependency references. |

## Limits and outstanding work

- Point-and-click molecular drawing remains incomplete. Exact pinned Ketcher, JSME and Kekule.js artifacts were inspected. Their bundled dependencies and chemistry round trips require additional work before adopting an editor. Local SMILES and MOL input share the registration pipeline.
- The six targeted templates preserve defined stereo and screen neutral reactive groups. Explicit stereochemical inversion, creation commands, and charged-product rules need further template work. Specialized arginine, glycoside, glucan and carbonyl chemistry remains available in predefined batch generation.
- Interactive 3D uses the existing remote browser library, now pinned and integrity-checked. Conformer generation and SDF export operate locally. Offline 3D browser rendering is an open item.
- Browser window position and screen dimensions are browser-managed. The app persists its active workspace and configurable panel sizes. Real disconnected network shares and network-filesystem locking need deployment testing.
- SQLite schema version 1 is the first released-format implementation in this branch. Tests verify rejection of unrecognized data; a version-to-version migration needs a subsequent supported schema. SQLite backups require a destination filesystem with compatible hard-link support.
- Standalone application and installer packaging, native dependency redistribution, and editor round-trip certification remain open. The Python wheel is the verified preview distribution path.

## Implemented with limited verification

Generation cancellation is cooperative between approvals. Sustained cancellation and load tests for the 100,000-opportunity limit remain to be run. The browser test exercised targeted generation and core inspection. Interactive 3D rendering after the JavaScript pin, tests on macOS/Linux, and setup_env.bat in a clean Windows environment remain open.

## Source map

| Area | Main modules and artifacts |
| --- | --- |
| Shared UI and workspaces | app.py, generation_workspace.py, targeted_workspace.py, inspection_workspace.py, export_workspace.py |
| Registration and persistence | molecules.py, molecular_library.py, library_ui.py, preferences.py |
| Atom interaction, generation and export | molecule_viewer.py, reaction_templates.py, selected_generation.py, generation_jobs.py, generator and Workbench export modules |
| Tests and examples | test_extensible_generation.py, test_workbench_app_interactions.py, test_workbench_preferences.py, and [worked examples](../examples/targeted_workflow.md) |
| Release documents | README, changelog, storage/architecture/template guides, audit, third-party notices, and release dependency inventory |

The next release work is to reproduce a minimal editor build with an attributable asset list, verify stereochemistry round trips against the local RDKit identity pipeline, then audit and test whatever standalone package will be distributed.
