# License audit

## Distribution under review

BAWorkbench 0.2.0.dev0 source and its pure-Python wheel are MIT-licensed. The wheel includes project Python, the project's numbered-viewer JavaScript and CSS, and an eight-row sample generated from the versioned project data. The source archive also includes original molecular definitions and examples. No external molecular-editor code, WASM, font files, or icon files were added to BAWorkbench artifacts.

The [pinned inventory](release/dependency-inventory.json) records the observed Windows 10 x64 conda/Python 3.11 environment at the Python distribution level. It identifies direct and resolved transitive Python dependencies, upstream sources, declared licenses, license-file locations, and runtime, test, and build scope. The [runtime pins](release/requirements-win-py311.lock) are version constraints for this platform. The [CycloneDX SBOM](release/baworkbench.cdx.json) includes this Python graph, CPython, SQLite, and the pinned remote 3D viewer. Rebuild the inventory after changing platforms or dependencies.

| Component | Version or scope | Distribution and obligations |
| --- | --- | --- |
| BAWorkbench, molecular definitions, reaction templates, examples, and local viewer | 0.2.0.dev0 | Project MIT license. Preserve its copyright and license text. |
| CPython, SQLite and browser | CPython 3.11.15 and SQLite 3.53.2 in the observed conda environment | Interpreter and browser are separately installed. A bundled interpreter requires the full PSF and applicable third-party notices. SQLite core is public domain. |
| RDKit and its native libraries | 2026.03.2 | RDKit's source is BSD-3-Clause. Conda and wheel builds can carry different native libraries and InChI builds. Audit linked DLLs and upstream notices before bundling any of them. |
| Streamlit and browser assets | 1.58.0 | Apache-2.0 project. Its installed frontend supplies JS, UI icons and fonts. Audit the actual frontend asset and npm bill of materials, source notices and font terms before redistributing the Streamlit artifact inside a standalone product. The observed environment omits a Streamlit license file in its Python dist-info listing. |
| NumPy, pandas, PyArrow, Pillow, and other dependencies | Exact versions in inventory | Preserve applicable copyright, license, and NOTICE files when redistributing dependency artifacts. The inventory labels package metadata and does not conclude the licenses of all linked native libraries, codec build options, or other files in dependency artifacts. |
| 3Dmol.js | 2.5.5 | Existing view loads from a pinned jsDelivr URL, checked against the npm artifact with SHA-384 SRI. No library code is placed inside the BAWorkbench wheel. Its upstream BSD-3-Clause license identifies incorporated code. |
| Setuptools, wheel, pip, pytest | Exact versions in inventory | Build or test dependencies. The BAWorkbench wheel does not carry their binaries or source. |

The observed conda environment is useful for Windows verification. Python distribution metadata and the installed package inventory do not establish the complete license obligations of every compiled or minified file inside different PyPI and conda artifacts. The project wheel can be installed into separately managed environments. A standalone executable, installer, or bundled dependency archive needs a separate artifact-level review. Sources include the [RDKit license](https://github.com/rdkit/rdkit/blob/master/license.txt), [Streamlit license](https://github.com/streamlit/streamlit/blob/1.58.0/LICENSE), [CPython license](https://docs.python.org/3/license.html), [SQLite copyright](https://sqlite.org/copyright.html), and [3Dmol.js release](https://www.npmjs.com/package/3dmol/v/2.5.5).

## Graphical editor assessment

| Candidate | Inspected npm build and findings | Decision |
| --- | --- | --- |
| Ketcher standalone 3.21.0 with Indigo 1.49.0 | Apache-2.0 top-level. The tagged NOTICE lists LGPL-2.1 and MPL-1.0 among third-party terms. The tarballs ship Indigo workers and WASM, including separate rendering and no-render paths. The published notices and inspected tarball manifests do not establish an exhaustive mapping from each license to the no-render build. | No Ketcher binaries or dependencies are distributed. A future build needs reproducible compiler inputs, precise component attribution and a defensible list of exclusions. [Standalone manifest](https://raw.githubusercontent.com/epam/ketcher/v3.21.0/packages/ketcher-standalone/package.json) · [Tagged NOTICE](https://raw.githubusercontent.com/epam/ketcher/v3.21.0/NOTICE) · [No-render build change](https://github.com/epam/ketcher/pull/5212) |
| JSME 2024.4.29 | BSD-3-Clause top-level. The 67-entry npm package ships generated GWT browser bundles and deferred chunks with no license text in the tarball. The upstream notice identifies Apache Harmony, GWT, GWT libraries, OpenChemLib, InChI 1.05, and Emscripten. The exact versions and linked code for several components are unspecified. InChI's release-family terms require their own review. An upstream report also identifies a stereochemistry export issue that needs reproduction and evaluation. | No JSME package files are distributed. A stripped or rebuilt artifact needs source and notice reconciliation, then isotope, charge and stereo round trips. [License and dependencies](https://raw.githubusercontent.com/jsme-editor/jsme-editor.github.io/main/dist/license.txt) · [InChI Trust licensing history](https://www.inchi-trust.org/technical-faq/) · [Stereo report](https://github.com/jsme-editor/jsme-editor.github.io/issues/58) |
| Kekule.js 1.0.4 | MIT top-level. The published bundle includes optional Open Babel, Indigo, and InChI WASM alongside the core composer. Composer-only bundling without the optional engines appears possible. The exact subset, third-party notices, and stereo round-trip behavior would need independent verification. | No Kekule.js package files are distributed. [Kekule.js source](https://github.com/partridgejiang/Kekule.js) · [Package](https://www.npmjs.com/package/kekule/v/1.0.4) |

SHA-256 checksums of the inspected registry archives:

| Artifact | SHA-256 |
| --- | --- |
| ketcher-standalone-3.21.0.tgz | 0384e47646419005f6df4c4bb819fffc6cfa19fe51b7bcfbfe391eef6e76c807 |
| indigo-ketcher-1.49.0.tgz | 797147dcec2c638e6ba1b0135668a6727255e1a8b233709947c8e09adaafb092 |
| jsme-editor-2024.4.29.tgz | 9a4e86eaec0dd065c00b290cec8404e9523174e6c2aeb980f99de02d3ccae63b |
| kekule-1.0.4.tgz | 161aeec995019d5e8b5306732e0953aad06664dbf4e73f79c8f1004952d54d38 |
| 3dmol-2.5.5.tgz | 26d91c5036d4efe78fc032c22cb692fea92bbb3cb1e65d20bf3869673fb3d8f5 |

Point-and-click drawing remains unresolved. Local SMILES and MOL registration, depiction, reaction matching, generation, and exports work with locally installed dependencies. Interactive 3D display still uses a remote asset. Conformer calculation and SDF export run locally.
