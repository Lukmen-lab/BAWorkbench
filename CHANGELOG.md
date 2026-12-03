# Changelog

All notable changes are documented here. The project follows semantic versioning.

## [Unreleased]

## [0.2.2]

- Fixed Workbench tests to locate the application by absolute path with Streamlit 1.68.

## [0.2.1]

- Expanded the default library to 24 bile acid cores, added L-ornithine, and provided 5β-cholane as a scaffold reference.
- Added bulk selection and deselection to Workbench lists and included both attachment sites in generated candidate names.
- Updated the Windows output picker to accept new folder names and added an overwrite confirmation for selected generation.

## [0.2.0]

### Extensible Workbench

- Added a previous-run loading workspace and native operating-system file and folder browsers for loading results and choosing paths.
- Separated molecule registration and library maintenance into the **Add new core/modifier** workspace.
- Renamed Generation to **Generate conjugations** and displayed conventional C3, C7, C12, and C24 labels on bile-acid core drawings.
- Added visible multi-selection for reactants and controls for all established predefined reaction channels.
- Moved candidate curation and filtering into Export and retained saved curation fields when reopening results.
- Fixed the Windows launcher to find the existing Miniforge environment and run the source checkout directly.
- Added fixed Generation, Inspection, and Export navigation, persistent settings, and configurable panel sizes.
- Added local SQLite molecular libraries, SMILES and MOL registration, immutable revisions, backups, and confirmed deletion.
- Added numbered 2D atom selection, automatic and constrained discovery, six exact-site reaction templates, explicit approvals, and background targeted generation.
- Preserved deduplicated reaction pathways, atom correspondence, and validation results in the selected-generation exports.
- Added a Boltz ligand YAML export and corrected SMILES escaping in YAML. Made a small example available from installed wheels.
- Assessed three graphical editors. Point-and-click integration remains pending redistribution and scientific verification.

### Added

- Added Tryptamine to the built-in biogenic-amine partner registry, generating
  C24 bile-acid amides through its terminal primary amine while retaining the
  indole nitrogen.

### Changed

- Reorganized the Workbench sidebar into visibly separated loading, new
  generation, filtering, export, and visualization sections.

### Fixed

- Corrected glucan/exopolysaccharide fragment assembly so DP2-DP5 are defined,
  distinct linear (1->6)-linked glucose oligomers instead of failed valence-five
  bond attempts that silently fell back to DP1.
- Deferred RDKit sanitization until covalent products are complete, preventing
  transient leaving-group intermediates from introducing persistent radicals
  and hydrogen-deficient formulas.
- Replaced deprecated Streamlit `components.html` structure embeds with
  `st.iframe`.
- Added regression coverage for DP1-DP5 structure identity and molecular
  formulas.

### Regeneration note

Candidate exports produced by v0.1.0 should be regenerated when they include
glucan/exopolysaccharide fragments or glycosidic products. Corrected structures,
formulas, masses, and structure-derived candidate identifiers may differ.

## [0.1.0] - 2026-10-05

Initial public alpha release.

- Added seven bile-acid cores and mapped reaction-site validation.
- Added covalent candidate generation, exact-mass/adduct metadata, QC tables, and docking exports.
- Included unmodified bile acids as reference candidates.
- Added explicit arginine attachment-site models and removed default cystine duplication.
- Added the Streamlit review/curation Workbench and graceful shutdown control.
- Added cross-platform setup, tests, CI, citation metadata, and public documentation.
