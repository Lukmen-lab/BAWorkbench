# Changelog

All notable changes are documented here. The project follows semantic versioning.

## [Unreleased]

### Added

- Added Tryptamine to the built-in biogenic-amine partner registry, generating
  C24 bile-acid amides through its terminal primary amine while retaining the
  indole nitrogen.

### Changed

- Reorganized the Workbench sidebar into visibly separated loading, new
  generation, filtering, visualization, and export sections.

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
