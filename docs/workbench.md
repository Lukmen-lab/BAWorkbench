# Architecture and Workbench workflows

The local [Streamlit app](../ba_conjugate_workbench/app.py) binds three workspaces to one browser session. Navigation preserves loaded candidates, current selections, inspection filters, curation drafts, and approvals while their reactants and site selections stay the same. Curation and generated run files remain available on disk. The local launcher binds to the loopback interface.

| Workspace | Use |
| --- | --- |
| Generation | Select searchable predefined or user entries. Paste SMILES or a MOL connection table, validate it, inspect the molecular depiction, and optionally register. Select atoms and groups, preview an opportunity, and approve the individual site rows. The separate predefined batch view runs the established BA generator. |
| Inspection | Load a run folder, TSV, CSV, or JSON. Filter and sort, select a candidate, examine formula, mass and provenance, draw an RDKit 2D depiction, generate a computational 3D conformer, and save curation. Explicitly register the selected product as a new core or modifier. |
| Export | Choose the selected, visible or curated candidate scope and export table, docking SMILES, SDF, metadata, or Boltz ligand YAML. Set the curation directory in Settings. |

In Generation, numbered labels refer to persistent atom IDs within a particular molecule revision. Conventional bile acid positions such as C-3 appear alongside the corresponding stable identifiers in the atom selector. Click an atom to toggle it or use the multi-select for keyboard access. The viewer supports zoom controls, Ctrl + mouse wheel zoom and dragging from blank space to pan. Explicitly entered hydrogen atoms have persistent IDs. Added display hydrogens receive view-only numbers.

Clearing atom and group selections searches all sites. A selection on one reactant constrains only that role. Selecting on both constrains both. Multiple selected atoms or groups on a reactant match a site that overlaps any selected atom. Changes to the reactant mapping, selected site, or enabled channels require a new approval. A single valid reactant can show potential channels.

The numbered depiction, molecular registration, matching and generation are local. The optional interactive 3D viewer fetches a pinned 3Dmol.js asset. RDKit calculates 3D conformers locally, and SDF export works without that asset. A computed conformer is a model and does not establish an experimentally observed structure.

## Code boundaries

- [Molecular records](../ba_conjugate_generator/molecules.py) parse, sanitize, canonicalize, label and serialize reactants. The same preparation path consumes parsed SMILES or a MOL connection table.
- [Template matching and execution](../ba_conjugate_generator/reaction_templates.py) resolve mapped SMARTS to stable IDs, then execute the approved edits on only that binding.
- [Selected generation](../ba_conjugate_generator/selected_generation.py) records outcomes and merges identical stereochemical products while retaining individual pathway snapshots and atom correspondence.
- [Molecular library](../ba_conjugate_generator/molecular_library.py) commits immutable user revisions in SQLite. [Preferences](../ba_conjugate_workbench/preferences.py) store application settings independently.
- The original [batch generator](../ba_conjugate_generator/generator.py) remains available from Generation and the CLI. Existing predefined mapped bile acid templates, candidate tables, curation state, and validated channels use their established workflow.

See the [record and backup guide](storage.md), [template guide](reaction-templates.md), and [worked example](../examples/targeted_workflow.md).
