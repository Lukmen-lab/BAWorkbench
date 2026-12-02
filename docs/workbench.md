# Architecture and Workbench workflows

The local [Streamlit app](../ba_conjugate_workbench/app.py) binds five workspaces to one browser session. Navigation preserves loaded candidates, current selections, inspection filters, curation drafts, and approvals while their reactants and site selections stay the same. Curation and generated run files remain available on disk. The local launcher binds to the loopback interface.

| Workspace | Use |
| --- | --- |
| Generate conjugations | Select searchable predefined or user entries, choose atoms and groups, preview an opportunity, and approve the individual site rows. The separate predefined batch view runs the established BA generator. Molecule design and library editing are kept in their own workspace. |
| Add new core/modifier | Paste SMILES or a MOL connection table, validate and inspect it, register new molecules, create revisions, duplicate predefined entries, delete user entries, and back up or import the reusable library. |
| Load conjugations from previous run | Discover run folders or use the operating system's native browser to choose folders and candidate TSV, CSV, or JSON files anywhere on mounted storage. A successful load opens Inspection. |
| Inspection | Sort candidates, select a row, examine formula, mass and provenance, draw an RDKit 2D depiction, and generate a computational 3D conformer. Explicitly register the selected product as a new core or modifier. |
| Export | Filter by core, partner, chemistry, masses, review flags, curation status, or reviewer. Save curation status and notes, then choose the selected, filtered, or curated scope for export. |

In **Generate conjugations**, click any path in **Settings** to browse local files or folders. Small reactant lists show inline checkboxes. Longer lists open in a searchable picker. The summary shows up to nine selected names with a **+N more selected** control for the rest. The 2D viewer focuses one selected molecule per role while discovery checks all selected pairs. Use **Add new core/modifier** whenever a molecule must be created or edited.

The **Predefined bile acid reactions** workflow exposes the established C24 amide and ester, O-acylation, O-glycoside, glucan fragment, sulfate, phosphate, and reactive carbonyl channels.

In **Generate conjugations**, persistent atom IDs continue to track reaction provenance internally. For recognized bile-acid cores, the 2D viewer and atom selector display conventional C:3, C:7, C:12, and C:24 labels and show only the element symbol on other atoms. Other molecule types retain their persistent atom numbers. Click an atom to toggle it or use the multi-select for keyboard access. The viewer supports zoom controls, Ctrl + mouse wheel zoom and dragging from blank space to pan. Explicitly entered hydrogen atoms have persistent IDs. Added display hydrogens receive view-only numbers.

Clearing atom and group selections searches all sites. A selection on one reactant constrains only that role. Selecting on both constrains both. Multiple selected atoms or groups on a reactant match a site that overlaps any selected atom. Changes to the reactant mapping, selected site, or enabled channels require a new approval. A single valid reactant can show potential channels.

The numbered depiction, molecular registration, matching and generation are local. The optional interactive 3D viewer fetches a pinned 3Dmol.js asset. RDKit calculates 3D conformers locally, and SDF export works without that asset. A computed conformer is a model and does not establish an experimentally observed structure.

## Code boundaries

- [Molecular records](../ba_conjugate_generator/molecules.py) parse, sanitize, canonicalize, label and serialize reactants. The same preparation path consumes parsed SMILES or a MOL connection table.
- [Template matching and execution](../ba_conjugate_generator/reaction_templates.py) resolve mapped SMARTS to stable IDs, then execute the approved edits on only that binding.
- [Selected generation](../ba_conjugate_generator/selected_generation.py) records outcomes and merges identical stereochemical products while retaining individual pathway snapshots and atom correspondence.
- [Molecular library](../ba_conjugate_generator/molecular_library.py) commits immutable user revisions in SQLite. [Preferences](../ba_conjugate_workbench/preferences.py) store application settings independently.
- The original [batch generator](../ba_conjugate_generator/generator.py) remains available from **Generate conjugations** and the CLI. Existing predefined mapped bile acid templates, candidate tables, curation state, and validated channels use their established workflow.

See the [record and backup guide](storage.md), [template guide](reaction-templates.md), and [worked example](../examples/targeted_workflow.md).
