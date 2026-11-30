# Reaction templates for targeted generation

A template declares two reactant SMARTS queries, persistent-site bindings and an exact set of post-match graph edits. The GUI reads additional templates through **Settings → Additional reaction template file**. No GUI change is required to expose a validated template. The provided [example](../examples/targeted_templates.yaml) defines an independent amide template for testing.

A file contains schema_version 1 and a templates sequence. Each entry has these fields.

| Field | Meaning |
| --- | --- |
| template_id and version | Stable template identity and revision. Increase the version when the meaning changes. |
| name and description | User-facing reaction name and connectivity transformation. |
| core_group and modifier_group | Functional-group labels. |
| core_smarts and modifier_smarts | RDKit SMARTS. Use globally unique positive map numbers for atoms you want bound to the opportunity. Map every edited atom. Unmapped context atoms influence matching without becoming edit targets. |
| bond_edits | Rows of [map A, map B, expected bond, replacement bond]. A null order means no bond. Supported orders are single, double and triple. Delete every bond to a leaving atom explicitly. |
| leaving_atoms | Map labels of atoms removed when they are disconnected by the specified edits. |
| hydrogen_losses | Map labels on retained atoms that lose a virtual or bracket hydrogen. The engine refuses a loss if the required H is unavailable in that representation. |
| stereo_rule | Currently preserve. Defined tetrahedral configurations, supported double-bond configurations and enhanced stereo groups must survive the edit. |
| rationale and limitations | Chemical rationale and scope visible during review. |

Matching retains distinct map bindings for equivalent and nonequivalent sites. At generation time the engine verifies the exact molecule ID, revision, structure digest, match, and bond preconditions for each approved row. It does not invoke an unconstrained product enumerator. Rejected and duplicate attempts are recorded in reaction_outcomes.json. Canonical isomeric identity is used for deduplication. Each pathway has its own mapped product SMILES, so the atom correspondence remains interpretable even when symmetry leads to one deduplicated structure.

The included targeted reactions model neutral amide or ester connectivity in both orientations and sulfate or phosphate esterification with an explicit acid modifier. The predefined batch path retains glycosylation, stereochemical assumptions for saccharide products, defined glucan fragments, arginine-specific amides and reactive carbonyl products. Those families are not single-site templates in the targeted engine. Templates do not predict conditions, kinetics, chemical yield, or biological feasibility.

For a new template, test both reactive and incompatible groups, equivalent and nonequivalent sites, exact selection, atom conservation, expected formula, formal charge, stereochemistry, and invalid-product behavior. Protect existing outputs with the regression suite. To add distributed predefined molecules, follow [extending.md](extending.md) and include explicit conventional atom maps for any new bile-acid position claims.
