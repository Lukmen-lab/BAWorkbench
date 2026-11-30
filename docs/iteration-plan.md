# Major iteration plan

The tracked repository, For_Github, started at version 0.1.0 and commit
89241fe719a105d378bb071c5adb9e19e266571c. The development branch is
workbench/extensible-generation. The surrounding research workspace and its
historical data are outside this branch.

1. Split Streamlit into three workspaces and persist preferences. Exercise navigation, curation and restart.
2. Add a separate atom-identified molecular registry and an exact-site template engine. Keep the validated predefined batch engine as a regression reference. Connect custom results to inspection and exports.
3. Evaluate pinned offline editor artifacts and their notices before bundling anything. Exercise stereochemical round trips if an editor meets the redistribution requirements.
4. Re-run chemical, UI and persistence tests. Audit dependency artifacts, verify source installation and document any open release gates.

The baseline had 104 passing tests on Windows with Python 3.11, RDKit 2026.03.2 and Streamlit 1.58.0.
In broad mode across all predefined reactants at maximum DP 5, the generator
emitted 1,783 candidates, zero invalid products and 16 excluded partners.
The SHA-256 for the sorted compact JSON projection of candidate ID, isomeric
SMILES, formula, formal charge, modified position and site validation status
was b9ffddcb4a3bf0cfd7a27894bc57a733143a05d61b9dac2c88bd0f5223f41249.
