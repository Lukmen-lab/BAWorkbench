# Example workflows

## Select one hydroxyl on a custom scaffold

1. Open **Add new core/modifier** and enter **Stereospecified 1,2-propanediol** as a core name with SMILES C[C@H](O)CO. Name a modifier **Acetic acid** with SMILES CC(=O)O. Register either or both to reuse them after restart.
2. Open **Generate conjugations** and select the registered molecules. The two propanediol hydroxyl sites yield separate acylation opportunities. Click O:3 in the core viewer. Verify that exactly one opportunity remains. Select the checkbox for that site combination.
3. Choose a new output folder such as outputs/approved_diol. Click **Generate Selected Modifications**.
4. Inspect the expected structure C[C@H](OC(=O)C)CO, with one unmodified hydroxyl. Review the pathway, formula C5H10O3 and stereo validation.
5. Export the selected candidate as docking SMILES, metadata JSON, SDF or Boltz ligand YAML. Use **Register selected product** to make the product available in later sessions.

## Check stereochemistry and same-structure pathways

- Paste CC(O)CO to obtain an unspecified stereochemistry warning. Review it before acknowledging registration. Explicit C[C@H](O)CO and C[C@@H](O)CO are distinct library identities.
- Use OCCO as a symmetric core and CC(=O)O as modifier. Approving both hydroxyl pathways yields one product with two provenance entries and separate exact-site mappings.
- Paste [13CH3][NH3+] as a modifier to inspect preservation of an isotope and formal charge. The neutral amine template requires a compatible neutral reactive group.
- Load a supported V2000 or V3000 connection table using **MOL block** input. Review the stereo diagnostics and numbered 2D graph before registering.

## Generate a conventional bile acid batch

Open **Generate conjugations → Predefined bile acid reactions**. Choose CA and LCA, primary docking mode, and a fresh output folder. Inspect the unmodified reference molecules and Taurine C24 amides. The original mapped bile acid numbering and CLI workflow are also available.
