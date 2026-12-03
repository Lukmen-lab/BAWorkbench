# Proposed bile acid cores and L-ornithine

Supplied SMILES were parsed with RDKit and compared with PubChem using molecular formula and stereochemical InChIKey. The table gives the reference SMILES used for the default library update. 5β-cholane is available as a scaffold reference in **Add new core/modifier**.

| Requested entry | PubChem CID | Reference formula | Reference InChIKey | Reference isomeric SMILES | Supplied SMILES check |
| --- | --- | --- | --- | --- | --- |
| 3-oxo-LCA | [5283906](https://pubchem.ncbi.nlm.nih.gov/compound/5283906) | `C24H38O3` | `KIQFUORWRVZTHT-OPTMKGCMSA-N` | `C[C@H](CCC(=O)O)[C@H]1CC[C@@H]2[C@@]1(CC[C@H]3[C@H]2CC[C@H]4[C@@]3(CCC(=O)C4)C)C` | Missing stereocenter |
| 7-oxo-LCA | [444262](https://pubchem.ncbi.nlm.nih.gov/compound/444262) | `C24H38O4` | `DXOCDBGWDZAYRQ-AURDAFMXSA-N` | `C[C@H](CCC(=O)O)[C@H]1CC[C@@H]2[C@@]1(CC[C@H]3[C@H]2C(=O)C[C@H]4[C@@]3(CC[C@H](C4)O)C)C` | Matches; CID corrected |
| 12-oxo-LCA | [3080612](https://pubchem.ncbi.nlm.nih.gov/compound/3080612) | `C24H38O4` | `CVNYHSDFZXHMMJ-VPUMZWJWSA-N` | `C[C@H](CCC(=O)O)[C@H]1CC[C@@H]2[C@@]1(C(=O)C[C@H]3[C@H]2CC[C@H]4[C@@]3(CC[C@H](C4)O)C)C` | Matches; CID corrected |
| 3-oxo-DCA | [160738](https://pubchem.ncbi.nlm.nih.gov/compound/160738) | `C24H38O4` | `WMUMZOAFCDOTRW-OVEHVULHSA-N` | `C[C@H](CCC(=O)O)[C@H]1CC[C@@H]2[C@@]1([C@H](C[C@H]3[C@H]2CC[C@H]4[C@@]3(CCC(=O)C4)C)O)C` | Matches; CAS cell date-formatted |
| 7-oxo-DCA | [188292](https://pubchem.ncbi.nlm.nih.gov/compound/188292) | `C24H38O5` | `RHCPKKNRWFXMAT-RRWYKFPJSA-N` | `C[C@H](CCC(=O)O)[C@H]1CC[C@@H]2[C@@]1([C@H](C[C@H]3[C@H]2C(=O)C[C@H]4[C@@]3(CC[C@H](C4)O)C)O)C` | Matches; CID corrected |
| 3,7-dioxo-LCA | [94192](https://pubchem.ncbi.nlm.nih.gov/compound/94192) | `C24H36O4` | `IOOKJGQHLHXYEF-FFFIEFPASA-N` | `C[C@H](CCC(=O)O)[C@H]1CC[C@@H]2[C@@]1(CC[C@H]3[C@H]2C(=O)C[C@H]4[C@@]3(CCC(=O)C4)C)C` | Matches; CID corrected |
| isoLCA | [164853](https://pubchem.ncbi.nlm.nih.gov/compound/164853) | `C24H40O3` | `SMEROWZSTRWXGI-WFVDQZAMSA-N` | `C[C@H](CCC(=O)O)[C@H]1CC[C@@H]2[C@@]1(CC[C@H]3[C@H]2CC[C@H]4[C@@]3(CC[C@@H](C4)O)C)C` | Matches |
| isoDCA | [160530](https://pubchem.ncbi.nlm.nih.gov/compound/160530) | `C24H40O4` | `KXGVEGMKQFWNSR-OFYXWCICSA-N` | `C[C@H](CCC(=O)O)[C@H]1CC[C@@H]2[C@@]1([C@H](C[C@H]3[C@H]2CC[C@H]4[C@@]3(CC[C@@H](C4)O)C)O)C` | Matches |
| isoCDCA | [164673](https://pubchem.ncbi.nlm.nih.gov/compound/164673) | `C24H40O4` | `RUDATBOHQWOJDD-JGFDLHJZSA-N` | `C[C@H](CCC(=O)O)[C@H]1CC[C@@H]2[C@@]1(CC[C@H]3[C@H]2[C@@H](C[C@H]4[C@@]3(CC[C@@H](C4)O)C)O)C` | Matches; CID corrected |
| isoUDCA | [127601](https://pubchem.ncbi.nlm.nih.gov/compound/127601) | `C24H40O4` | `RUDATBOHQWOJDD-DNMBCGTGSA-N` | `C[C@H](CCC(=O)O)[C@H]1CC[C@@H]2[C@@]1(CC[C@H]3[C@H]2[C@H](C[C@H]4[C@@]3(CC[C@@H](C4)O)C)O)C` | Matches |
| alloLCA | [5283803](https://pubchem.ncbi.nlm.nih.gov/compound/5283803) | `C24H40O3` | `SMEROWZSTRWXGI-NWFSOSCSSA-N` | `C[C@H](CCC(=O)O)[C@H]1CC[C@@H]2[C@@]1(CC[C@H]3[C@H]2CC[C@@H]4[C@@]3(CC[C@H](C4)O)C)C` | Stereochemistry differs; CID corrected |
| isoalloLCA | [94228](https://pubchem.ncbi.nlm.nih.gov/compound/94228) | `C24H40O3` | `SMEROWZSTRWXGI-XBESLWPFSA-N` | `C[C@H](CCC(=O)O)[C@H]1CC[C@@H]2[C@@]1(CC[C@H]3[C@H]2CC[C@@H]4[C@@]3(CC[C@@H](C4)O)C)C` | Duplicates isoLCA; CID corrected |
| 5β-cholane | [6857459](https://pubchem.ncbi.nlm.nih.gov/compound/6857459) | `C24H42` | `QSHQKIURKJITMZ-OBUPQJQESA-N` | `CCC[C@@H](C)[C@H]1CC[C@@H]2[C@@]1(CC[C@H]3[C@H]2CC[C@H]4[C@@]3(CCCC4)C)C` | Stereochemistry differs; CID corrected |
| 5β-cholanic acid | [92803](https://pubchem.ncbi.nlm.nih.gov/compound/92803) | `C24H40O2` | `RPKLZQLYODPWTM-LVVAJZGHSA-N` | `C[C@H](CCC(=O)O)[C@H]1CC[C@@H]2[C@@]1(CC[C@H]3[C@H]2CC[C@H]4[C@@]3(CCCC4)C)C` | Stereochemistry differs; CID corrected |
| HDCA | [5283820](https://pubchem.ncbi.nlm.nih.gov/compound/5283820) | `C24H40O4` | `DGABKXLVXPYZII-SIBKNCMHSA-N` | `C[C@H](CCC(=O)O)[C@H]1CC[C@@H]2[C@@]1(CC[C@H]3[C@H]2C[C@@H]([C@H]4[C@@]3(CC[C@H](C4)O)C)O)C` | Hydroxyl position differs |
| HCA | [92805](https://pubchem.ncbi.nlm.nih.gov/compound/92805) | `C24H40O5` | `DKPMWHFRUGMUKF-KWXDGCAGSA-N` | `C[C@H](CCC(=O)O)[C@H]1CC[C@@H]2[C@@]1(CC[C@H]3[C@H]2[C@@H]([C@@H]([C@H]4[C@@]3(CC[C@H](C4)O)C)O)O)C` | Formula mismatch; CID corrected |
| α-MCA | [5283853](https://pubchem.ncbi.nlm.nih.gov/compound/5283853) | `C24H40O5` | `DKPMWHFRUGMUKF-CRKPLTDNSA-N` | `C[C@H](CCC(=O)O)[C@H]1CC[C@@H]2[C@@]1(CC[C@H]3[C@H]2[C@H]([C@H]([C@H]4[C@@]3(CC[C@H](C4)O)C)O)O)C` | Formula mismatch |
| β-MCA | [5283852](https://pubchem.ncbi.nlm.nih.gov/compound/5283852) | `C24H40O5` | `DKPMWHFRUGMUKF-GDYCBZMLSA-N` | `C[C@H](CCC(=O)O)[C@H]1CC[C@@H]2[C@@]1(CC[C@H]3[C@H]2[C@@H]([C@H]([C@H]4[C@@]3(CC[C@H](C4)O)C)O)O)C` | Formula mismatch |
| ω-MCA | [5283851](https://pubchem.ncbi.nlm.nih.gov/compound/5283851) | `C24H40O5` | `DKPMWHFRUGMUKF-NTPBNISXSA-N` | `C[C@H](CCC(=O)O)[C@H]1CC[C@@H]2[C@@]1(CC[C@H]3[C@H]2[C@H]([C@@H]([C@H]4[C@@]3(CC[C@H](C4)O)C)O)O)C` | Formula mismatch; CID corrected; CAS cell date-formatted |
| L-ornithine | [6262](https://pubchem.ncbi.nlm.nih.gov/compound/6262) | `C5H12N2O2` | `AHLPHDHHMVZTML-BYPYZUCNSA-N` | `C(C[C@@H](C(=O)O)N)CN` | New modifier; L form |

LIPID MAPS independently confirms the structure for [3,7-dioxo-5β-cholan-24-oic acid](https://lipidmaps.org/databases/lmsd/LMST04010136). L-ornithine is the (2S) free amino acid. The verified 7-oxo-LCA structure replaces the previous structure under the existing `7oxoCDCA` registry key.
