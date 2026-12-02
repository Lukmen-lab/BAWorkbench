"""3Dmol/py3Dmol rendering helpers."""

from __future__ import annotations

import html
import json

from rdkit import Chem

from .highlighting import infer_highlights
from .utils import candidate_smiles


def molblock_to_html(mol_block: str, row: dict, label_mode: str = "Off", height: int = 520, *,
                     show_core=True, show_partner=True, show_bond=True, show_site=True) -> str:
    """Return an embeddable py3Dmol HTML viewer.

    3Dmol.js provides left-drag rotation, right-drag translation/pan, and
    wheel zoom in the browser.
    """
    safe_block = json.dumps(mol_block).replace("<", "\\u003c")
    spec = infer_highlights(row)
    label_script = ""
    if label_mode == "Element only":
        label_script = "viewer.addPropertyLabels('elem', {}, {fontSize: 10, fontColor: 'black', showBackground: false});"
    elif label_mode == "Element + RDKit atom index":
        label_script = "viewer.addPropertyLabels('index', {}, {fontSize: 10, fontColor: 'black', showBackground: false});"
    elif label_mode == "BA conventional labels + atom indices":
        label_map = json.dumps({str(k): f"{v} (idx {k})" for k, v in spec.labels.items()})
        label_script = f"""
const baLabels = {label_map};
viewer.getModel().selectedAtoms({{}}).forEach(function(atom) {{
  const text = baLabels[String(atom.index)];
  if (text) {{
    viewer.addLabel(text, {{
      position: {{x: atom.x, y: atom.y, z: atom.z}},
      fontSize: 11,
      fontColor: "black",
      backgroundColor: "white",
      backgroundOpacity: 0.75
    }});
  }}
}});
"""
    site_atoms = ",".join(str(i) for i in spec.site_atoms) if show_site else ""
    partner_atoms = ",".join(str(i) for i in spec.partner_atoms) if show_partner else ""
    core_atoms = ",".join(str(i) for i in spec.core_atoms) if show_core else ""
    bonds = []
    if show_bond and spec.new_bonds:
        mol = Chem.MolFromSmiles(candidate_smiles(row))
        for index in spec.new_bonds:
            bond = mol.GetBondWithIdx(index)
            bonds.append([bond.GetBeginAtomIdx(), bond.GetEndAtomIdx()])
    return f"""
<div id="ba_viewer" style="width: 100%; height: {height}px; position: relative;"></div>
<script src="https://cdn.jsdelivr.net/npm/3dmol@2.5.5/build/3Dmol-min.js"
 integrity="sha384-OsczYbldvrHgslr9fFp/i4GiLSeuw9l+QIlv99ITw8soOwXcoGeflFMLg+CU/X1d" crossorigin="anonymous"></script>
<script>
const element = document.getElementById("ba_viewer");
if (!window.$3Dmol) {{
  element.textContent = "The interactive viewer could not load. You can export this conformer as SDF.";
}} else {{
const viewer = $3Dmol.createViewer(element, {{backgroundColor: "white"}});
viewer.addModel({safe_block}, "sdf", {{keepH: true}});
viewer.setStyle({{}}, {{stick: {{radius: 0.16, colorscheme: "Jmol"}}}});
if ("{core_atoms}".length) {{
  viewer.setStyle({{index: [{core_atoms}]}}, {{stick: {{radius: 0.18, color: "#4f7fd8"}}}});
}}
if ("{partner_atoms}".length) {{
  viewer.setStyle({{index: [{partner_atoms}]}}, {{stick: {{radius: 0.18, color: "#dd8a23"}}}});
}}
if ("{site_atoms}".length) {{
  viewer.setStyle({{index: [{site_atoms}]}}, {{stick: {{radius: 0.26, color: "#df2f2f"}}, sphere: {{scale: 0.32, color: "#df2f2f"}}}});
}}
const atomsByIndex = new Map(viewer.getModel().selectedAtoms({{}}).map(atom => [atom.index, atom]));
for (const [a, b] of {json.dumps(bonds)}) {{
  const start = atomsByIndex.get(a), end = atomsByIndex.get(b);
  if (start && end) viewer.addCylinder({{start, end, radius: 0.22, color: "#f01919"}});
}}
{label_script}
viewer.zoomTo();
viewer.render();
}}
</script>
"""


def escaped_molblock(mol_block: str) -> str:
    return html.escape(mol_block)
