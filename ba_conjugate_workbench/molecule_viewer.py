"""RDKit molecular drawing with a local interactive atom-selection overlay."""

from __future__ import annotations

from functools import lru_cache
from html import escape

import streamlit as st
from rdkit import Chem
from rdkit.Chem import Draw, rdDepictor
from streamlit.runtime import Runtime

from ba_conjugate_generator.molecules import MoleculeRecord


VIEWER_JS = """
export default function(component) {
  const {data, parentElement, setTriggerValue} = component;
  const board = parentElement.querySelector('.molecule-board');
  const prior = board.querySelector('svg');
  const previousView = board.dataset.identity === data.identity && prior?.getAttribute('viewBox');
  board.innerHTML = data.svg;
  board.dataset.identity = data.identity;
  const svg = board.querySelector('svg');
  const home = [0, 0, data.width, data.height];
  let viewport = previousView ? previousView.split(' ').map(Number) : home.slice();
  let drag = null;
  function update() { svg.setAttribute('viewBox', viewport.join(' ')); }
  function zoom(factor, x = 0.5, y = 0.5) {
    if (viewport[2] * factor < home[2] / 8 || viewport[2] * factor > home[2] * 2) return;
    viewport[0] += viewport[2] * (1 - factor) * x;
    viewport[1] += viewport[3] * (1 - factor) * y;
    viewport[2] *= factor;
    viewport[3] *= factor;
    update();
  }
  update();
  for (const target of svg.querySelectorAll('[data-atom]')) {
    const select = () => setTriggerValue('atom', Number(target.dataset.atom));
    target.onclick = select;
    target.onkeydown = (event) => {
      if (event.key === 'Enter' || event.key === ' ') {
        event.preventDefault();
        select();
      }
    };
  }
  svg.onpointerdown = (event) => {
    if (event.button !== 0 || event.target.closest('[data-atom]')) return;
    drag = [event.clientX, event.clientY, ...viewport];
    svg.setPointerCapture(event.pointerId);
  };
  svg.onpointermove = (event) => {
    if (!drag) return;
    const scale = viewport[2] / svg.clientWidth;
    viewport[0] = drag[2] - (event.clientX - drag[0]) * scale;
    viewport[1] = drag[3] - (event.clientY - drag[1]) * scale;
    update();
  };
  svg.onpointerup = svg.onpointercancel = () => { drag = null; };
  const wheel = (event) => {
    if (!event.ctrlKey) return;
    event.preventDefault();
    const bounds = svg.getBoundingClientRect();
    zoom(event.deltaY < 0 ? 0.85 : 1.18, (event.clientX - bounds.left) / bounds.width,
      (event.clientY - bounds.top) / bounds.height);
  };
  svg.addEventListener('wheel', wheel, {passive: false});
  parentElement.querySelector('[data-zoom-in]').onclick = () => zoom(0.8);
  parentElement.querySelector('[data-zoom-out]').onclick = () => zoom(1.25);
  parentElement.querySelector('[data-zoom-reset]').onclick = () => { viewport = home.slice(); update(); };
  return () => svg.removeEventListener('wheel', wheel);
}
"""

VIEWER_HTML = """
<div class="molecule-board"></div>
<div class="molecule-controls">
  <button type="button" data-zoom-in aria-label="Zoom in">+</button>
  <button type="button" data-zoom-out aria-label="Zoom out">−</button>
  <button type="button" data-zoom-reset>Reset view</button>
</div>
"""

VIEWER_CSS = """
.molecule-board { border: 1px solid #d9dfe7; border-radius: 8px; overflow: hidden; background: white; }
.molecule-board svg { width: 100%; height: auto; display: block; touch-action: none; cursor: grab; }
.molecule-board [data-atom] { fill: transparent; stroke: transparent; cursor: pointer; }
.molecule-board [data-atom]:hover, .molecule-board [data-atom]:focus { stroke: #06697e; stroke-width: 2; outline: none; }
.molecule-controls { display: flex; gap: 6px; margin-top: 6px; }
.molecule-controls button { background: var(--st-background-color); color: var(--st-text-color);
  border: 1px solid #9caab9; border-radius: 6px; padding: 3px 9px; cursor: pointer; }
"""

WIDTH, HEIGHT = 560, 340
CANONICAL_BILE_ACID_SITES = {"C-3": "3", "C-7": "7", "C-12": "12", "C-24": "24"}


def is_bile_acid_core(record: MoleculeRecord) -> bool:
    labels = set(record.conventional_labels.values())
    return record.category == "core" and set(CANONICAL_BILE_ACID_SITES).issubset(labels)


def atom_display_label(record: MoleculeRecord, atom: Chem.Atom, *, numbers=True, elements=True) -> str:
    """Return the visible label without exposing internal IDs on bile-acid cores."""
    atom_id = atom.GetAtomMapNum()
    element = atom.GetSymbol()
    if atom.GetIsotope():
        element = f"{atom.GetIsotope()}{element}"
    charge = atom.GetFormalCharge()
    if charge:
        element += ("+" if charge > 0 else "−") + (str(abs(charge)) if abs(charge) != 1 else "")
    if is_bile_acid_core(record):
        site = CANONICAL_BILE_ACID_SITES.get(record.conventional_labels.get(atom_id, ""))
        return f"{element}:{site}" if site else element
    number = str(atom_id) if numbers else ""
    return ":".join(filter(None, (element if elements else "", number)))


@lru_cache(maxsize=2)
def _component(runtime):
    # Component registrations live in the server runtime, including test runtimes.
    return st.components.v2.component("numbered_molecule", html=VIEWER_HTML, css=VIEWER_CSS, js=VIEWER_JS)


def viewer_svg(
    record: MoleculeRecord, selected, group_atoms, reaction_atoms, *,
    numbers=True, elements=True, hydrogens=False, stereo=True,
):
    mol = record.mol()
    if hydrogens:
        mol = Chem.AddHs(mol)
        next_id = record.next_atom_id
        for atom in mol.GetAtoms():
            if not atom.GetAtomMapNum():
                atom.SetAtomMapNum(next_id)
                next_id += 1
        rdDepictor.Compute2DCoords(mol)
    if not mol.GetNumConformers():
        rdDepictor.Compute2DCoords(mol)
    if not stereo:
        Chem.RemoveStereochemistry(mol)
    atom_ids = [atom.GetAtomMapNum() for atom in mol.GetAtoms()]
    targets = {
        idx: (0.15, 0.61, 0.71) if atom_id in selected else (0.97, 0.70, 0.32) if atom_id in reaction_atoms else (0.73, 0.83, 0.93)
        for idx, atom_id in enumerate(atom_ids) if atom_id in selected or atom_id in reaction_atoms or atom_id in group_atoms
    }
    drawer = Draw.MolDraw2DSVG(WIDTH, HEIGHT)
    options = drawer.drawOptions()
    options.addStereoAnnotation = stereo
    options.padding = 0.12
    bile_acid_core = is_bile_acid_core(record)
    options.noAtomLabels = not bile_acid_core and not numbers and not elements
    display_labels = {
        atom.GetIdx(): atom_display_label(record, atom, numbers=numbers, elements=elements)
        for atom in mol.GetAtoms()
    }
    for atom, atom_id in zip(mol.GetAtoms(), atom_ids):
        label = display_labels[atom.GetIdx()]
        atom.SetAtomMapNum(0)
        if label:
            options.atomLabels[atom.GetIdx()] = label
    Draw.rdMolDraw2D.PrepareAndDrawMolecule(drawer, mol, highlightAtoms=list(targets), highlightAtomColors=targets)
    atom_targets = []
    for atom, atom_id in zip(mol.GetAtoms(), atom_ids):
        position = drawer.GetDrawCoords(atom.GetIdx())
        visible_label = display_labels[atom.GetIdx()]
        label = escape(visible_label or atom.GetSymbol(), quote=True)
        selected_flag = str(atom_id in selected).lower()
        atom_targets.append(
            f'<circle cx="{position.x:.2f}" cy="{position.y:.2f}" r="13" data-atom="{atom_id}" '
            f'tabindex="0" role="button" aria-pressed="{selected_flag}" aria-label="{label}"><title>{label}</title></circle>'
        )
    drawer.FinishDrawing()
    return drawer.GetDrawingText().replace("</svg>", "\n".join(atom_targets) + "</svg>")


def render_viewer(record, selected, group_atoms, reaction_atoms, role, on_pick):
    settings = st.session_state
    svg = viewer_svg(
        record, selected, group_atoms if settings.generation_groups else set(),
        reaction_atoms if settings.generation_sites else set(), numbers=settings.generation_numbers,
        elements=settings.generation_elements, hydrogens=settings.generation_h, stereo=settings.generation_stereo,
    )
    component = _component(Runtime.instance() if Runtime.exists() else None)
    result = component(
        key=f"viewer_{role}", data={"svg": svg, "width": WIDTH, "height": HEIGHT, "identity": record.mapped_smiles},
        on_atom_change=lambda: None,
    )
    if result.atom:
        on_pick(result.atom)
