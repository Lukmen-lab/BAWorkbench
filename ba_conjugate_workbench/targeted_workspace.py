"""Targeted reaction discovery, approvals, and molecular registration."""

from __future__ import annotations

from collections import defaultdict
from hashlib import sha256

import pandas as pd
import streamlit as st
import yaml
from rdkit import Chem
from rdkit.Chem import rdMolDescriptors

from ba_conjugate_generator.molecules import parse_mol_block, prepare_molecule, predefined_molecules
from ba_conjugate_generator.reaction_templates import discover, load_templates, matching_sites, record_key
from ba_conjugate_generator.selected_generation import generate_selected

from .generation_jobs import start_generation
from .library_ui import LIBRARY_ERRORS, render_copy, render_library_transfer, save_record, user_library
from .molecule_viewer import render_viewer
from .preferences import resolve_path, setting_widget


def _draft(role, library, previous=None):
    suffix = f"{role}_{previous.molecule_id}_{previous.version}" if previous else role
    if previous:
        st.caption("Keep atom-map numbers on corresponding atoms. Remove the number from an atom to allocate a new ID.")
    name = st.text_input("Name", value=previous.name if previous else "", key=f"keep_name_{suffix}")
    input_format = st.radio("Input format", ["SMILES", "MOL block"], horizontal=True, key=f"keep_input_format_{suffix}")
    text = st.text_area(
        "Isomeric SMILES" if input_format == "SMILES" else "MOL connection table",
        value=(previous.mapped_smiles if input_format == "SMILES" else previous.mol_block) if previous else "",
        key=f"keep_{'smiles' if input_format == 'SMILES' else 'mol'}_{suffix}",
    )
    description = st.text_input("Description and annotations", value=previous.description if previous else "",
                                key=f"keep_description_{suffix}")
    if not text.strip():
        return None
    cache_key = (input_format, name, text, description, record_key(previous) if previous else None)
    state = st.session_state
    memo = state.get(f"draft_{role}")
    try:
        if not memo or memo[0] != cache_key:
            provenance = {**previous.provenance, "edited_from": [previous.molecule_id, previous.version]} if previous else None
            geometry = parse_mol_block(text) if input_format == "MOL block" else None
            record = prepare_molecule(text, name, role, description=description, previous=previous,
                                      provenance=provenance, geometry=geometry, source_format=input_format)
            state[f"draft_{role}"] = cache_key, record
        else:
            record = memo[1]
    except (ValueError, RuntimeError) as exc:
        st.error(str(exc))
        return None
    st.code(record.isomeric_smiles, language="text")
    mol = record.mol()
    st.caption(
        f"{rdMolDescriptors.CalcMolFormula(mol)} · charge {Chem.GetFormalCharge(mol):+d} · "
        f"{sum(atom.GetIsAromatic() for atom in mol.GetAtoms())} aromatic atoms · {record.stereo_status}"
    )
    if record.removed_atom_ids:
        st.caption(f"Removed atom IDs {list(record.removed_atom_ids)}")
    for warning in record.stereo_warnings:
        st.warning(warning)
    needs_ack = record.stereo_status in {"Unspecified", "Partially specified"}
    stereo_ok = not needs_ack or st.checkbox("Accept unspecified stereochemistry", key=f"keep_stereo_{suffix}")
    allow_duplicate = st.checkbox("Allow a separate entry with identical structure", key=f"keep_duplicates_{suffix}")
    if st.button("Save new revision" if previous else "Register molecule", key=f"save_{role}",
                 disabled=not name.strip() or not stereo_ok):
        if save_record(library, record, allow_duplicate):
            state[f"pending_{role}_library"] = record.molecule_id
            state[f"keep_edit_{role}"] = False
            if previous is None:
                state[f"clear_{role}_draft"] = True
            st.rerun()
    return record


def _molecule_input(role, library, records):
    st.subheader(role.capitalize())
    state = st.session_state
    selection_key = f"keep_{role}_registry"
    if pending := state.pop(f"pending_{role}_library", None):
        state[selection_key] = pending
        state[f"keep_origin_{role}"] = "All"
    if state.pop(f"clear_{role}_draft", False):
        for field in ("name", "description", "smiles", "mol", "stereo", "duplicates"):
            state.pop(f"keep_{field}_{role}", None)
        state.pop(f"draft_{role}", None)
    source = st.radio("Library origin", ["All", "Predefined", "User"], horizontal=True, key=f"keep_origin_{role}")
    by_id = {record.molecule_id: record for record in records if record.category == role and
             (source == "All" or record.origin == source.lower())}
    if state.get(selection_key) not in by_id:
        state[selection_key] = ""
    label = lambda key: f"{by_id[key].name} · {by_id[key].origin} · {key.split(':')[-1][:14]}" if key else "Paste / edit SMILES"
    selected = st.selectbox(f"Choose {role}", ["", *by_id], format_func=label, key=selection_key,
                            filter_mode="fuzzy")
    record = by_id.get(selected)
    if record is None:
        return _draft(role, library)
    if record.origin == "predefined":
        render_copy(library, record)
        return record
    with st.expander("Edit user entry"):
        if st.checkbox("Review an edited SMILES revision", key=f"keep_edit_{role}"):
            draft = _draft(role, library, record)
            if draft is not None:
                record = draft
        if st.checkbox("Confirm deletion of the saved entry", key=f"keep_delete_confirm_{role}_{selected}"):
            if st.button("Delete from library", key=f"delete_{role}"):
                try:
                    library.delete(by_id[selected])
                except LIBRARY_ERRORS as exc:
                    st.error(f"Could not delete molecule: {exc}")
                else:
                    st.session_state.library_message = f"Deleted {by_id[selected].name} from the active library."
                    st.rerun()
    return record


def _viewer(record, templates):
    if record is None:
        return frozenset()
    role = record.category
    state = st.session_state
    atom_key = f"keep_atom_selection_{role}"
    group_key = f"keep_group_selection_{role}"
    identity = record_key(record)
    if state.get(f"viewer_identity_{role}") != identity:
        state[atom_key] = []
        state[group_key] = []
        state[f"viewer_identity_{role}"] = identity
    mol = record.mol()
    labels = {a.GetAtomMapNum(): f"{a.GetSymbol()}:{a.GetAtomMapNum()}" for a in mol.GetAtoms()}
    for atom, label in record.conventional_labels.items():
        labels[atom] += f" ({label})"
    groups = defaultdict(set)
    for template in templates:
        for site in matching_sites(record, template):
            key = f"{site.group}, atoms {', '.join(map(str, sorted(site.ids)))}"
            groups[key].update(site.ids)
    active_groups = state.get(group_key, [])
    state[group_key] = [label for label in active_groups if label in groups]
    highlighted = set().union(*(groups[name] for name in state[group_key]))
    selected = set(state[atom_key]) | highlighted
    all_group_atoms = set().union(*groups.values())
    preview = state.get("selected_opportunity_preview")
    reaction_atoms = set(preview[role]) if preview and preview[f"{role}_record"] == identity else set()
    if st.button("Clear site selection", key=f"clear_{role}", disabled=not selected):
        state[atom_key] = []
        state[group_key] = []
        st.rerun()

    def pick(atom_id):
        if atom_id in labels:
            toggled = set(state[atom_key]) ^ {atom_id}
            state[atom_key] = sorted(toggled)
            st.rerun()

    render_viewer(record, selected, all_group_atoms, reaction_atoms, role, pick)
    atoms = st.multiselect("Selected atoms", list(labels), format_func=labels.__getitem__, key=atom_key)
    chosen = st.multiselect("Functional groups", list(groups), key=group_key)
    return frozenset(atoms) | frozenset().union(*(groups[name] for name in chosen))


def _opportunity_ui(core, modifier, templates, left_ids, right_ids):
    st.subheader("Reaction opportunities")
    st.caption("Structural compatibility with the enabled templates. Experimental feasibility requires separate evidence.")
    if core is None or modifier is None:
        record, selected = (core, left_ids) if core else (modifier, right_ids)
        if record is not None:
            potential = [template.name for template in templates if matching_sites(record, template, selected)]
            if potential:
                st.write("Potential channels: " + ", ".join(potential))
            else:
                st.info("No enabled channel matches the current structure or site selection.")
        st.info("Supply both reactants to approve executable opportunities.")
        st.session_state.pop("approvals_context", None)
        return
    opportunities = discover(core, modifier, templates, left_ids, right_ids)
    if not opportunities:
        st.info("The enabled templates have no compatible site combination for these reactants and selections.")
        st.session_state.pop("approvals_context", None)
        return
    state = st.session_state
    context = sha256(repr((tuple(o.key for o in opportunities), sorted(left_ids), sorted(right_ids))).encode()).hexdigest()
    if state.get("approvals_context") != context:
        state.approvals_context = context
        state.approval_revision = 0
        state.approval_defaults = frozenset()
        state.approved_opportunity_ids = frozenset()
        state.pop("selected_opportunity_preview", None)
    if state.pop("restore_approval_widget", False):
        state.approval_defaults = state.get("approved_opportunity_ids", frozenset())
        state.approval_revision += 1
    controls = st.columns(3)
    first = controls[0].button("Select all compatible")
    clear = controls[1].button("Deselect all")
    if first or clear:
        state.approval_defaults = frozenset(o.key for o in opportunities) if first else frozenset()
        state.approval_revision += 1
    rows = []
    for opportunity in opportunities:
        template = opportunity.template
        rows.append({
            "Approve": opportunity.key in state.approval_defaults,
            "Channel": template.name,
            "Core": core.name, "Core atoms": ", ".join(map(str, sorted(opportunity.core_site.ids))),
            "Modifier": modifier.name, "Modifier atoms": ", ".join(map(str, sorted(opportunity.modifier_site.ids))),
            "Groups": f"{template.core_group} + {template.modifier_group}",
            "Transformation": template.description,
            "Stereo": "Preserve defined configurations",
            "Limitations": template.limitations,
        })
    edited = st.data_editor(pd.DataFrame(rows), hide_index=True, height=280, key=f"approval_{context}_{state.approval_revision}",
                            disabled=[column for column in rows[0] if column != "Approve"],
                            column_config={"Approve": st.column_config.CheckboxColumn(required=True)})
    approved = tuple(opportunity for opportunity, value in zip(opportunities, edited["Approve"]) if value)
    state.approved_opportunity_ids = frozenset(o.key for o in approved)
    controls[2].metric("Approved / available", f"{len(approved):,} / {len(opportunities):,}")
    with st.expander("Preview one opportunity"):
        preview = st.selectbox(
            "Site combination", list(range(len(opportunities))), index=None,
            format_func=lambda i: f"{rows[i]['Channel']} · core {rows[i]['Core atoms']} · modifier {rows[i]['Modifier atoms']}",
            key=f"preview_{context}",
        )
        if preview is not None and st.button("Preview product and highlight sites"):
            opportunity = opportunities[preview]
            products, outcomes = generate_selected(core, modifier, (opportunity,))
            state.selected_opportunity_preview = {
                "key": opportunity.key, "core": opportunity.core_site.ids, "modifier": opportunity.modifier_site.ids,
                "core_record": opportunity.core_record, "modifier_record": opportunity.modifier_record,
                "result": products[0]["isomeric_smiles"] if products else outcomes[0].get("reason", "No product"),
            }
            st.rerun()
        saved = state.get("selected_opportunity_preview")
        if saved:
            st.code(saved["result"], language="text")
    target = setting_widget("selected_output", "Selected modifications output folder")
    if len(approved) >= 500:
        st.warning(f"This job will attempt {len(approved):,} modifications. Generation can be cancelled between attempts.")
    if st.button("Generate Selected Modifications", type="primary",
                 disabled=not approved or not target.strip() or bool(state.get("generation_job"))):
        output = resolve_path(target)
        if output.exists():
            st.error("Choose a new output directory to preserve the existing run.")
        else:
            start_generation(core, modifier, approved, output)
            st.rerun()


def render_targeted_generation():
    state = st.session_state
    if message := state.pop("library_message", None):
        st.success(message)
    library = user_library()
    try:
        records, warnings = library.list()
        for warning in warnings:
            st.warning(warning)
    except LIBRARY_ERRORS as exc:
        st.warning(f"Could not open the user library: {exc}")
        records = []
    records = sorted((*predefined_molecules(), *records), key=lambda record: (record.origin, record.name.casefold()))
    render_library_transfer(library)
    try:
        templates = load_templates(resolve_path(state.template_path) if state.template_path else None)
    except (OSError, ValueError, yaml.YAMLError) as exc:
        st.warning(f"Additional templates could not be loaded: {exc}")
        templates = load_templates()
    template_options = {f"{item.name} · {item.template_id} v{item.version}": item for item in templates}
    channel_key = "keep_enabled_templates"
    state[channel_key] = [name for name in state.get(channel_key, template_options) if name in template_options]
    enabled = st.multiselect("Enabled reaction channels", list(template_options), key=channel_key)
    templates = tuple(template_options[name] for name in enabled)
    with st.expander("Atom display"):
        for key, label in (
            ("generation_numbers", "Show stable atom IDs"), ("generation_elements", "Show element labels"),
            ("generation_h", "Show explicit hydrogens"), ("generation_groups", "Highlight recognized groups"),
            ("generation_sites", "Highlight preview reaction sites"), ("generation_stereo", "Show stereochemistry"),
        ):
            setting_widget(key, label, st.checkbox)
        setting_widget("generation_core_width", "Core panel width (%)", st.slider, min_value=30, max_value=70, step=5)
    share = state.generation_core_width
    left, right = st.columns((share, 100 - share))
    try:
        with left:
            core = _molecule_input("core", library, records)
            core_atoms = _viewer(core, templates)
        with right:
            modifier = _molecule_input("modifier", library, records)
            modifier_atoms = _viewer(modifier, templates)
        _opportunity_ui(core, modifier, templates, core_atoms, modifier_atoms)
    except (ValueError, RuntimeError) as exc:
        st.error(str(exc))
