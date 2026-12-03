"""Targeted reaction discovery, approvals, and molecular registration."""

from __future__ import annotations

from collections import defaultdict
from hashlib import sha256
from itertools import product
from pathlib import Path

import pandas as pd
import streamlit as st
import yaml
from rdkit import Chem
from rdkit.Chem import rdMolDescriptors

from ba_conjugate_generator.cores import CHOLANE_REFERENCE_SMILES
from ba_conjugate_generator.exports import RunDirectoryNotEmptyError
from ba_conjugate_generator.molecules import parse_mol_block, prepare_molecule, predefined_molecules
from ba_conjugate_generator.reaction_templates import OPPORTUNITY_LIMIT, discover, load_templates, matching_sites, record_key
from ba_conjugate_generator.selected_generation import generate_selected

from .generation_jobs import start_generation
from .library_ui import LIBRARY_ERRORS, render_copy, render_library_transfer, save_record, user_library
from .molecule_viewer import atom_display_label, is_bile_acid_core, render_viewer
from .path_picker import choose_native_path
from .preferences import path_setting, resolve_path, setting_widget
from .selection_widgets import bulk_selection_buttons, multiselect_with_all


def _draft(role, library, previous=None):
    suffix = f"{role}_{previous.molecule_id}_{previous.version}" if previous else role
    if previous:
        st.caption("Keep atom-map numbers on corresponding atoms. Remove the number from an atom to allocate a new ID.")
    name = st.text_input("Name", value=previous.name if previous else "", key=f"keep_name_{suffix}")
    input_format = st.radio("Input format", ["SMILES", "MOL block"], horizontal=True, key=f"keep_input_format_{suffix}")
    text_key = f"keep_{'smiles' if input_format == 'SMILES' else 'mol'}_{suffix}"
    if input_format == "MOL block" and st.button("Open MOL file", key=f"open_mol_{suffix}"):
        try:
            selected = choose_native_path(
                "Open MOL file", "", resolve_path(""), directory=False, allow_new=False, suffixes=(".mol",)
            )
            if selected:
                path = Path(selected)
                if path.suffix.lower() != ".mol":
                    raise ValueError("Choose a .mol file.")
                imported = path.read_text(encoding="utf-8-sig")
                parse_mol_block(imported)
                st.session_state[text_key] = imported
                st.session_state.pop(f"keep_stereo_{suffix}", None)
        except (OSError, ValueError, RuntimeError) as exc:
            st.error(f"Could not open MOL file: {exc}")
    text = st.text_area(
        "Isomeric SMILES" if input_format == "SMILES" else "MOL connection table",
        value=(previous.mapped_smiles if input_format == "SMILES" else previous.mol_block) if previous else "",
        key=text_key,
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

            if previous is None:
                state[f"clear_{role}_draft"] = True
            st.rerun()
    return record


def _delete_library_entry(library, record):
    role = record.category
    if st.checkbox(f"Confirm removal of {record.name}", key=f"keep_delete_confirm_{role}_{record.molecule_id}"):
        if st.button("Delete from library", key=f"delete_{role}"):
            try:
                library.delete(record)
            except LIBRARY_ERRORS as exc:
                st.error(f"Could not delete molecule: {exc}")
            else:
                st.session_state.library_message = f"Deleted {record.name} from the active library."
                st.rerun()


def _molecule_input(role, library, records, *, allow_editing=False):
    st.subheader(role.capitalize())
    state = st.session_state
    selection_key = f"keep_{role}_registry"
    by_id = {record.molecule_id: record for record in records if record.category == role}
    stored = state.get(selection_key, [])
    if isinstance(stored, str):
        stored = [stored]
    selected = {key for key in stored if key in by_id}
    focus_key = f"keep_{role}_focus"
    if (pending := state.pop(f"pending_{role}_library", None)) in by_id:
        selected.add(pending)
        state[f"keep_origin_{role}"] = "All"
        state[f"keep_choose_{role}_{pending}"] = True
        state[focus_key] = pending
        state[f"keep_paste_{role}"] = False
        state[f"keep_edit_{role}_{pending}"] = False
    if state.pop(f"clear_{role}_draft", False):
        for field in ("name", "description", "smiles", "mol", "stereo", "duplicates"):
            state.pop(f"keep_{field}_{role}", None)
        state.pop(f"draft_{role}", None)
    source = st.radio("Library origin", ["All", "Predefined", "User"], horizontal=True, key=f"keep_origin_{role}")
    options = [record for record in by_id.values() if source == "All" or record.origin == source.lower()]

    def render_choices(shown):
        for record in shown:
            record_id = record.molecule_id
            key = f"keep_choose_{role}_{record_id}"
            state.setdefault(key, record_id in selected)
            label = f"{record.name} · {record.origin}"
            if st.checkbox(label, key=key, help=record.description or None):
                selected.add(record_id)
            else:
                selected.discard(record_id)

    st.markdown(f"**Choose {role}**")
    search = st.text_input(f"Search {role} library", key=f"keep_search_{role}").strip().casefold()
    shown = [record for record in options if search in record.name.casefold() or search in record.molecule_id.casefold()]
    bulk = bulk_selection_buttons(
        role, has_options=bool(shown),
        select_help=f"Select all {role}s matching the library origin and search.",
        deselect_help=f"Clear all selected {role}s, including those hidden by the library filters.",
    )
    if bulk is True:
        for record in shown:
            state[f"keep_choose_{role}_{record.molecule_id}"] = True
    elif bulk is False:
        selected.clear()
        for record_id in by_id:
            state.pop(f"keep_choose_{role}_{record_id}", None)
    # Seven 24px checkbox rows plus the container's padding and border.
    with st.container(height=202, gap=None):
        if not shown:
            st.info("No matching molecules.")
        render_choices(shown)

    state[selection_key] = [key for key in by_id if key in selected]
    active = [by_id[key] for key in state[selection_key]]
    if active:
        st.caption(", ".join(record.name for record in active[:9]))
        if len(active) > 9:
            with st.expander(f"+{len(active) - 9} more selected"):
                for record in active[9:]:
                    st.write(record.name)
    if allow_editing and (not active or st.checkbox(f"Paste an additional {role}", key=f"keep_paste_{role}")):
        draft = _draft(role, library)
        if draft is not None:
            active.append(draft)
    if not active:
        return [], None

    focused = {record.molecule_id: record for record in active}
    if state.get(focus_key) not in focused:
        state[focus_key] = next(iter(focused))
    current = st.selectbox(f"{role.capitalize()} in the 2D viewer", list(focused), key=focus_key,
                           format_func=lambda key: focused[key].name or f"Unsaved {role}")
    record = focused[current]
    if allow_editing and record.origin == "predefined":
        render_copy(library, record)
    elif allow_editing and current in by_id:
        with st.expander("Edit user entry"):
            if st.checkbox("Review an edited SMILES revision", key=f"keep_edit_{role}_{current}"):
                draft = _draft(role, library, record)
                if draft is not None:
                    active[active.index(record)] = draft
                    record = draft
            _delete_library_entry(library, by_id[current])
    elif role == "core" and record.origin == "user":
        with st.expander("Remove selected user core"):
            _delete_library_entry(library, record)
    return active, record


def _groups(record, templates):
    groups = defaultdict(set)
    for template in templates:
        for site in matching_sites(record, template):
            key = f"{site.group}, atoms {', '.join(map(str, sorted(site.ids)))}"
            groups[key].update(site.ids)
    return groups


def _site_filter(record, templates):
    atoms, active_groups = st.session_state.get("site_selections", {}).get(record_key(record), ((), ()))
    groups = _groups(record, templates) if active_groups else {}
    return frozenset(atoms).union(*(groups.get(name, ()) for name in active_groups))


def _viewer(record, templates):
    if record is None:
        return
    role = record.category
    state = st.session_state
    atom_key = f"keep_atom_selection_{role}"
    group_key = f"keep_group_selection_{role}"
    identity = record_key(record)
    remembered = state.setdefault("site_selections", {})
    if state.get(f"viewer_identity_{role}") != identity:
        atoms, active_groups = remembered.get(identity, ((), ()))
        state[atom_key] = list(atoms)
        state[group_key] = list(active_groups)
        state[f"viewer_identity_{role}"] = identity
    mol = record.mol()
    labels = {a.GetAtomMapNum(): atom_display_label(record, a) for a in mol.GetAtoms()}
    if not is_bile_acid_core(record):
        for atom, label in record.conventional_labels.items():
            labels[atom] += f" ({label})"
    groups = _groups(record, templates)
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
        remembered.pop(identity, None)
        st.rerun()

    def pick(atom_id):
        if atom_id in labels:
            toggled = set(state[atom_key]) ^ {atom_id}
            state[atom_key] = sorted(toggled)
            st.rerun()

    render_viewer(record, selected, all_group_atoms, reaction_atoms, role, pick)
    atoms = multiselect_with_all("Selected atoms", labels, format_func=labels.__getitem__, key=atom_key)
    chosen = multiselect_with_all("Functional groups", groups, key=group_key)
    remembered[identity] = tuple(atoms), tuple(chosen)


def _dismiss_selected_overwrite():
    st.session_state.pop("selected_overwrite_request", None)


@st.dialog("Overwrite existing output files?", on_dismiss=_dismiss_selected_overwrite)
def _confirm_selected_overwrite(approved, output):
    st.warning("This folder already contains files. Any output files with the same names will be replaced.")
    st.code(str(output), language=None)
    cancel, confirm = st.columns(2)
    if cancel.button("Cancel", key="cancel_selected_overwrite"):
        _dismiss_selected_overwrite()
        st.rerun()
    if confirm.button("Overwrite and generate", type="primary", key="confirm_selected_overwrite",
                      disabled=bool(st.session_state.get("generation_job"))):
        start_generation(approved, output, overwrite=True)
        _dismiss_selected_overwrite()
        st.rerun()


def _opportunity_ui(cores, modifiers, templates):
    st.subheader("Reaction opportunities")
    st.caption("Structural compatibility with the enabled templates. Experimental feasibility requires separate evidence.")
    filters = {record_key(record): _site_filter(record, templates) for record in (*cores, *modifiers)}
    if not cores or not modifiers:
        potential = [
            template.name for template in templates
            if any(matching_sites(record, template, filters[record_key(record)]) for record in (*cores, *modifiers))
        ]
        if potential:
            st.write("Potential channels: " + ", ".join(potential))
        elif cores or modifiers:
            st.info("No enabled channel matches the current structures or site selections.")
        st.info("Supply both reactant roles to approve executable opportunities.")
        st.session_state.pop("approvals_context", None)
        return
    matches = []
    for core, modifier in product(cores, modifiers):
        for opportunity in discover(core, modifier, templates, filters[record_key(core)], filters[record_key(modifier)]):
            matches.append((core, modifier, opportunity))
            if len(matches) > OPPORTUNITY_LIMIT:
                raise ValueError(f"Discovery exceeded {OPPORTUNITY_LIMIT:,} opportunities. Narrow the reactant or site selections.")
    if not matches:
        st.info("The enabled templates have no compatible site combination for these reactants and selections.")
        st.session_state.pop("approvals_context", None)
        return
    state = st.session_state
    keys = tuple(opportunity.key for _, _, opportunity in matches)
    context = sha256(repr((keys, tuple((key, sorted(atoms)) for key, atoms in filters.items()))).encode()).hexdigest()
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
        state.approval_defaults = frozenset(keys) if first else frozenset()
        state.approval_revision += 1
    rows = []
    for core, modifier, opportunity in matches:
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
    approved = tuple(match for match, value in zip(matches, edited["Approve"]) if value)
    state.approved_opportunity_ids = frozenset(opportunity.key for _, _, opportunity in approved)
    controls[2].metric("Approved / available", f"{len(approved):,} / {len(matches):,}")
    with st.expander("Preview one opportunity"):
        preview = st.selectbox(
            "Site combination", list(range(len(matches))), index=None,
            format_func=lambda i: (f"{rows[i]['Channel']} · {rows[i]['Core']} ({rows[i]['Core atoms']})"
                                   f" + {rows[i]['Modifier']} ({rows[i]['Modifier atoms']})"),
            key=f"preview_{context}",
        )
        if preview is not None and st.button("Preview product and highlight sites"):
            core, modifier, opportunity = matches[preview]
            state.pending_preview_reactants = (core.molecule_id, modifier.molecule_id)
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
    target = path_setting("selected_output", "Selected modifications output folder")
    if len(approved) >= 500:
        st.warning(f"This job will attempt {len(approved):,} modifications. Generation can be cancelled between attempts.")
    if st.button("Generate Selected Modifications", type="primary",
                 disabled=not approved or not target.strip() or bool(state.get("generation_job"))):
        output = resolve_path(target)
        try:
            start_generation(approved, output)
        except RunDirectoryNotEmptyError:
            state.selected_overwrite_request = (approved, output)
        except OSError as exc:
            st.error(str(exc))
        else:
            st.rerun()
    if request := state.get("selected_overwrite_request"):
        _confirm_selected_overwrite(*request)


def render_targeted_generation():
    state = st.session_state
    if preview := state.pop("pending_preview_reactants", None):
        state.keep_core_focus, state.keep_modifier_focus = preview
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
    try:
        templates = load_templates(resolve_path(state.template_path) if state.template_path else None)
    except (OSError, ValueError, yaml.YAMLError) as exc:
        st.warning(f"Additional templates could not be loaded: {exc}")
        templates = load_templates()
    template_options = {f"{item.name} · {item.template_id} v{item.version}": item for item in templates}
    channel_key = "keep_enabled_templates"
    state[channel_key] = [name for name in state.get(channel_key, template_options) if name in template_options]
    enabled = multiselect_with_all("Enabled reaction channels", template_options, key=channel_key)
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
            cores, core = _molecule_input("core", library, records)
            _viewer(core, templates)
        with right:
            modifiers, modifier = _molecule_input("modifier", library, records)
            _viewer(modifier, templates)
        _opportunity_ui(cores, modifiers, templates)
    except (ValueError, RuntimeError) as exc:
        st.error(str(exc))


def render_library_workspace():
    """Render molecule registration and library maintenance apart from generation."""
    st.header("Add new core/modifier")
    with st.expander("5β-cholane reference"):
        st.markdown("5β-cholane is the unsubstituted scaffold. [PubChem CID 6857459](https://pubchem.ncbi.nlm.nih.gov/compound/6857459)")
        st.code(CHOLANE_REFERENCE_SMILES, language=None)
    with st.expander("Need SMILES or a MOL file?"):
        st.markdown(
            "Look up an existing compound in [PubChem](https://pubchem.ncbi.nlm.nih.gov/) "
            "and paste its SMILES. For a new drawing, use a separately installed "
            "[Ketcher Standalone](https://github.com/epam/ketcher/releases/tag/v3.21.0) "
            "or [JSME](https://jsme-editor.github.io/) editor, then export a MOL file "
            "and choose **MOL block → Open MOL file**. Review the stereochemistry before registering."
        )
    state = st.session_state
    if message := state.pop("library_message", None):
        st.success(message)
    library = user_library()
    try:
        user_records, warnings = library.list()
        for warning in warnings:
            st.warning(warning)
    except LIBRARY_ERRORS as exc:
        st.warning(f"Could not open the user library: {exc}")
        user_records = []
    records = sorted((*predefined_molecules(), *user_records), key=lambda record: (record.origin, record.name.casefold()))
    render_library_transfer(library)
    try:
        templates = load_templates(resolve_path(state.template_path) if state.template_path else None)
    except (OSError, ValueError, yaml.YAMLError) as exc:
        st.warning(f"Additional templates could not be loaded: {exc}")
        templates = load_templates()
    share = state.generation_core_width
    left, right = st.columns((share, 100 - share))
    try:
        with left:
            _, core = _molecule_input("core", library, records, allow_editing=True)
            _viewer(core, templates)
        with right:
            _, modifier = _molecule_input("modifier", library, records, allow_editing=True)
            _viewer(modifier, templates)
    except (ValueError, RuntimeError) as exc:
        st.error(str(exc))
