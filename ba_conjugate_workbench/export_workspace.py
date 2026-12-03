"""Candidate and downstream export controls."""

import pandas as pd
import streamlit as st

from ba_conjugate_generator.exports import export_boltz_ligands
from ba_conjugate_workbench.curation import CURATION_STATUSES, load_curation, save_curation, update_curation
from ba_conjugate_workbench.exports import export_docking_smiles, export_metadata_json, export_sdf, export_table
from ba_conjugate_workbench.filters import FilterSpec, apply_filters, column_options, warning_flag_options
from ba_conjugate_workbench.preferences import path_setting, resolve_path
from ba_conjugate_workbench.selection_widgets import multiselect_with_all


def _filter_choices(label, options, key):
    state = st.session_state
    state[key] = [value for value in state.get(key, []) if value in options]
    return multiselect_with_all(label, options, key=key)


def _mass_filter(label, ceiling, key):
    state = st.session_state
    previous = state.get(key, (0.0, ceiling))
    state[key] = tuple(max(0.0, min(value, ceiling)) for value in previous)
    return tuple(st.slider(label, 0.0, ceiling, key=key))


def render_curation_filters(df):
    mass_columns = [column for column in ("neutral_monoisotopic_mass", "mz_M_minus_H", "mz_M_plus_H") if column in df]
    peaks = [pd.to_numeric(df[column], errors="coerce").max() for column in mass_columns]
    peak = max((value for value in peaks if pd.notna(value) and value < float("inf")), default=0)
    mass_ceiling = float(max(2500, peak))
    with st.expander("Curation filters"):
        spec = FilterSpec(
            cores=_filter_choices("Parent BA core", column_options(df, "parent_core_abbrev"), key="keep_filter_parent_ba_core"),
            categories=_filter_choices("Candidate category", column_options(df, "candidate_category"), key="keep_filter_candidate_category"),
            partners=_filter_choices("Partner molecule", column_options(df, "partner_name"), key="keep_filter_partner_molecule"),
            reaction_channels=_filter_choices("Reaction channel", column_options(df, "reaction_channel"), key="keep_filter_reaction_channel"),
            conjugation_sites=_filter_choices("Conjugation site", column_options(df, "conjugation_site"), key="keep_filter_conjugation_site"),
            modified_positions=_filter_choices("Modified position", column_options(df, "modified_position"), key="keep_filter_modified_position"),
            docking_statuses=_filter_choices("Docking status", column_options(df, "docking_status"), key="keep_filter_docking_status"),
            warning_flags=_filter_choices("Warning flags", warning_flag_options(df), key="keep_filter_warning_flags"),
            mass_range=_mass_filter("Neutral mass range", mass_ceiling, "keep_filter_neutral_mass_range") if not df.empty else (None, None),
            mz_minus_h_range=_mass_filter("m/z range [M-H]-", mass_ceiling, "keep_filter_mz_minus") if not df.empty else (None, None),
            mz_plus_h_range=_mass_filter("m/z range [M+H]+", mass_ceiling, "keep_filter_mz_plus") if not df.empty else (None, None),
            formula_contains_n=st.checkbox("Formula contains N", key="keep_filter_formula_contains_n"),
            formula_contains_s=st.checkbox("Formula contains S", key="keep_filter_formula_contains_s"),
            formula_contains_p=st.checkbox("Formula contains P", key="keep_filter_formula_contains_p"),
            manual_review_required={"Any": None, "Yes": True, "No": False}[st.selectbox("Manual review required", ["Any", "Yes", "No"], key="keep_manual_review_filter")],
            curation_statuses=_filter_choices("Curation status filter", CURATION_STATUSES, key="keep_filter_curation_status"),
            reviewers=_filter_choices("Reviewer filter", column_options(df, "reviewer"), key="keep_filter_reviewer"),
            text_search=st.text_input("Text search", key="keep_filter_text_search"),
        )
    return apply_filters(df, spec) if not df.empty else df


def render_curation(visible, curation_path):
    st.subheader("Curation")
    if visible.empty:
        st.info("No candidates match the current filters.")
        return visible
    state = st.session_state
    choices = {
        str(row["candidate_id"]): str(row.get("candidate_name") or row["candidate_id"])
        for _, row in visible.iterrows()
    }
    if state.get("keep_curation_candidate") not in choices or state.get("curation_picker_source") != state.selected_candidate_id:
        state.keep_curation_candidate = state.selected_candidate_id if state.selected_candidate_id in choices else next(iter(choices))
    state.curation_picker_source = state.selected_candidate_id
    selected = st.selectbox("Candidate to curate", list(choices), key="keep_curation_candidate",
                            format_func=lambda key: f"{choices[key]} · {key}", filter_mode="fuzzy")
    selected_export = visible[visible["candidate_id"].astype(str) == selected]
    selected_row = selected_export.iloc[0].to_dict()
    st.markdown("**Curation status and notes**")
    selected_detail_id = str(selected_row["candidate_id"])
    if st.session_state.get("last_curated_draft") != (str(curation_path), selected_detail_id):
        status = str(selected_row.get("curation_status", "unreviewed"))
        st.session_state.curation_status_input = status if status in CURATION_STATUSES else "unreviewed"
        st.session_state.reviewer_input = str(selected_row.get("reviewer", ""))
        st.session_state.curation_notes_input = str(selected_row.get("curation_notes", ""))
        st.session_state.last_curated_draft = str(curation_path), selected_detail_id
    cur_status = st.selectbox("Curation status", CURATION_STATUSES, key="curation_status_input")
    reviewer = st.text_input("Reviewer", key="reviewer_input")
    notes = st.text_area("Curation notes", height=120, key="curation_notes_input")
    if st.button("Save curation for selected"):
        curation_df = load_curation(curation_path)
        curation_df = update_curation(curation_df, str(selected_row["candidate_id"]), cur_status, notes, reviewer)
        try:
            save_curation(curation_df, curation_path)
        except OSError as exc:
            st.error(f"Could not save curation: {exc}")
        else:
            st.session_state.curation_saved_message = f"Curation saved to {curation_path}"
            st.rerun()
    return selected_export


def render_export(df, cache_dir):
    st.header("Export")
    if message := st.session_state.pop("curation_saved_message", None):
        st.success(message)
    path_setting("curation_folder", "Curation directory")
    curation_path = resolve_path(st.session_state.curation_folder) / "curation_state.tsv"
    visible = render_curation_filters(df)
    st.caption(f"{len(visible):,} of {len(df):,} candidates match the curation filters.")
    selected_export = render_curation(visible, curation_path)
    st.subheader("Export files")
    path_setting("export_folder", "Export directory")
    out_dir = resolve_path(st.session_state.export_folder)
    scope = st.radio("Candidate selection", ["Selected candidate", "Visible candidates", "Curated candidates"], horizontal=True, key="keep_export_scope")
    if scope == "Visible candidates":
        selected_export = visible
    elif scope == "Curated candidates":
        selected_export = visible[visible["curation_status"] != "unreviewed"] if "curation_status" in visible else visible.iloc[:0]
    st.caption(f"{len(selected_export)} candidates selected for export.")
    boltz = path_setting("boltz_folder", "Boltz ligand export directory")
    if st.button("Export Boltz ligand YAML", disabled=selected_export.empty or not boltz.strip()):
        count = export_boltz_ligands(selected_export.to_dict(orient="records"), resolve_path(boltz), overwrite=False)
        st.success(f"Exported {count} ligand YAML files.")

    if st.button("Export visible candidates"):
        export_table(visible, out_dir / "visible_candidates.tsv")
        st.success("Exported visible_candidates.tsv")
    if st.button("Export selected candidates"):
        export_table(selected_export, out_dir / "selected_candidates.tsv")
        st.success("Exported selected_candidates.tsv")
    if st.button("Export selected docking SMILES"):
        export_docking_smiles(selected_export, out_dir / "curated_smiles_for_docking.tsv")
        st.success("Exported curated_smiles_for_docking.tsv")
    if st.button("Export curation notes"):
        export_table(load_curation(curation_path), out_dir / "curation_state.tsv")
        st.success("Exported curation_state.tsv")
    if st.button("Export manual review list"):
        manual = visible[visible["curation_status"] == "manual_review"] if "curation_status" in visible else visible.iloc[:0]
        export_table(manual, out_dir / "manual_review_notes.tsv")
        st.success("Exported manual_review_notes.tsv")
    if st.button("Export curated metadata JSON"):
        curated = visible[visible["curation_status"] != "unreviewed"] if "curation_status" in visible else visible.iloc[:0]
        export_metadata_json(curated, out_dir / "curated_candidates_metadata.json")
        st.success("Exported curated_candidates_metadata.json")
    if st.button("Export selected 3D SDF"):
        if len(selected_export) > 50:
            st.warning("Large SDF export requested. This may take a while.")
        path, messages = export_sdf(selected_export, out_dir / "selected_ligands.sdf", cache_dir)
        st.success(f"Exported {path}")
        for msg in messages:
            st.warning(msg)
