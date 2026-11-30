"""Candidate selection, visualization, filters, and curation."""

import pandas as pd
import streamlit as st

from ba_conjugate_workbench.conformer_cache import cache_size, clear_cache, generate_conformer
from ba_conjugate_workbench.curation import CURATION_STATUSES, load_curation, save_curation, update_curation
from ba_conjugate_workbench.data_loader import load_qc_files
from ba_conjugate_workbench.filters import FilterSpec, apply_filters, column_options, warning_flag_options
from ba_conjugate_workbench.highlighting import large_flexible_warning
from ba_conjugate_workbench.library_ui import register_candidate
from ba_conjugate_workbench.preferences import resolve_path, setting_widget
from ba_conjugate_workbench.qc_view import qc_summary
from ba_conjugate_workbench.structure_2d import depiction_svg
from ba_conjugate_workbench.structure_3d import molblock_to_html
from ba_conjugate_workbench.table_view import DETAIL_COLUMNS, OPTIONAL_COLUMNS, candidate_id_from_selection, display_columns
from ba_conjugate_workbench.utils import candidate_smiles


def render_inspection(df, cache_dir):
    st.header("Inspection")
    mass_columns = [column for column in ("neutral_monoisotopic_mass", "mz_M_minus_H", "mz_M_plus_H") if column in df]
    peak = max((pd.to_numeric(df[column], errors="coerce").max() for column in mass_columns), default=0)
    mass_ceiling = float(max(2500, peak))
    with st.expander("Filtering"):
        spec = FilterSpec(
            cores=st.multiselect("Parent BA core", column_options(df, "parent_core_abbrev"), key="keep_filter_parent_ba_core"),
            categories=st.multiselect("Candidate category", column_options(df, "candidate_category"), key="keep_filter_candidate_category"),
            partners=st.multiselect("Partner molecule", column_options(df, "partner_name"), key="keep_filter_partner_molecule"),
            reaction_channels=st.multiselect("Reaction channel", column_options(df, "reaction_channel"), key="keep_filter_reaction_channel"),
            conjugation_sites=st.multiselect("Conjugation site", column_options(df, "conjugation_site"), key="keep_filter_conjugation_site"),
            modified_positions=st.multiselect("Modified position", column_options(df, "modified_position"), key="keep_filter_modified_position"),
            docking_statuses=st.multiselect("Docking status", column_options(df, "docking_status"), key="keep_filter_docking_status"),
            warning_flags=st.multiselect("Warning flags", warning_flag_options(df), key="keep_filter_warning_flags"),
            mass_range=tuple(st.slider("Neutral mass range", 0.0, mass_ceiling, (0.0, mass_ceiling), key="keep_filter_neutral_mass_range")) if not df.empty else (None, None),
            mz_minus_h_range=tuple(st.slider("m/z range [M-H]-", 0.0, mass_ceiling, (0.0, mass_ceiling), key="keep_filter_mz_minus")) if not df.empty else (None, None),
            mz_plus_h_range=tuple(st.slider("m/z range [M+H]+", 0.0, mass_ceiling, (0.0, mass_ceiling), key="keep_filter_mz_plus")) if not df.empty else (None, None),
            formula_contains_n=st.checkbox("Formula contains N", key="keep_filter_formula_contains_n"),
            formula_contains_s=st.checkbox("Formula contains S", key="keep_filter_formula_contains_s"),
            formula_contains_p=st.checkbox("Formula contains P", key="keep_filter_formula_contains_p"),
            manual_review_required={"Any": None, "Yes": True, "No": False}[st.selectbox("Manual review required", ["Any", "Yes", "No"], key="keep_manual_review_filter")],
            text_search=st.text_input("Text search", key="keep_filter_text_search"),
        )
    with st.expander("Visualization"):
        table_height = setting_widget("inspection_table_height", "Candidate table height", st.slider, min_value=240, max_value=1000, step=20)
        show_2d = setting_widget("show_2d", "Show 2D structure", st.checkbox)
        show_3d = setting_widget("show_3d", "Show 3D structure", st.checkbox)
        auto_3d = setting_widget("auto_3d", "Auto-generate 3D on row selection", st.checkbox)
        show_h = setting_widget("show_h", "Show hydrogens", st.checkbox)
        label_mode = setting_widget("label_mode", "Atom label mode", st.selectbox, options=["Off", "Element only", "Element + RDKit atom index", "BA conventional labels + atom indices"])
        setting_widget("highlight_core", "Highlight BA core", st.checkbox)
        setting_widget("highlight_partner", "Highlight partner group", st.checkbox)
        setting_widget("highlight_bond", "Highlight new bond", st.checkbox)
        setting_widget("highlight_site", "Highlight modified site", st.checkbox)
        try:
            if st.button("Clear conformer cache"):
                clear_cache(cache_dir)
                st.success("Conformer cache cleared.")
            count, size_bytes = cache_size(cache_dir)
            st.caption(f"Conformer cache: {count} files, {size_bytes / 1024:.1f} KB")
        except OSError as exc:
            st.warning(f"Conformer cache unavailable: {exc}")
    highlights = {
        "show_core": st.session_state.highlight_core,
        "show_partner": st.session_state.highlight_partner,
        "show_bond": st.session_state.highlight_bond,
        "show_site": st.session_state.highlight_site,
    }
    st.session_state.filter_spec = spec
    visible = apply_filters(df, spec) if not df.empty else df
    top_cols = st.columns(6)
    top_cols[0].metric("Total loaded", len(df))
    top_cols[1].metric("Visible", len(visible))
    top_cols[2].metric("Docking-ready", int((visible.get("docking_ready", pd.Series(dtype=bool)).astype(str).str.lower() == "true").sum()) if not visible.empty and "docking_ready" in visible else 0)
    top_cols[3].metric("Manual review", int((visible.get("manual_review_required", pd.Series(dtype=bool)).astype(str).str.lower() == "true").sum()) if not visible.empty and "manual_review_required" in visible else 0)
    mass_values = pd.to_numeric(visible.get("neutral_monoisotopic_mass", pd.Series(dtype=float)), errors="coerce") if not visible.empty else pd.Series(dtype=float)
    top_cols[4].metric("Mass min", f"{mass_values.min():.2f}" if not mass_values.empty else "NA")
    top_cols[5].metric("Mass max", f"{mass_values.max():.2f}" if not mass_values.empty else "NA")
    st.caption(f"Current run folder: {st.session_state.run_folder} | Last loaded file: {st.session_state.last_loaded_file or 'none'}")

    with st.expander("QC Summary", expanded=False):
        try:
            qc = load_qc_files(resolve_path(st.session_state.run_folder)) if st.session_state.run_folder not in {"", "Bundled example"} else {}
            st.json(qc_summary(qc, df))
        except (OSError, ValueError) as exc:
            st.warning(f"Could not load QC files: {exc}")

    st.subheader("Candidate Table")
    optional = st.multiselect("Additional columns", [c for c in OPTIONAL_COLUMNS if c in visible.columns], key="keep_additional_columns")
    st.caption("Click a row to update Selected Candidate Details. Click a column header to sort.")
    table_df = visible[display_columns(visible, optional)].copy().reset_index(drop=True) if not visible.empty else visible.copy()
    table_event = st.dataframe(
        table_df,
        hide_index=True,
        width="stretch",
        height=table_height,
        key=f"candidate_table{st.session_state.get('table_revision', '')}",
        on_select="rerun",
        selection_mode="single-row",
    )
    selected_candidate_id = candidate_id_from_selection(table_df, list(table_event.selection.rows))
    visible_candidate_ids = set(visible["candidate_id"].astype(str)) if not visible.empty and "candidate_id" in visible else set()
    if selected_candidate_id is not None:
        st.session_state.selected_candidate_id = selected_candidate_id
    elif st.session_state.selected_candidate_id not in visible_candidate_ids:
        st.session_state.selected_candidate_id = str(visible.iloc[0]["candidate_id"]) if visible_candidate_ids else ""

    selected_row = None
    if st.session_state.selected_candidate_id and not df.empty:
        matches = df[df["candidate_id"].astype(str) == st.session_state.selected_candidate_id]
        if not matches.empty:
            selected_row = matches.iloc[0].to_dict()

    st.subheader("Selected Candidate Details")
    if selected_row is None:
        st.info("Select a candidate row to inspect structures and metadata.")
    else:
        detail_cols = st.columns(2)
        details = {k: selected_row.get(k, "") for k in DETAIL_COLUMNS if k in selected_row}
        detail_cols[0].json(details)
        smiles = candidate_smiles(selected_row)
        if smiles:
            detail_cols[1].code(smiles, language="text")
        if selected_row.get("generation_provenance"):
            with st.expander("Generation provenance"):
                st.json(selected_row["generation_provenance"])
        register_candidate(selected_row)
        warning = large_flexible_warning(selected_row)
        if warning:
            st.warning(warning)

        left, right = st.columns(2)
        with left:
            st.markdown("**Highlighted 2D Structure**")
            if show_2d:
                svg, warnings = depiction_svg(selected_row, label_mode=label_mode, **highlights)
                for warning_text in warnings:
                    st.warning(warning_text)
                if svg:
                    st.iframe(svg, height=440)
                    st.download_button("Download 2D SVG", svg, file_name=f"{selected_row['candidate_id']}.svg", mime="image/svg+xml")
        with right:
            st.markdown("**Interactive 3D Structure**")
            if show_3d:
                make_3d = st.button("Generate 3D conformer")
                conformer_key = (smiles, str(cache_dir), show_h)
                if make_3d or (auto_3d and st.session_state.get("conformer_key") != conformer_key):
                    with st.spinner("Generating or loading 3D conformer..."):
                        result = generate_conformer(smiles, cache_dir, show_hydrogens=show_h)
                    st.session_state.last_3d_result = result
                    st.session_state.conformer_key = conformer_key
                result = st.session_state.last_3d_result if st.session_state.get("conformer_key") == conformer_key else None
                if result is None:
                    st.info("Click Generate 3D conformer to create or load a cached conformer.")
                elif result.error:
                    st.error(result.error)
                else:
                    for msg in result.status_messages:
                        st.info(msg)
                    st.iframe(molblock_to_html(result.mol_block, selected_row, label_mode=label_mode), height=560)
                    st.caption("Computational conformer. Drag to rotate or pan, and scroll to zoom.")

        st.subheader("Curation")
        curation_folder = resolve_path(st.session_state.curation_folder)
        curation_path = curation_folder / "curation_state.tsv"
        selected_detail_id = str(selected_row["candidate_id"])
        if st.session_state.last_detail_candidate_id != selected_detail_id:
            status = str(selected_row.get("curation_status", "unreviewed"))
            st.session_state.curation_status_input = status if status in CURATION_STATUSES else "unreviewed"
            st.session_state.reviewer_input = str(selected_row.get("reviewer", ""))
            st.session_state.curation_notes_input = str(selected_row.get("curation_notes", ""))
            st.session_state.last_detail_candidate_id = selected_detail_id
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
                st.success(f"Curation saved to {curation_path}")
