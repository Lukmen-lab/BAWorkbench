"""Candidate selection, details, and visualization."""

import pandas as pd
import streamlit as st

from ba_conjugate_workbench.conformer_cache import cache_size, clear_cache, generate_conformer
from ba_conjugate_workbench.data_loader import load_qc_files
from ba_conjugate_workbench.highlighting import large_flexible_warning
from ba_conjugate_workbench.library_ui import register_candidate
from ba_conjugate_workbench.preferences import resolve_path, setting_widget
from ba_conjugate_workbench.qc_view import qc_summary
from ba_conjugate_workbench.selection_widgets import multiselect_with_all
from ba_conjugate_workbench.structure_2d import depiction_svg
from ba_conjugate_workbench.structure_3d import molblock_to_html
from ba_conjugate_workbench.table_view import DETAIL_COLUMNS, OPTIONAL_COLUMNS, candidate_id_from_selection, display_columns
from ba_conjugate_workbench.utils import candidate_smiles


def render_visualization_settings(cache_dir):
    with st.expander("Visualization"):
        setting_widget("inspection_table_height", "Candidate table height", st.slider, min_value=240, max_value=1000, step=20)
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
    return show_2d, show_3d, auto_3d, show_h, label_mode, highlights


def render_inspection(df, cache_dir):
    st.header("Inspection")
    visible = df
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
    optional = multiselect_with_all("Additional columns", [c for c in OPTIONAL_COLUMNS if c in visible.columns], key="keep_additional_columns")
    st.caption("Click a row to update Selected Candidate Details. Click a column header to sort.")
    table_df = visible[display_columns(visible, optional)].copy().reset_index(drop=True) if not visible.empty else visible.copy()
    table_key = f"candidate_table{st.session_state.get('table_revision', '')}"
    table_event = st.dataframe(
        table_df,
        hide_index=True,
        width="stretch",
        height=st.session_state.inspection_table_height,
        key=table_key,
        on_select="rerun",
        selection_mode="single-row",
    )
    selected_candidate_id = candidate_id_from_selection(table_df, list(table_event.selection.rows))
    visible_candidate_ids = set(visible["candidate_id"].astype(str)) if not visible.empty and "candidate_id" in visible else set()
    state = st.session_state
    if state.get("inspection_table_key") != table_key:
        state.inspection_table_key = table_key
        state.inspection_row_selected = False
        state.inspection_selection_cleared = False
    if selected_candidate_id is not None:
        state.selected_candidate_id = selected_candidate_id
        state.inspection_row_selected = True
        state.inspection_selection_cleared = False
    elif state.inspection_row_selected:
        state.selected_candidate_id = ""
        state.last_detail_candidate_id = ""
        state.last_3d_result = None
        state.pop("conformer_key", None)
        state.inspection_row_selected = False
        state.inspection_selection_cleared = True
    elif not state.inspection_selection_cleared and state.selected_candidate_id not in visible_candidate_ids:
        state.selected_candidate_id = str(visible.iloc[0]["candidate_id"]) if visible_candidate_ids else ""

    selected_row = None
    if st.session_state.selected_candidate_id and not df.empty:
        matches = df[df["candidate_id"].astype(str) == st.session_state.selected_candidate_id]
        if not matches.empty:
            selected_row = matches.iloc[0].to_dict()

    if selected_row is not None:
        st.session_state.last_detail_candidate_id = str(selected_row["candidate_id"])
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

    show_2d, show_3d, auto_3d, show_h, label_mode, highlights = render_visualization_settings(cache_dir)
    if selected_row is not None:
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
                controls = st.empty()
                conformer_key = (smiles, str(cache_dir), show_h)
                same_conformer = st.session_state.get("conformer_key") == conformer_key
                result = st.session_state.last_3d_result if same_conformer else None
                make_3d = False
                if result is None or result.error:
                    with controls.container():
                        make_3d = st.button("Generate 3D conformer")
                        st.info("Click Generate 3D conformer to create or load a cached conformer.")
                if make_3d or (auto_3d and not same_conformer):
                    with st.spinner("Generating or loading 3D conformer..."):
                        result = generate_conformer(smiles, cache_dir, show_hydrogens=show_h)
                    st.session_state.last_3d_result = result
                    st.session_state.conformer_key = conformer_key
                if result is not None and result.error:
                    st.error(result.error)
                elif result is not None:
                    controls.empty()
                    st.iframe(molblock_to_html(result.mol_block, selected_row, label_mode=label_mode, **highlights), height=560)
                    if result.status_messages:
                        status = " ... ".join(
                            message.rstrip(".") for message in result.status_messages
                        )
                        st.info(f"{status}.")
                    st.caption("Computational conformer. Drag to rotate or pan, and scroll to zoom.")
