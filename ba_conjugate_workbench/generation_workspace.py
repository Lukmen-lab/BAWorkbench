"""Generation workspace and predefined batch workflow."""

import streamlit as st

from ba_conjugate_workbench.generation_controls import WorkbenchGenerationRequest
from ba_conjugate_workbench.generation_jobs import start_batch_generation
from ba_conjugate_workbench.preferences import resolve_path, setting_widget
from ba_conjugate_workbench.targeted_workspace import render_targeted_generation


def render_generation():
    st.header("Generation")
    render_targeted_generation()
    with st.expander("Predefined batch generation"):
        render_batch_generation()


def render_batch_generation():
    mode = st.selectbox("Generation mode", ["primary_docking", "broad_covalent", "manual_review"], index=1, key="keep_generation_mode")
    core_label_to_key = {"7-oxo-CA": "7oxoCA", "7-oxo-CDCA": "7oxoCDCA", "CA": "CA", "CDCA": "CDCA", "DCA": "DCA", "LCA": "LCA", "UDCA": "UDCA"}
    selected_core_labels = st.multiselect("BA core selection", list(core_label_to_key), default=list(core_label_to_key), key="keep_ba_core_selection")
    max_dp = st.slider("Max saccharide DP", min_value=1, max_value=10, value=5, key="keep_max_saccharide_dp")
    include_reactive = st.checkbox("Include reactive candidates", value=True, key="keep_include_reactive_candidates")
    include_large = st.checkbox("Include large flexible candidates", value=True, key="keep_include_large_flexible_candidates")
    include_manual = st.checkbox("Include manual-review candidates", value=True, key="keep_include_manual_review_candidates")
    generation_output = setting_widget("generation_output", "Generation output folder")
    if st.button("Generate candidates", disabled=not selected_core_labels or not generation_output.strip()
                 or bool(st.session_state.get("generation_job"))):
        output = resolve_path(generation_output)
        if output.exists():
            st.error("Choose a new output directory to preserve the existing run.")
            return
        request = WorkbenchGenerationRequest(
            cores=[core_label_to_key[label] for label in selected_core_labels],
            mode=mode, output=output, max_saccharide_dp=max_dp, include_reactive=include_reactive,
            include_large_flexible=include_large, include_manual_review=include_manual,
            partners_path=resolve_path(st.session_state.partner_path) if st.session_state.partner_path else None,
        )
        start_batch_generation(request)
        st.rerun()
