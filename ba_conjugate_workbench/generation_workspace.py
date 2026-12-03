"""Generation workspace and predefined batch workflow."""

import streamlit as st

from ba_conjugate_generator.config import BATCH_CHANNELS
from ba_conjugate_generator.cores import CORE_REGISTRY

from ba_conjugate_workbench.generation_controls import WorkbenchGenerationRequest
from ba_conjugate_workbench.generation_jobs import start_batch_generation
from ba_conjugate_workbench.preferences import path_setting, resolve_path
from ba_conjugate_workbench.selection_widgets import bulk_selection_buttons, multiselect_with_all
from ba_conjugate_workbench.targeted_workspace import render_targeted_generation


def render_generation():
    st.header("Generate conjugations")
    workflow = st.radio(
        "Generation workflow", ("Selected modifications", "Predefined bile acid reactions"),
        key="keep_generation_workflow", horizontal=True,
    )
    if workflow == "Predefined bile acid reactions":
        st.session_state.restore_approval_widget = True
        render_batch_generation()
    else:
        render_targeted_generation()


def render_batch_generation():
    mode = st.selectbox("Generation mode", ["primary_docking", "broad_covalent", "manual_review"], index=1, key="keep_generation_mode")
    legacy_labels = {"7oxoCA": "7-oxo-CA", "7oxoCDCA": "7-oxo-CDCA"}
    core_label_to_key = {legacy_labels.get(key, key): key for key in CORE_REGISTRY}
    st.session_state.setdefault("keep_ba_core_selection", list(core_label_to_key))
    selected_core_labels = multiselect_with_all("BA core selection", core_label_to_key, key="keep_ba_core_selection")
    st.subheader("Predefined reaction channels")
    options = list(BATCH_CHANNELS)
    if mode == "primary_docking":
        st.caption("Primary docking uses C24 amides, C24 esters, O-acylation, and compatible saccharide glycosides.")
    bulk = bulk_selection_buttons("batch_channels", select_label="Select all channels")
    for channel in options:
        key = f"keep_legacy_channel_{channel}"
        if bulk is not None:
            st.session_state[key] = bulk
        else:
            st.session_state.setdefault(key, True)
    left, right = st.columns(2)
    channels = frozenset(
        channel for index, channel in enumerate(options)
        if (left if index < len(options) // 2 else right).checkbox(
            BATCH_CHANNELS[channel], key=f"keep_legacy_channel_{channel}"
        )
    )
    max_dp = st.slider("Max saccharide DP", min_value=1, max_value=10, value=5, key="keep_max_saccharide_dp")
    include_reactive = st.checkbox("Include reactive candidates", value=True, key="keep_include_reactive_candidates")
    include_large = st.checkbox("Include large flexible candidates", value=True, key="keep_include_large_flexible_candidates")
    include_manual = st.checkbox("Include manual-review candidates", value=True, key="keep_include_manual_review_candidates")
    generation_output = path_setting("generation_output", "Generation output folder")
    if st.button("Generate candidates", disabled=not selected_core_labels or not generation_output.strip()
                 or bool(st.session_state.get("generation_job"))):
        output = resolve_path(generation_output)
        request = WorkbenchGenerationRequest(
            cores=[core_label_to_key[label] for label in selected_core_labels],
            mode=mode, output=output, max_saccharide_dp=max_dp, include_reactive=include_reactive,
            include_large_flexible=include_large, include_manual_review=include_manual, enabled_channels=channels,
            partners_path=resolve_path(st.session_state.partner_path) if st.session_state.partner_path else None,
        )
        try:
            start_batch_generation(request)
        except OSError as exc:
            st.error(str(exc))
        else:
            st.rerun()
