"""Local Streamlit entry point and shared workspace state."""

from importlib.resources import files
from pathlib import Path

import pandas as pd
import streamlit as st

from ba_conjugate_workbench.curation import load_curation, merge_curation
from ba_conjugate_workbench.data_loader import discover_run_folders, load_candidate_file, load_run_folder
from ba_conjugate_workbench.export_workspace import render_export
from ba_conjugate_workbench.generation_workspace import render_generation
from ba_conjugate_workbench.generation_jobs import show_generation_progress
from ba_conjugate_workbench.inspection_workspace import render_inspection
from ba_conjugate_workbench.preferences import (
    init_preferences, render_preferences, resolve_path, save_preferences, setting_widget,
)
from ba_conjugate_workbench.process_control import schedule_workbench_shutdown
from ba_conjugate_workbench.state import init_state


def reset_selection():
    st.session_state.selected_candidate_id = ""
    st.session_state.last_detail_candidate_id = ""
    st.session_state.last_3d_result = None
    st.session_state.pop("conformer_key", None)
    st.session_state.table_revision = st.session_state.get("table_revision", 0) + 1


def run_changed():
    st.session_state.pop("temporary_products", None)
    st.session_state.candidate_file = ""
    reset_selection()


def render_load_controls():
    with st.expander("Load generated results"):
        search = st.session_state.run_search_root
        try:
            root = resolve_path(search) if st.session_state.project_directory else Path(search).expanduser()
            options = discover_run_folders(root)
        except OSError as exc:
            st.warning(f"Could not search run folders: {exc}")
            options = []
        current = st.session_state.run_folder
        if current and current not in options:
            options.insert(0, current)
        setting_widget(
            "run_folder", "Load existing run folder", st.selectbox, run_changed,
            options=options, accept_new_options=True, filter_mode="fuzzy",
            placeholder="Select or enter a run folder",
        )
        def file_changed():
            st.session_state.pop("temporary_products", None)
            reset_selection()
        setting_widget("candidate_file", "Load candidates_full.tsv/csv/json", on_change=file_changed)
        if st.button("Reload"):
            reset_selection()
            st.session_state.pop("loaded_source", None)


def load_current():
    state = st.session_state
    temporary = state.get("temporary_products")
    if temporary is not None:
        frame = pd.DataFrame.from_records(temporary)
        if frame.empty:
            return frame
        try:
            return merge_curation(frame, load_curation(resolve_path(state.curation_folder) / "curation_state.tsv"))
        except (OSError, ValueError) as exc:
            st.warning(f"Could not load curation: {exc}")
            return frame
    try:
        if not state.candidate_file and not state.run_folder:
            return pd.DataFrame()
        if state.candidate_file:
            path = resolve_path(state.candidate_file)
            load = load_candidate_file
        else:
            path = resolve_path(state.run_folder)
            load = load_run_folder
            if state.run_folder == "Bundled example":
                path = Path(str(files("ba_conjugate_workbench").joinpath("example_candidates.csv")))
                load = load_candidate_file
        stamp_path = state.loaded_source[1].source_path if state.get("loaded_source") else path
        fingerprint = (path, stamp_path, stamp_path.stat().st_mtime_ns) if stamp_path.is_file() else None
        if fingerprint is None or not state.get("loaded_source") or state.loaded_source[0] != fingerprint:
            result = load(path)
            fingerprint = (path, result.source_path, result.source_path.stat().st_mtime_ns)
            state.loaded_source = (fingerprint, result)
        result = state.loaded_source[1]
        for warning in result.warnings:
            st.warning(warning)
        state.last_loaded_file = str(result.source_path)
    except (OSError, ValueError) as exc:
        st.warning(f"Could not load candidates: {exc}")
        return pd.DataFrame()
    try:
        curation = load_curation(resolve_path(state.curation_folder) / "curation_state.tsv")
        return merge_curation(result.candidates, curation)
    except (OSError, ValueError) as exc:
        st.warning(f"Could not load curation: {exc}")
        return result.candidates


def main():
    st.set_page_config(page_title="Bile Acid Conjugate Workbench", layout="wide", initial_sidebar_state="expanded")
    init_preferences()
    init_state(st)
    if st.session_state.pop("pending_product_selection_reset", False):
        reset_selection()
    if pending := st.session_state.pop("pending_run_folder", None):
        st.session_state.run_folder = str(pending)
        run_changed()
        save_preferences()
    if pending := st.session_state.pop("pending_workspace", None):
        st.session_state.workspace = pending
        save_preferences()
    st.title("Bile Acid Conjugate Workbench")
    with st.sidebar:
        workspace = setting_widget("workspace", "Workspace", st.radio, options=["Generation", "Inspection", "Export"])
        if st.button("Terminate Workbench", help="Save settings and stop the local server."):
            save_preferences()
            schedule_workbench_shutdown()
            st.success("Workbench is shutting down.")
            st.stop()
    if st.session_state.get("preference_error"):
        st.warning(st.session_state.preference_error)
    if message := st.session_state.pop("generation_message", None):
        st.success(message)
    if error := st.session_state.pop("generation_error", None):
        st.error(error)
    if st.session_state.get("generation_job"):
        show_generation_progress()
    if workspace == "Inspection" and "generation_outcomes" in st.session_state:
        with st.expander("Most recent selected-generation report"):
            st.json(st.session_state.generation_outcomes, expanded=False)
    render_preferences()
    if workspace == "Generation":
        render_generation()
    else:
        st.session_state.restore_approval_widget = True
    if workspace != "Generation":
        cache_dir = resolve_path(st.session_state.cache_folder)
        if workspace == "Inspection":
            render_load_controls()
            render_inspection(load_current(), cache_dir)
        else:
            try:
                render_export(load_current(), cache_dir)
            except (OSError, ValueError) as exc:
                st.error(f"Export failed: {exc}")


if __name__ == "__main__":
    main()
