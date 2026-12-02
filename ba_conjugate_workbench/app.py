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
    ADD_WORKSPACE, GENERATION_WORKSPACE, LOAD_WORKSPACE, WORKSPACES, init_preferences, render_preferences,
    resolve_path, save_preferences, setting_widget,
)
from ba_conjugate_workbench.path_picker import path_picker
from ba_conjugate_workbench.process_control import schedule_workbench_shutdown
from ba_conjugate_workbench.state import init_state
from ba_conjugate_workbench.targeted_workspace import render_library_workspace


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


def open_run(folder=None, candidate_file=None):
    if candidate_file:
        result = load_candidate_file(resolve_path(candidate_file))
    elif folder == "Bundled example":
        result = load_candidate_file(Path(str(files("ba_conjugate_workbench").joinpath("example_candidates.csv"))))
    else:
        result = load_run_folder(resolve_path(folder))
    if candidate_file:
        st.session_state.run_folder = str(result.source_path.parent)
    elif folder is not None:
        st.session_state.run_folder = folder
    run_changed()
    st.session_state.candidate_file = candidate_file or ""
    st.session_state.pop("loaded_source", None)
    st.session_state.pending_discovered_run = st.session_state.run_folder
    st.session_state.pending_workspace = "Inspection"
    st.session_state.generation_message = f"Loaded {len(result.candidates):,} candidates from {result.source_path.name}."
    save_preferences()


def render_load_controls():
    st.header(LOAD_WORKSPACE)
    root = resolve_path(st.session_state.run_search_root)
    try:
        options = discover_run_folders(root)
        if st.session_state.run_search_root == "outputs" and not st.session_state.project_directory:
            parent = Path.cwd().parent
            if (parent / "ba_conjugate_generator").is_dir():
                options.extend(discover_run_folders(parent / "outputs"))
    except OSError as exc:
        st.warning(f"Could not search run folders: {exc}")
        options = []
    current = st.session_state.run_folder
    options = list(dict.fromkeys(["Bundled example", *([current] if current else []), *options]))
    if pending := st.session_state.pop("pending_discovered_run", None):
        st.session_state.keep_discovered_run = pending
    if st.session_state.get("keep_discovered_run") not in options:
        st.session_state.keep_discovered_run = current or "Bundled example"
    discovered = st.selectbox("Load existing run folder", options, key="keep_discovered_run", filter_mode="fuzzy")
    if st.button("Load selected run"):
        try:
            open_run(folder=discovered)
        except (OSError, ValueError) as exc:
            st.error(f"Could not load candidates: {exc}")
        else:
            st.rerun()
    run_path = current if current != "Bundled example" else ""
    path_picker("load_run", "Browse for a run folder", run_path, root,
                lambda path: open_run(folder=path), allow_new=False)
    path_picker("load_candidate_file", "Browse for a candidate file", st.session_state.candidate_file,
                resolve_path(run_path) if run_path else root, lambda path: open_run(candidate_file=path),
                directory=False, allow_new=False, suffixes=(".tsv", ".csv", ".json"))
    if st.button("Reload current source"):
        try:
            open_run(folder=current, candidate_file=st.session_state.candidate_file)
        except (OSError, ValueError) as exc:
            st.error(f"Could not load candidates: {exc}")
        else:
            st.rerun()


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
        workspace = setting_widget("workspace", "Workspace", st.radio, options=WORKSPACES)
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
    if workspace == GENERATION_WORKSPACE:
        render_generation()
    else:
        st.session_state.restore_approval_widget = True
    if workspace == ADD_WORKSPACE:
        render_library_workspace()
    if workspace == LOAD_WORKSPACE:
        render_load_controls()
    if workspace in {"Inspection", "Export"}:
        cache_dir = resolve_path(st.session_state.cache_folder)
        if workspace == "Inspection":
            render_inspection(load_current(), cache_dir)
        else:
            try:
                render_export(load_current(), cache_dir)
            except (OSError, ValueError) as exc:
                st.error(f"Export failed: {exc}")


if __name__ == "__main__":
    main()
