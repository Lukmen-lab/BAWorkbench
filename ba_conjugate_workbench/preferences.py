"""Versioned local settings and Streamlit preference widgets."""

from __future__ import annotations

import json
import os
from pathlib import Path
from tempfile import NamedTemporaryFile

import streamlit as st

from .path_picker import path_picker


LOAD_WORKSPACE = "Load conjugations from previous run"
ADD_WORKSPACE = "Add new core/modifier"
GENERATION_WORKSPACE = "Generate conjugations"
WORKSPACES = (GENERATION_WORKSPACE, ADD_WORKSPACE, LOAD_WORKSPACE, "Inspection", "Export")
FILE_PATHS = {
    "library_path": (),
    "template_path": (".yaml", ".yml"),
    "partner_path": (".yaml", ".yml", ".json"),
    "library_transfer": (),
}

PATH_LABELS = {
    "project_directory": "Project / working directory",
    "run_search_root": "Run discovery directory",
    "generation_output": "Predefined batch output folder",
    "selected_output": "Selected modifications output folder",
    "curation_folder": "Curation directory",
    "export_folder": "Export directory",
    "boltz_folder": "Boltz ligand export directory",
    "cache_folder": "Conformer cache directory",
    "library_path": "User library database",
    "template_path": "Additional reaction template file",
    "partner_path": "Predefined batch partner input file",
    "library_transfer": "Library backup / import file",
}

DEFAULTS = {
    "project_directory": "",
    "run_search_root": "outputs",
    "run_folder": "Bundled example",
    "candidate_file": "",
    "generation_output": "outputs/workbench_run",
    "selected_output": "outputs/selected_modifications",
    "curation_folder": "outputs/workbench_curation",
    "export_folder": "outputs/workbench_curation",
    "boltz_folder": "outputs/workbench_curation/boltz_ligands",
    "cache_folder": "cache/conformer_cache",
    "library_path": "",
    "template_path": "",
    "partner_path": "",
    "library_transfer": "",
    "workspace": "Inspection",
    "show_2d": True,
    "show_3d": True,
    "auto_3d": False,
    "show_h": True,
    "label_mode": "Off",
    "highlight_core": True,
    "highlight_partner": True,
    "highlight_bond": True,
    "highlight_site": True,
    "generation_numbers": True,
    "generation_elements": True,
    "generation_h": False,
    "generation_groups": True,
    "generation_sites": True,
    "generation_stereo": True,
    "generation_core_width": 50,
    "inspection_table_height": 520,
}


def data_directory() -> Path:
    override = os.environ.get("BAWORKBENCH_HOME")
    if override:
        return Path(override)
    local = os.environ.get("LOCALAPPDATA") or os.environ.get("XDG_DATA_HOME")
    return (Path(local) if local else Path.home() / ".local" / "share") / "BAWorkbench"


def read_settings(path: Path) -> dict:
    try:
        with path.open(encoding="utf-8") as stream:
            document = json.load(stream)
    except FileNotFoundError:
        return DEFAULTS.copy()
    if not isinstance(document, dict) or document.get("version") != 1 or not isinstance(document.get("settings"), dict):
        raise ValueError("Unsupported settings schema")
    values = document["settings"]
    settings = {key: values[key] if type(values.get(key)) is type(default) else default for key, default in DEFAULTS.items()}
    if settings["workspace"] == "Generation":
        settings["workspace"] = GENERATION_WORKSPACE
    if settings["workspace"] not in WORKSPACES:
        settings["workspace"] = DEFAULTS["workspace"]
    settings["generation_core_width"] = max(30, min(70, settings["generation_core_width"]))
    settings["inspection_table_height"] = max(240, min(1000, settings["inspection_table_height"]))
    return settings


def write_settings(path: Path, values: dict) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    temp_path = None
    try:
        with NamedTemporaryFile(mode="w", encoding="utf-8", dir=path.parent, delete=False) as stream:
            temp_path = Path(stream.name)
            json.dump({"version": 1, "settings": values}, stream, ensure_ascii=False, indent=2)
            stream.flush()
            os.fsync(stream.fileno())
        os.replace(temp_path, path)
    finally:
        if temp_path is not None:
            temp_path.unlink(missing_ok=True)


def init_preferences() -> None:
    state = st.session_state
    if "_preferences_loaded" not in state:
        try:
            values = read_settings(data_directory() / "settings.json")
        except (OSError, ValueError) as exc:
            values = DEFAULTS
            state.preference_error = f"Could not load settings. The saved file is preserved until you reset preferences. {exc}"
            state.preference_write_blocked = True
        for key, value in values.items():
            state.setdefault(key, value)
        state._preferences_loaded = True
    if state.workspace == "Generation":
        state.workspace = GENERATION_WORKSPACE
    # Reattach persistent values before Streamlit cleans up widgets on hidden workspaces.
    for key in list(state):
        if key in DEFAULTS or key.startswith("keep_") or key in {
            "curation_status_input", "reviewer_input", "curation_notes_input"
        }:
            state[key] = state[key]


def save_preferences() -> None:
    state = st.session_state
    if state.get("preference_write_blocked"):
        return
    try:
        write_settings(data_directory() / "settings.json", {key: state[key] for key in DEFAULTS})
    except OSError as exc:
        state.preference_error = f"Could not save settings: {exc}"
    else:
        state.pop("preference_error", None)


def reset_preferences() -> None:
    state = st.session_state
    for key, value in DEFAULTS.items():
        if key != "library_path":
            state[key] = value
    state.pop("preference_write_blocked", None)
    save_preferences()


def resolve_path(value: str) -> Path:
    path = Path(value).expanduser()
    if path.is_absolute():
        return path
    root = st.session_state.project_directory
    return (Path(root).expanduser() if root else Path.cwd()) / path


def setting_widget(key, label, widget=None, on_change=None, **kwargs):
    def changed():
        if on_change:
            on_change()
        save_preferences()

    return (widget or st.text_input)(label, key=key, on_change=changed, **kwargs)


def path_setting(key, label, *, context="", directory=None, allow_new=True, suffixes=None):
    def accept(value):
        st.session_state[key] = value
        save_preferences()

    base = Path.cwd() if key == "project_directory" else resolve_path("")
    path_picker(
        f"{context}{key}", label, st.session_state[key], base, accept,
        directory=key not in FILE_PATHS if directory is None else directory,
        allow_new=allow_new, suffixes=FILE_PATHS.get(key, ()) if suffixes is None else suffixes,
        allow_folder_name=key == "selected_output",
    )
    return st.session_state[key]


def render_preferences() -> None:
    with st.expander("Settings"):
        columns = st.columns(2)
        for index, (key, label) in enumerate(PATH_LABELS.items()):
            with columns[index % len(columns)]:
                path_setting(key, label, context="settings_")
        st.caption(f"Settings and the default molecular library live in {data_directory()}.")
        for key in ("project_directory", "run_search_root", "candidate_file", "library_path", "template_path", "partner_path"):
            value = st.session_state[key]
            if not value:
                continue
            try:
                path = resolve_path(value) if key != "project_directory" else Path(value).expanduser()
                available = path.exists()
            except OSError:
                available = False
            if not available:
                st.warning(f"{PATH_LABELS.get(key, 'Candidate file')} is unavailable: {value}")
        st.button("Reset preferences", on_click=reset_preferences, help="Keeps the current molecular library location and data.")
