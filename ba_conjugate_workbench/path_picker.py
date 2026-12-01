"""Popup file browser for paths on the local Workbench machine."""

from __future__ import annotations

import ctypes
import os
from pathlib import Path
from string import ascii_uppercase

import streamlit as st


def _drives() -> list[Path]:
    if os.name != "nt":
        return [Path("/")]
    bitmask = ctypes.windll.kernel32.GetLogicalDrives()
    return [Path(f"{letter}:\\") for index, letter in enumerate(ascii_uppercase) if bitmask & (1 << index)]


def _start_folder(path: Path) -> Path:
    for candidate in (path, *path.parents):
        try:
            if candidate.is_dir():
                return candidate
        except OSError:
            continue
    return Path.cwd()


def _close():
    st.session_state.pop("_path_dialog", None)


@st.dialog("Browse local files", width="large", on_dismiss=_close)
def _dialog(label, initial, directory, allow_new, suffixes, accept):
    state = st.session_state
    st.write(label)
    if target := state.pop("_path_navigation", None):
        state.path_picker_location = str(target)
    folder = Path(state._path_folder)
    location = st.text_input("Path", key="path_picker_location", placeholder="Enter a full path or browse below")
    navigation = st.columns([2, 1, 1])
    drive = navigation[0].selectbox("Drive", _drives(), index=None, key="path_picker_drive", placeholder="Choose another drive")
    if navigation[1].button("Open drive", disabled=drive is None, key="path_open_drive"):
        _navigate(drive)
    if navigation[2].button("Parent folder", disabled=folder == folder.parent, key="path_parent_folder"):
        _navigate(folder.parent)
    st.caption(str(folder))
    try:
        entries = sorted(folder.iterdir(), key=lambda item: item.name.casefold())
        subfolders = [item for item in entries if item.is_dir()]
        matching_files = [
            item for item in entries if not directory and item.is_file()
            and (not suffixes or item.suffix.casefold() in suffixes)
        ]
    except OSError as exc:
        st.warning(f"Could not browse this folder: {exc}")
        subfolders, matching_files = [], []
    section = st.columns(2) if not directory else (st.container(),)
    folder_choice = section[0].selectbox("Folders", subfolders, index=None, format_func=lambda item: item.name,
                                        key=f"path_subfolder_{folder}", filter_mode="fuzzy")
    if section[0].button("Open folder", disabled=folder_choice is None, key="path_open_folder"):
        _navigate(folder_choice)
    selected_file = None
    if not directory:
        selected_file = section[1].selectbox(
            "Files", matching_files, index=None, format_func=lambda item: item.name,
            key=f"path_files_{folder}", filter_mode="fuzzy",
        )
    primary = st.columns(3)
    if primary[0].button("Use path", type="primary", key="path_apply"):
        try:
            if not location.strip():
                if initial and allow_new:
                    accept("")
                    _close()
                    st.rerun()
                raise ValueError("Enter a path or choose a file or folder.")
            target = Path(location.strip()).expanduser()
            if not target.is_absolute():
                target = folder / target
            if directory and target.is_file():
                raise ValueError("Choose a folder.")
            if not directory and target.is_dir():
                _navigate(target)
            if not directory and suffixes and target.suffix.casefold() not in suffixes:
                raise ValueError(f"Choose a file ending in {', '.join(suffixes)}.")
            if not allow_new and not (target.is_dir() if directory else target.is_file()):
                raise ValueError("The selected folder or file does not exist.")
            accept(str(target))
        except (OSError, ValueError) as exc:
            st.error(str(exc))
        else:
            _close()
            st.rerun()
    if directory and primary[1].button("Choose current folder", key="path_choose_current"):
        try:
            if not folder.is_dir():
                raise ValueError("This folder is unavailable.")
            accept(str(folder))
        except (OSError, ValueError) as exc:
            st.error(str(exc))
        else:
            _close()
            st.rerun()
    if not directory and primary[1].button("Choose file", disabled=selected_file is None, key="path_choose_file"):
        try:
            accept(str(selected_file))
        except (OSError, ValueError) as exc:
            st.error(str(exc))
        else:
            _close()
            st.rerun()
    if primary[2].button("Cancel", key="path_cancel"):
        _close()
        st.rerun()


def _navigate(folder):
    st.session_state._path_folder = str(folder)
    st.session_state._path_navigation = str(folder)
    st.rerun()


def path_picker(key, label, initial, base, accept, *, directory=True, allow_new=True, suffixes=()):
    """Render a path field that opens the file browser on click."""
    st.caption(label)
    if st.button(initial or "Choose path…", key=f"browse_{key}", help=label, width="stretch"):
        path = Path(initial).expanduser() if initial else base
        if not path.is_absolute():
            path = base / path
        if not directory and path.suffix:
            folder = _start_folder(path.parent)
        else:
            folder = _start_folder(path)
        st.session_state._path_folder = str(folder)
        st.session_state._path_navigation = str(path) if initial else str(folder)
        st.session_state.pop("path_picker_drive", None)
        st.session_state._path_dialog = (label, initial, directory, allow_new, suffixes, accept)


def render_path_dialog():
    if arguments := st.session_state.get("_path_dialog"):
        _dialog(*arguments)
