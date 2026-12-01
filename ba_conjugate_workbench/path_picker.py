"""Native operating-system file and folder selection for local paths."""

from __future__ import annotations

import json
import subprocess
import sys

import streamlit as st


def choose_native_path(label, initial, base, *, directory=True, allow_new=True, suffixes=()):
    """Open the native dialog in a main-thread helper and return its path."""
    payload = json.dumps({
        "label": label, "initial": str(initial), "base": str(base), "directory": directory,
        "allow_new": allow_new, "suffixes": list(suffixes),
    })
    completed = subprocess.run(
        [sys.executable, "-m", "ba_conjugate_workbench.native_path_dialog", payload],
        capture_output=True, text=True, encoding="utf-8", errors="replace",
        creationflags=getattr(subprocess, "CREATE_NO_WINDOW", 0),
    )
    if completed.returncode:
        detail = completed.stderr.strip() or "The system dialog did not start."
        raise RuntimeError(detail)
    try:
        return json.loads(completed.stdout)
    except json.JSONDecodeError as exc:
        raise RuntimeError("The system dialog returned an invalid response.") from exc


def path_picker(key, label, initial, base, accept, *, directory=True, allow_new=True, suffixes=()):
    """Render a path control that opens the operating system's native browser."""
    st.caption(label)
    if not st.button(initial or "Choose path…", key=f"browse_{key}", help=label, width="stretch"):
        return
    try:
        selected = choose_native_path(
            label, initial, base, directory=directory, allow_new=allow_new, suffixes=suffixes
        )
        if selected:
            accept(selected)
    except (OSError, RuntimeError, ValueError) as exc:
        st.error(f"Could not open the system path browser: {exc}")
    else:
        if selected:
            st.rerun()
