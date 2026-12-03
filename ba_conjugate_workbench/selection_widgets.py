"""Selection controls shared by Workbench lists."""

import streamlit as st


def bulk_selection_buttons(key, *, has_options=True, select_label="Select all", select_help=None,
                           deselect_help=None):
    """Return True to select all, False to clear, or None when neither was clicked."""
    with st.container(horizontal=True, gap="small"):
        select = st.button(select_label, key=f"select_all_{key}", disabled=not has_options, help=select_help)
        deselect = st.button("Deselect all", key=f"deselect_all_{key}", help=deselect_help)
    if select:
        return True
    if deselect:
        return False
    return None


def multiselect_with_all(label, options, *, key, **kwargs):
    options = list(options)
    bulk = bulk_selection_buttons(key, has_options=bool(options),
                                  select_help=f"Select every option in {label}.",
                                  deselect_help=f"Clear every selection in {label}.")
    if bulk is not None:
        st.session_state[key] = options if bulk else []
    return st.multiselect(label, options, key=key, **kwargs)
