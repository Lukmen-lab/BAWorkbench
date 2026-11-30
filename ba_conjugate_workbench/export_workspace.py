"""Candidate and downstream export controls."""

import pandas as pd
import streamlit as st

from ba_conjugate_generator.exports import export_boltz_ligands
from ba_conjugate_workbench.curation import load_curation
from ba_conjugate_workbench.exports import export_docking_smiles, export_metadata_json, export_sdf, export_table
from ba_conjugate_workbench.filters import apply_filters
from ba_conjugate_workbench.preferences import resolve_path, setting_widget


def render_export(df, cache_dir):
    spec = st.session_state.get("filter_spec")
    visible = apply_filters(df, spec) if spec is not None and not df.empty else df
    st.header("Export")
    setting_widget("export_folder", "Export directory")
    out_dir = resolve_path(st.session_state.export_folder)
    curation_path = resolve_path(st.session_state.curation_folder) / "curation_state.tsv"
    selected_export = df[df["candidate_id"].astype(str) == st.session_state.selected_candidate_id] if st.session_state.selected_candidate_id and not df.empty else pd.DataFrame()
    scope = st.radio("Candidate selection", ["Selected candidate", "Visible candidates", "Curated candidates"], horizontal=True, key="keep_export_scope")
    if scope == "Visible candidates":
        selected_export = visible
    elif scope == "Curated candidates":
        selected_export = df[df["curation_status"] != "unreviewed"] if "curation_status" in df else df.iloc[:0]
    st.caption(f"{len(selected_export)} candidates selected for export.")
    boltz = setting_widget("boltz_folder", "Boltz ligand export directory")
    if st.button("Export Boltz ligand YAML", disabled=selected_export.empty or not boltz.strip()):
        count = export_boltz_ligands(selected_export.to_dict(orient="records"), resolve_path(boltz), overwrite=False)
        st.success(f"Exported {count} ligand YAML files.")

    if st.button("Export visible candidates"):
        export_table(visible, out_dir / "visible_candidates.tsv")
        st.success("Exported visible_candidates.tsv")
    if st.button("Export selected candidates"):
        export_table(selected_export, out_dir / "selected_candidates.tsv")
        st.success("Exported selected_candidates.tsv")
    if st.button("Export selected docking SMILES"):
        export_docking_smiles(selected_export, out_dir / "curated_smiles_for_docking.tsv")
        st.success("Exported curated_smiles_for_docking.tsv")
    if st.button("Export curation notes"):
        export_table(load_curation(curation_path), out_dir / "curation_state.tsv")
        st.success("Exported curation_state.tsv")
    if st.button("Export manual review list"):
        manual = df[df.get("curation_status", "") == "manual_review"] if not df.empty and "curation_status" in df.columns else pd.DataFrame()
        export_table(manual, out_dir / "manual_review_notes.tsv")
        st.success("Exported manual_review_notes.tsv")
    if st.button("Export curated metadata JSON"):
        curated = df[df.get("curation_status", "") != "unreviewed"] if not df.empty and "curation_status" in df.columns else pd.DataFrame()
        export_metadata_json(curated, out_dir / "curated_candidates_metadata.json")
        st.success("Exported curated_candidates_metadata.json")
    if st.button("Export selected 3D SDF"):
        if len(selected_export) > 50:
            st.warning("Large SDF export requested. This may take a while.")
        path, messages = export_sdf(selected_export, out_dir / "selected_ligands.sdf", cache_dir)
        st.success(f"Exported {path}")
        for msg in messages:
            st.warning(msg)
