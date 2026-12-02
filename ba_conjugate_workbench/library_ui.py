"""Custom library controls shared by molecule design and Inspection."""

from __future__ import annotations

import json
import sqlite3

import streamlit as st

from ba_conjugate_generator.molecular_library import MolecularLibrary
from ba_conjugate_generator.molecules import duplicate_molecule, parse_smiles, prepare_molecule, structure_smiles

from .preferences import data_directory, path_setting, resolve_path
from .utils import candidate_smiles


LIBRARY_ERRORS = (OSError, sqlite3.Error, ValueError, RuntimeError)


def user_library():
    value = st.session_state.library_path
    path = resolve_path(value) if value else data_directory() / "molecules.sqlite3"
    return MolecularLibrary(path)


def save_record(library, record, allow_duplicate=False):
    try:
        library.save(record, allow_duplicate=allow_duplicate)
    except LIBRARY_ERRORS as exc:
        st.error(f"Could not register {record.name or 'molecule'}: {exc}")
        return False
    st.session_state.library_message = f"Saved {record.name} to the {record.category} library."
    return True


def render_library_transfer(library):
    with st.expander("Library backup and import"):
        path = path_setting("library_transfer", "Backup or import database file")
        if st.button("Create library backup", disabled=not path.strip()):
            try:
                library.backup(resolve_path(path))
                st.success(f"Library backup saved to {path}.")
            except LIBRARY_ERRORS as exc:
                st.error(f"Backup failed: {exc}")
        if st.button("Import library revisions", disabled=not path.strip()):
            try:
                count = library.restore(resolve_path(path))
            except LIBRARY_ERRORS as exc:
                st.error(f"Import failed: {exc}")
            else:
                st.session_state.library_message = f"Imported {count} library revisions."
                st.rerun()


def _as_value(data, expected_type):
    if isinstance(data, expected_type):
        return data
    if isinstance(data, str) and data:
        try:
            decoded = json.loads(data)
            return decoded if isinstance(decoded, expected_type) else expected_type()
        except ValueError:
            pass
    return expected_type()


def register_candidate(row):
    with st.expander("Register selected product"):
        name = st.text_input("Library name", value=str(row.get("candidate_name") or row["candidate_id"]),
                             key=f"keep_product_name_{row['candidate_id']}")
        role = st.radio("Register as", ["core", "modifier"], horizontal=True, key="keep_product_role")
        allow = st.checkbox("Allow a separate entry with identical structure", key="keep_product_duplicates")
        acknowledge = st.checkbox("Accept any unspecified stereochemistry", key="keep_product_stereo")
        if not st.button("Register selected product", disabled=not name.strip()):
            return
        smiles = candidate_smiles(row)
        mapped = row.get("product_mapped_smiles")
        provenance = _as_value(row.get("generation_provenance"), list)
        labels = {}
        if provenance and isinstance(provenance[0], dict) and "core" in provenance[0]:
            pathway = provenance[0]
            conventional = pathway["core"].get("conventional_labels", {})
            for link in pathway.get("atom_correspondence", []):
                label = conventional.get(str(link["reactant_atom_id"])) or conventional.get(link["reactant_atom_id"])
                if link["role"] == "core" and link["product_atom_id"] and label:
                    labels[link["product_atom_id"]] = label
        try:
            explicit_maps = isinstance(mapped, str) and bool(mapped.strip())
            record = prepare_molecule(
                mapped if explicit_maps else smiles, name, role, preserve_input_ids=explicit_maps,
                conventional_labels=labels, source_format="generated product",
                provenance={"candidate_id": str(row["candidate_id"]), "pathways": provenance,
                            "source_smiles": smiles, "reaction_channel": str(row.get("reaction_channel", "")),
                            "source_workbench_fields": {key: str(row.get(key, "")) for key in (
                                "parent_core_abbrev", "parent_core_smiles", "partner_name", "partner_smiles",
                                "conjugation_site", "modified_position", "site_validation_message"
                            )}},
            )
            if explicit_maps and structure_smiles(parse_smiles(smiles)) != record.isomeric_smiles:
                raise ValueError("The product atom map disagrees with the candidate's stereochemical identity.")
        except LIBRARY_ERRORS as exc:
            st.error(f"Could not validate selected product: {exc}")
            return
        if "specified" in record.stereo_status.lower() and record.stereo_status != "Fully specified" and not acknowledge:
            st.warning("Review the unspecified stereochemistry and acknowledge it before registering.")
            return
        if save_record(user_library(), record, allow):
            st.success(st.session_state.pop("library_message"))


def render_copy(library, record):
    if st.button("Duplicate to user library", key=f"copy_{record.category}"):
        copied = duplicate_molecule(record, record.name + " (copy)")
        if save_record(library, copied, True):
            st.session_state[f"pending_{record.category}_library"] = copied.molecule_id
            st.rerun()
