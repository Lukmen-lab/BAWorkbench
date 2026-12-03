"""Export tables, JSON, and docking snippets."""

from __future__ import annotations

import csv
import json
from contextlib import contextmanager
from pathlib import Path
import re

import yaml

from .grouping import duplicate_summary


class RunDirectoryNotEmptyError(FileExistsError):
    """The run directory already has contents."""


def check_empty_run_directory(output: Path) -> None:
    try:
        has_contents = next(output.iterdir(), None) is not None
    except FileNotFoundError:
        return
    except NotADirectoryError as exc:
        raise FileExistsError("The output path is a file. Choose an empty output folder.") from exc
    if has_contents:
        raise RunDirectoryNotEmptyError("Choose an empty output folder to preserve the existing run.")


@contextmanager
def reserve_run_directory(output: Path, *, overwrite: bool = False):
    """Allow one writer in the run directory."""
    if not overwrite:
        check_empty_run_directory(output)
    output.mkdir(parents=True, exist_ok=True)
    lock = output / ".baworkbench-run.lock"
    with lock.open("x"):
        pass
    try:
        if not overwrite and any(entry != lock for entry in output.iterdir()):
            raise RunDirectoryNotEmptyError("Choose an empty output folder to preserve the existing run.")
        yield
    finally:
        lock.unlink()


FIELDNAMES = [
    "candidate_id", "structure_id", "candidate_name", "candidate_category", "parent_core_abbrev", "parent_core_name",
    "parent_core_smiles", "partner_name", "partner_original_label", "partner_normalized_name", "partner_smiles",
    "partner_attachment_site", "partner_attachment_atom_index",
    "reaction_channel", "conjugation_site", "modified_position", "validated_actual_modified_position",
    "site_validation_passed", "site_validation_message", "bond_type", "isomeric_smiles", "canonical_smiles",
    "core_atom_indices", "partner_atom_indices", "highlight_atom_indices", "highlight_bond_indices",
    "molecular_formula", "neutral_monoisotopic_mass", "formal_charge", "expected_charge_state_at_physiologic_pH",
    "mz_M_minus_H", "mz_M_plus_H", "mz_M_plus_Na", "mz_M_plus_NH4", "mz_M_plus_K", "mass_shift_from_parent_core",
    "same_formula_group_id", "same_exact_mass_group_id", "same_nominal_mass_group_id", "docking_ready",
    "docking_status", "docking_notes", "MS_priority", "MS_notes", "biological_plausibility", "chemical_plausibility",
    "warning_flags", "manual_review_required", "generation_status", "inclusion_reason", "exclusion_reason",
    "final_structure_duplicate_group_id", "final_structure_duplicate_count", "is_duplicate_final_structure",
    "original_candidate_id", "original_isomeric_smiles", "detected_original_site", "correction_status",
]


def _write_table(path: Path, rows: list[dict], delimiter: str = "\t", fieldnames: list[str] | None = None) -> None:
    names = fieldnames or FIELDNAMES
    with path.open("w", newline="", encoding="utf-8") as fh:
        writer = csv.DictWriter(fh, fieldnames=names, delimiter=delimiter, extrasaction="ignore")
        writer.writeheader()
        writer.writerows(rows)


def export_outputs(output: str | Path, candidates: list[dict], invalid: list[dict], excluded: list[dict], *, boltz_limit: int | None = 1000, extra_fields: tuple[str, ...] = ()) -> None:
    out = Path(output)
    out.mkdir(parents=True, exist_ok=True)
    tabular = [
        {**row, **{field: json.dumps(row[field], ensure_ascii=False)
                   for field in extra_fields if isinstance(row.get(field), (dict, list))}}
        for row in candidates
    ] if extra_fields else candidates
    fields = [*FIELDNAMES, *extra_fields]
    _write_table(out / "candidates_full.tsv", tabular, "\t", fields)
    _write_table(out / "candidates_full.csv", tabular, ",", fields)
    (out / "candidates_metadata.json").write_text(json.dumps(candidates, indent=2), encoding="utf-8")
    _write_table(out / "smiles_for_docking.tsv", candidates, "\t", ["candidate_id", "isomeric_smiles", "candidate_name"])
    manual = [row for row in candidates if str(row.get("manual_review_required", "")).strip().lower() in {"true", "1", "yes"}]
    _write_table(out / "manual_review_candidates.tsv", manual, "\t")
    _write_table(out / "invalid_candidates.tsv", invalid, "\t", sorted({k for row in invalid for k in row}) if invalid else ["partner_name", "reason"])
    _write_table(out / "excluded_partners.tsv", excluded, "\t", sorted({k for row in excluded for k in row}) if excluded else ["partner_name", "exclusion_reason"])
    _write_table(out / "duplicate_or_isomeric_groups.tsv", duplicate_summary(candidates), "\t", ["group_type", "group_key", "count", "candidate_ids"])
    summary = {
        "candidate_count": len(candidates),
        "manual_review_count": len(manual),
        "invalid_count": len(invalid),
        "excluded_partner_count": len(excluded),
        "categories": {},
        "reaction_channels": {},
    }
    for row in candidates:
        summary["categories"][row["candidate_category"]] = summary["categories"].get(row["candidate_category"], 0) + 1
        summary["reaction_channels"][row["reaction_channel"]] = summary["reaction_channels"].get(row["reaction_channel"], 0) + 1
    (out / "generation_summary.json").write_text(json.dumps(summary, indent=2), encoding="utf-8")
    export_boltz_ligands(candidates[:boltz_limit], out / "boltz_ligands")


def export_boltz_ligands(candidates: list[dict], output: str | Path, *, overwrite: bool = True) -> int:
    """Write the established per-ligand YAML handoff schema with escaped SMILES."""
    targets = []
    for row in candidates:
        identifier = str(row["candidate_id"])
        smiles = row.get("isomeric_smiles") or row.get("canonical_smiles")
        if not re.fullmatch(r"[a-zA-Z0-9_-]+", identifier):
            raise ValueError(f"Invalid candidate identifier for Boltz ligand export: {identifier!r}")
        if not smiles:
            raise ValueError(f"Candidate {identifier} has no SMILES.")
        targets.append((identifier, str(smiles), str(row.get("candidate_name") or identifier)))
    out = Path(output)
    out.mkdir(parents=True, exist_ok=True)
    if not overwrite and any((out / f"{identifier}.yaml").exists() for identifier, _, _ in targets):
        raise FileExistsError(f"One or more ligand files already exist in {out}. Choose a new directory.")
    for identifier, smiles, name in targets:
        path = out / f"{identifier}.yaml"
        with path.open("w" if overwrite else "x", encoding="utf-8") as stream:
            yaml.safe_dump({"ligand": {"id": identifier, "smiles": smiles, "name": name}},
                           stream, allow_unicode=True, sort_keys=False)
    return len(targets)
