"""Approved-product generation and compatibility with existing candidate outputs."""

from __future__ import annotations

from dataclasses import asdict
from hashlib import sha256
import json
from pathlib import Path
from shutil import copy2
from tempfile import TemporaryDirectory
from threading import Event

from rdkit import Chem, rdBase

from . import __version__
from .exports import export_outputs, reserve_run_directory
from .grouping import assign_structure_duplicate_groups, group_ids
from .mass import calculate_mass_properties
from .molecules import now, stereo_diagnostics, structure_smiles
from .reaction_templates import UnsupportedTransformation, execute


def _reactant(record):
    return {
        "id": record.molecule_id, "version": record.version, "name": record.name,
        "isomeric_smiles": record.isomeric_smiles, "mapped_smiles": record.mapped_smiles,
        "conventional_labels": record.conventional_labels,
    }


def _attachment_labels(record, site, bond_labels):
    atom_ids = {atom_id for label, atom_id in site.atoms if label in bond_labels}
    labels = []
    for atom in record.mol().GetAtoms():
        atom_id = atom.GetAtomMapNum()
        if atom_id not in atom_ids:
            continue
        conventional = record.conventional_labels.get(atom_id, "")
        if conventional.startswith("C-"):
            labels.append(conventional.replace("-", "", 1))
        elif conventional.endswith(" oxygen"):
            labels.append(conventional.removesuffix(" oxygen") + "-OH")
        else:
            labels.append(f"{atom.GetSymbol()}:{atom_id}")
    return ", ".join(labels)


def generate_selected(core, modifier, opportunities, *, cancel=None, progress=None):
    approvals = ((core, modifier, opportunity) for opportunity in opportunities)
    return generate_approved(approvals, cancel=cancel, progress=progress)


def generate_approved(approvals, *, cancel=None, progress=None):
    """Generate approved mappings across one or more reactant pairs."""
    cancel = cancel or Event()
    products, outcomes = {}, []
    for index, (core, modifier, opportunity) in enumerate(approvals):
        if cancel.is_set():
            break
        template = opportunity.template
        path = {
            "opportunity_id": opportunity.key, "core": _reactant(core), "modifier": _reactant(modifier),
            "template": asdict(template), "core_site": dict(opportunity.core_site.atoms),
            "modifier_site": dict(opportunity.modifier_site.atoms), "timestamp_utc": now(),
            "application_version": __version__, "rdkit_version": rdBase.rdkitVersion,
            "generation_settings": {"execution": "approved_sites", "stereo_rule": template.stereo_rule},
        }
        outcome = {"opportunity_id": opportunity.key, "reaction_channel": template.template_id,
                   "core_atoms": opportunity.core_site.ids, "modifier_atoms": opportunity.modifier_site.ids}
        try:
            mol, correspondence = execute(core, modifier, opportunity)
            smiles = structure_smiles(mol)
            stereo_state, warnings = stereo_diagnostics(mol)
            path.update(atom_correspondence=correspondence, validation={
                "connectivity": "connected", "valence": "sanitized", "formal_charge": Chem.GetFormalCharge(mol),
                "stereo_status": stereo_state, "stereo_rule": "defined configurations preserved", "warnings": warnings,
            })
            key = sha256(smiles.encode()).hexdigest()[:20]
            identifier = f"custom_{key}"
            params = Chem.SmilesWriteParams()
            params.canonical = False
            mapped = Chem.MolToCXSmiles(mol, params, Chem.CXSmilesFields.CX_ENHANCEDSTEREO)
            path["product_id"] = identifier
            path["product_mapped_smiles"] = mapped
            core_labels = dict(opportunity.core_site.atoms)
            modifier_labels = dict(opportunity.modifier_site.atoms)
            attachment_labels = {
                label
                for a, b, before, after in template.bond_edits
                if before is None and after is not None
                and ((a in core_labels and b in modifier_labels) or (b in core_labels and a in modifier_labels))
                for label in (a, b)
            }
            core_attachment = _attachment_labels(core, opportunity.core_site, attachment_labels)
            modifier_attachment = _attachment_labels(modifier, opportunity.modifier_site, attachment_labels)
            path["candidate_name"] = (
                f"{core.name} [{core_attachment}] + {modifier.name} [{modifier_attachment}] ({template.name})"
            )
            if smiles in products:
                products[smiles]["generation_provenance"].append(path)
                outcome.update(status="duplicate_product", candidate_id=identifier)
            else:
                mass = calculate_mass_properties(mol)
                core_mass = calculate_mass_properties(core.mol())
                bonds = []
                for a, b, before, after in template.bond_edits:
                    if after is not None:
                        bonds.append(f"template atoms {a}–{b} ({after})")
                core_site = opportunity.core_site.ids
                conventional = next((core.conventional_labels[i] for i in core_site
                                     if core.conventional_labels.get(i, "").startswith("C-")), "")
                products[smiles] = {
                    "candidate_id": identifier, "structure_id": identifier,
                    "candidate_name": path["candidate_name"],
                    "candidate_category": "custom_modification", "parent_core_abbrev": core.molecule_id.split(":")[-1],
                    "parent_core_name": core.name, "parent_core_smiles": core.isomeric_smiles,
                    "partner_name": modifier.name, "partner_smiles": modifier.isomeric_smiles,
                    "reaction_channel": template.template_id, "conjugation_site": ", ".join(map(str, core_site)),
                    "modified_position": conventional, "validated_actual_modified_position": conventional,
                    "site_validation_passed": True, "site_validation_message": "Applied approved persistent atom mapping.",
                    "bond_type": ", ".join(bonds), "isomeric_smiles": smiles, "canonical_smiles": smiles,
                    "product_mapped_smiles": mapped, "generation_provenance": [path], "molecular_formula": mass.formula,
                    "neutral_monoisotopic_mass": mass.exact_mass, "formal_charge": mass.formal_charge,
                    "mz_M_minus_H": mass.mz_m_minus_h, "mz_M_plus_H": mass.mz_m_plus_h, "mz_M_plus_Na": mass.mz_m_plus_na,
                    "mz_M_plus_NH4": mass.mz_m_plus_nh4, "mz_M_plus_K": mass.mz_m_plus_k,
                    "mass_shift_from_parent_core": mass.exact_mass - core_mass.exact_mass,
                    "generation_status": "generated", "docking_ready": False, "docking_status": "manual_review",
                    "manual_review_required": True, "warning_flags": "manual_review_required",
                    "chemical_plausibility": "structural_template_match",
                    "inclusion_reason": "Approved structural template match. Review before downstream use.",
                }
                outcome.update(status="generated", candidate_id=identifier)
        except UnsupportedTransformation as exc:
            outcome.update(status="unsupported_transformation", reason=str(exc), provenance=path)
        except (ValueError, Chem.MolSanitizeException) as exc:
            outcome.update(status="invalid_product", reason=str(exc), provenance=path)
        except (RuntimeError, KeyError) as exc:
            outcome.update(status="execution_failure", reason=str(exc), provenance=path)
        outcomes.append(outcome)
        if progress is not None:
            progress(index + 1)
    rows = list(products.values())
    group_ids(rows)
    assign_structure_duplicate_groups(rows)
    return rows, outcomes


def _write_run_files(output: Path, candidates: list[dict], outcomes: list[dict]) -> None:
    failures = [item for item in outcomes if item["status"] not in {"generated", "duplicate_product"}]
    export_outputs(output, candidates, failures, [], boltz_limit=None,
                   extra_fields=("product_mapped_smiles", "generation_provenance"))
    (output / "reaction_outcomes.json").write_text(
        json.dumps(outcomes, ensure_ascii=False, indent=2), encoding="utf-8",
    )


def _replace_run_files(output: Path, generated: Path, backups: Path) -> None:
    """Replace only the files produced by this run, restoring them on a failed write."""
    files = [file.relative_to(generated) for file in generated.rglob("*") if file.is_file()]
    existing = set()
    for relative in files:
        target = output / relative
        if target.parent.resolve() != output.resolve() / relative.parent:
            raise OSError(f"Cannot write through a linked output subfolder: {target.parent}")
        if target.is_symlink() or (target.exists() and not target.is_file()):
            raise OSError(f"Cannot replace this output path: {target}")
        target.parent.mkdir(parents=True, exist_ok=True)
        if target.is_file():
            backup = backups / relative
            backup.parent.mkdir(parents=True, exist_ok=True)
            copy2(target, backup)
            existing.add(relative)

    replaced = []
    try:
        for relative in files:
            (generated / relative).replace(output / relative)
            replaced.append(relative)
    except OSError:
        for relative in reversed(replaced):
            target = output / relative
            if relative in existing:
                (backups / relative).replace(target)
            else:
                target.unlink()
        raise


def write_selected_run(output: Path, candidates: list[dict], outcomes: list[dict], *, overwrite: bool = False) -> None:
    with reserve_run_directory(output, overwrite=overwrite):
        if not overwrite:
            _write_run_files(output, candidates, outcomes)
            return
        with TemporaryDirectory(prefix=".baworkbench-", dir=output) as scratch:
            generated = Path(scratch) / "generated"
            _write_run_files(generated, candidates, outcomes)
            _replace_run_files(output, generated, Path(scratch) / "backups")
