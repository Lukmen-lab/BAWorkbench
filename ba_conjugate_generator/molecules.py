"""Molecular identity, stereo diagnostics and persistent atom mappings."""

from __future__ import annotations

from dataclasses import asdict, dataclass, replace
from datetime import datetime, timezone
from functools import lru_cache
from hashlib import sha256
from uuid import uuid4

from rdkit import Chem
from rdkit.Chem import rdDepictor

from .cores import CORE_REGISTRY
from .partners import load_partners


def now() -> str:
    return datetime.now(timezone.utc).isoformat()


def parse_smiles(text: str) -> Chem.Mol:
    parameters = Chem.SmilesParserParams()
    parameters.removeHs = False
    parameters.parseName = False
    mol = Chem.MolFromSmiles(text.strip(), parameters) if text.strip() else None
    if mol is None or not mol.GetNumAtoms():
        raise ValueError("RDKit could not parse and sanitize the SMILES. Check syntax, valence, and aromaticity.")
    return mol


def parse_mol_block(text: str) -> Chem.Mol:
    mol = Chem.MolFromMolBlock(text.rstrip("\r\n") + "\n", sanitize=True, removeHs=False)
    if mol is None or not mol.GetNumAtoms():
        raise ValueError("RDKit could not read the MOL connection table.")
    return mol


def structure_smiles(mol: Chem.Mol) -> str:
    clean = Chem.Mol(mol)
    for atom in clean.GetAtoms():
        atom.SetAtomMapNum(0)
    return Chem.MolToCXSmiles(clean, Chem.SmilesWriteParams(), Chem.CXSmilesFields.CX_ENHANCEDSTEREO)


def stereo_diagnostics(mol: Chem.Mol) -> tuple[str, tuple[str, ...]]:
    clean = Chem.Mol(mol)
    for atom in clean.GetAtoms():
        atom.SetAtomMapNum(0)
    elements = Chem.FindPotentialStereo(clean)
    warnings = []
    for element in elements:
        if element.specified == Chem.StereoSpecified.Specified:
            continue
        if element.type == Chem.StereoType.Bond_Double:
            bond = mol.GetBondWithIdx(element.centeredOn)
            site = f"bond {bond.GetBeginAtom().GetAtomMapNum()}–{bond.GetEndAtom().GetAtomMapNum()}"
        elif str(element.type).startswith("Atom_"):
            site = f"atom {mol.GetAtomWithIdx(element.centeredOn).GetAtomMapNum()}"
        else:
            site = f"{element.type} index {element.centeredOn}"
        warnings.append(f"Unspecified stereochemistry at {site}.")
    if not elements:
        status = "No recognized stereogenic elements"
    elif not warnings:
        status = "Fully specified"
    elif len(warnings) == len(elements):
        status = "Unspecified"
    else:
        status = "Partially specified"
    return status, tuple(warnings)


@dataclass(frozen=True)
class MoleculeRecord:
    molecule_id: str
    version: int
    name: str
    category: str
    origin: str
    original_input: str
    isomeric_smiles: str
    mapped_smiles: str
    mol_block: str
    description: str
    conventional_labels: dict[int, str]
    preceding_atom_ids: tuple[int, ...]
    removed_atom_ids: tuple[int, ...]
    next_atom_id: int
    stereo_status: str
    stereo_warnings: tuple[str, ...]
    provenance: dict
    created_at: str
    modified_at: str

    def mol(self) -> Chem.Mol:
        mol = parse_smiles(self.mapped_smiles)
        ids = [atom.GetAtomMapNum() for atom in mol.GetAtoms()]
        if min(ids) < 1 or len(set(ids)) != len(ids) or max(ids) >= self.next_atom_id:
            raise ValueError("Persistent atom IDs are missing, duplicated or outside the allocated range.")
        if not set(self.conventional_labels).issubset(ids):
            raise ValueError("A conventional label references an absent atom.")
        if structure_smiles(mol) != self.isomeric_smiles:
            raise ValueError("Stored atom mapping disagrees with the recorded molecular identity.")
        geometry = Chem.MolFromMolBlock(self.mol_block, sanitize=False, removeHs=False) if self.mol_block else None
        if geometry is not None and geometry.GetNumConformers():
            positions = {
                atom.GetAtomMapNum(): geometry.GetConformer().GetAtomPosition(atom.GetIdx())
                for atom in geometry.GetAtoms()
            }
            if set(positions) == set(ids):
                conformer = Chem.Conformer(len(ids))
                conformer.Set3D(False)
                for idx, atom_id in enumerate(ids):
                    conformer.SetAtomPosition(idx, positions[atom_id])
                mol.AddConformer(conformer)
        return mol

    def to_dict(self) -> dict:
        return asdict(self)

    @classmethod
    def from_dict(cls, data: dict) -> MoleculeRecord:
        values = dict(data)
        values["conventional_labels"] = {int(key): value for key, value in values["conventional_labels"].items()}
        for key in ("preceding_atom_ids", "removed_atom_ids", "stereo_warnings"):
            values[key] = tuple(values[key])
        record = cls(**values)
        if record.category not in {"core", "modifier"} or not record.name.strip() or record.version < 1:
            raise ValueError("Invalid molecular library record.")
        record.mol()
        return record


def _atom_correspondence(mol, previous):
    """Reuse explicitly supplied IDs or a unique full graph correspondence."""
    before = previous.mol()
    old = {atom.GetAtomMapNum(): atom for atom in before.GetAtoms()}
    supplied = [atom.GetAtomMapNum() for atom in mol.GetAtoms()]
    if any(supplied):
        if len(set(filter(None, supplied))) != sum(map(bool, supplied)):
            raise ValueError("An edited structure repeats an existing atom ID.")
        for atom, atom_id in zip(mol.GetAtoms(), supplied):
            if not atom_id:
                continue
            ref = old.get(atom_id)
            if ref is None or (atom.GetAtomicNum(), atom.GetIsotope()) != (ref.GetAtomicNum(), ref.GetIsotope()):
                raise ValueError(f"Edited atom {atom_id} does not match the existing element and isotope. Clear its map to allocate a new ID.")
        return supplied
    for atom in before.GetAtoms():
        atom.SetAtomMapNum(0)
    if before.GetNumAtoms() <= mol.GetNumAtoms():
        matches = mol.GetSubstructMatches(before, useChirality=True, uniquify=False, maxMatches=2)
        result = [0] * mol.GetNumAtoms()
        if len(matches) == 1:
            for old_id, new_idx in zip(old, matches[0]):
                result[new_idx] = old_id
        return result
    matches = before.GetSubstructMatches(mol, useChirality=True, uniquify=False, maxMatches=2)
    return [list(old)[idx] for idx in matches[0]] if len(matches) == 1 else supplied


def prepare_molecule(
    text: str, name: str, category: str, *, description: str = "", previous: MoleculeRecord | None = None,
    provenance: dict | None = None, geometry: Chem.Mol | None = None, source_format: str = "SMILES",
    predefined_id: str | None = None, conventional_labels: dict[int, str] | None = None,
    preserve_input_ids: bool = False,
) -> MoleculeRecord:
    if category not in {"core", "modifier"}:
        raise ValueError("Choose core or modifier.")
    mol = Chem.Mol(geometry) if geometry is not None else parse_smiles(text)
    Chem.SanitizeMol(mol)
    if not mol.GetNumAtoms():
        raise ValueError("A molecule needs at least one atom.")
    if any(atom.GetAtomicNum() == 0 for atom in mol.GetAtoms()):
        raise ValueError("Wildcard or query atoms are unsupported in registered molecular structures.")
    source_maps = [atom.GetAtomMapNum() for atom in mol.GetAtoms()]
    if preserve_input_ids and (previous or min(source_maps) < 1 or len(set(source_maps)) != len(source_maps)):
        raise ValueError("Trusted product atom identifiers must be unique and positive.")
    inherited = _atom_correspondence(mol, previous) if previous else [0] * mol.GetNumAtoms()
    next_id = previous.next_atom_id if previous else 1
    if preserve_input_ids:
        next_id = max(source_maps) + 1
    labels = {}
    for atom, old_id, source_map in zip(mol.GetAtoms(), inherited, source_maps):
        atom.SetAtomMapNum(source_map if preserve_input_ids else old_id or next_id)
        if not preserve_input_ids and not old_id:
            next_id += 1
        if conventional_labels and source_map in conventional_labels:
            labels[atom.GetAtomMapNum()] = conventional_labels[source_map]
        if previous and old_id in previous.conventional_labels:
            labels[old_id] = previous.conventional_labels[old_id]
    kept = tuple(sorted(filter(None, inherited)))
    removed = tuple(sorted(set(atom_index(previous.mol())) - set(kept))) if previous else ()
    stereo_status, warnings = stereo_diagnostics(mol)
    if len(Chem.GetMolFrags(mol)) != 1:
        warnings += ("Multiple components preserved. Targeted reaction templates require a connected reactant.",)
    if not mol.GetNumConformers() or mol.GetConformer().Is3D():
        rdDepictor.Compute2DCoords(mol)
    params = Chem.SmilesWriteParams()
    params.canonical = False
    mapped = Chem.MolToCXSmiles(mol, params, Chem.CXSmilesFields.CX_ENHANCEDSTEREO)
    timestamp = now()
    record = MoleculeRecord(
        predefined_id or (previous.molecule_id if previous else uuid4().hex),
        previous.version + 1 if previous else 1, name.strip(), category,
        "predefined" if predefined_id else "user", text, structure_smiles(mol), mapped,
        Chem.MolToMolBlock(mol, forceV3000=True), description.strip(), labels, kept, removed,
        next_id, stereo_status, warnings, {**(provenance or {}), "input_format": source_format},
        previous.created_at if previous else timestamp, timestamp,
    )
    record.mol()
    return record


def atom_index(mol: Chem.Mol) -> dict[int, int]:
    return {atom.GetAtomMapNum(): atom.GetIdx() for atom in mol.GetAtoms()}


@lru_cache(maxsize=1)
def predefined_molecules() -> tuple[MoleculeRecord, ...]:
    records = []
    for key, core in CORE_REGISTRY.items():
        labels = {number: f"C-{number}" for number in range(1, 25)}
        for site in (*core.hydroxyl_site_objects, core.c24_site):
            labels[site.oxygen_map_num] = f"{site.position} oxygen"
        records.append(prepare_molecule(
            core.mapped_smiles, core.name, "core", predefined_id=f"predefined:core:{key}",
            description=core.notes, conventional_labels=labels,
        ))
    for partner in load_partners():
        if partner.smiles and not partner.is_excluded_context_only and partner.mol is not None:
            stable_key = sha256(f"{partner.normalized_name}\0{partner.smiles}".encode()).hexdigest()[:16]
            records.append(prepare_molecule(
                partner.smiles, partner.partner_name, "modifier", description=partner.notes,
                predefined_id=f"predefined:modifier:{stable_key}",
            ))
    return tuple(records)


def duplicate_molecule(record: MoleculeRecord, name: str) -> MoleculeRecord:
    timestamp = now()
    return replace(
        record, molecule_id=uuid4().hex, version=1, origin="user", name=name.strip(),
        provenance={**record.provenance, "copied_from": [record.molecule_id, record.version]},
        created_at=timestamp, modified_at=timestamp,
    )
