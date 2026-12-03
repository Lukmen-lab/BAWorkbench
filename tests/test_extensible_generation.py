from dataclasses import replace
import sqlite3

import pytest
from rdkit import Chem

from ba_conjugate_generator.molecular_library import MolecularLibrary
from ba_conjugate_generator.molecules import atom_index, prepare_molecule, predefined_molecules
from ba_conjugate_generator.reaction_templates import discover, execute, load_templates
from ba_conjugate_generator.selected_generation import generate_selected, write_selected_run
from ba_conjugate_workbench.data_loader import load_run_folder
from ba_conjugate_workbench.molecule_viewer import atom_display_label, viewer_svg


@pytest.mark.parametrize("smiles", ["C=[C](C)(C)C", "not a SMILES", "", "C methane"])
def test_bad_smiles_rejected(smiles):
    with pytest.raises(ValueError, match="parse and sanitize"):
        prepare_molecule(smiles, "Bad", "core")


@pytest.mark.parametrize("smiles", ["C[C@H](O)C(=O)O", "F/C=C\\Cl", "[13CH3][NH3+]", "C[C@@H](F)[C@@H](O)Cl |&1:1,3|"])
def test_library_roundtrip_keeps_chemical_identity_and_atom_coordinates(tmp_path, smiles):
    record = prepare_molecule(smiles, "café", "core")
    path = tmp_path / "user library.sqlite3"
    MolecularLibrary(path).save(record)
    restored, warnings = MolecularLibrary(path).list()
    assert not warnings and restored == [record]
    old, new = record.mol(), restored[0].mol()
    assert atom_index(old) == atom_index(new)
    assert old.GetConformer().GetPositions().tolist() == new.GetConformer().GetPositions().tolist()
    assert record.original_input == smiles


def test_edit_preserves_mapped_atoms_and_allocates_new_ids():
    record = prepare_molecule("CCO", "Ethanol", "modifier")
    edited = prepare_molecule("[CH3:1][CH2:2]Cl", "Ethyl chloride", "modifier", previous=record)
    assert edited.molecule_id == record.molecule_id and edited.version == 2
    assert edited.preceding_atom_ids == (1, 2)
    assert edited.removed_atom_ids == (3,)
    assert set(atom_index(edited.mol())) == {1, 2, 4}


def test_stereochemical_duplicate_detection_and_role_separation(tmp_path):
    library = MolecularLibrary(tmp_path / "custom.db")
    record = prepare_molecule("C[C@H](F)Cl", "First", "core")
    library.save(record)
    with pytest.raises(ValueError, match="Identical stereochemical"):
        library.save(prepare_molecule("C[C@H](F)Cl", "Duplicate", "core"))
    library.save(prepare_molecule("C[C@@H](F)Cl", "Other enantiomer", "core"))
    library.save(prepare_molecule("C[C@H](F)Cl", "Other role", "modifier"))
    assert len(library.list()[0]) == 3


def test_status_of_stereo_and_predefined_conventional_numbering():
    assert prepare_molecule("CC(F)Cl", "Unspecified", "core").stereo_status == "Unspecified"
    assert prepare_molecule("C[C@H](F)C(O)Cl", "Partially specified", "core").stereo_status == "Partially specified"
    assert prepare_molecule("CC(C)O", "Achiral", "core").stereo_status == "No recognized stereogenic elements"
    ca = next(item for item in predefined_molecules() if item.molecule_id == "predefined:core:CA")
    assert {"C-3", "C-7", "C-12", "C-24"}.issubset(ca.conventional_labels.values())
    assert len(ca.conventional_labels) == 28


def test_bile_acid_viewer_uses_only_requested_conventional_sites():
    ca = next(record for record in predefined_molecules() if record.molecule_id == "predefined:core:CA")
    atoms = {atom.GetAtomMapNum(): atom for atom in ca.mol().GetAtoms()}
    ids = {label: atom_id for atom_id, label in ca.conventional_labels.items()}
    assert atom_display_label(ca, atoms[ids["C-3"]]) == "C:3"
    assert atom_display_label(ca, atoms[ids["C-7"]]) == "C:7"
    assert atom_display_label(ca, atoms[ids["C-12"]]) == "C:12"
    assert atom_display_label(ca, atoms[ids["C-24"]]) == "C:24"
    assert atom_display_label(ca, atoms[ids["C-1"]]) == "C"
    svg = viewer_svg(ca, set(), set(), set())
    assert all(f'aria-label="C:{site}"' in svg for site in (3, 7, 12, 24))


def test_revision_backup_import_and_conflict_rollback(tmp_path):
    library = MolecularLibrary(tmp_path / "original.db")
    backup = tmp_path / "snapshot with spaces.db"
    library.backup(backup)
    with pytest.raises(FileExistsError):
        library.backup(backup)
    record = prepare_molecule("CCO", "First", "core")
    library.save(record)
    updated = prepare_molecule("[CH3:1][CH2:2]N", "Second", "core", previous=record)
    library.save(updated)
    conflict = tmp_path / "conflict.db"
    library.backup(conflict)
    library.delete(updated)
    final = tmp_path / "final.db"
    library.backup(final)
    remote = MolecularLibrary(tmp_path / "imported.db")
    assert remote.restore(conflict) == 2
    assert remote.list()[0] == [updated]
    assert remote.restore(final) == 1
    assert remote.list()[0] == []
    with pytest.raises(ValueError, match="changed"):
        library.save(replace(updated, name="Stale"))


def test_unrecognized_schema_is_preserved(tmp_path):
    path = tmp_path / "old.db"
    with sqlite3.connect(path) as db:
        db.execute("CREATE TABLE legacy (payload TEXT)")
        db.execute("INSERT INTO legacy VALUES ('original')")
    with pytest.raises(ValueError, match="Unrecognized"):
        MolecularLibrary(path).list()
    with sqlite3.connect(path) as db:
        assert db.execute("SELECT payload FROM legacy").fetchone() == ("original",)


@pytest.mark.parametrize("folder_exists", [False, True])
def test_exact_site_discovery_and_approval(tmp_path, folder_exists):
    core = prepare_molecule("C[C@H](O)CO", "Diol", "core")
    modifier = prepare_molecule("CC(=O)O", "Acetate source", "modifier")
    automatic = discover(core, modifier)
    assert len(automatic) == 2
    first = automatic[0]
    oxygen = dict(first.core_site.atoms)[4]
    assert discover(core, modifier, core_atoms={oxygen}) == (first,)
    assert discover(core, modifier, core_atoms={oxygen}, modifier_atoms={dict(first.modifier_site.atoms)[1]}) == (first,)
    assert not discover(core, modifier, core_atoms={1})
    rows, outcomes = generate_selected(core, modifier, [first])
    assert outcomes[0]["status"] == "generated"
    assert len(rows) == 1
    assert rows[0]["isomeric_smiles"] == Chem.MolToSmiles(Chem.MolFromSmiles("C[C@H](OC(=O)C)CO"))
    path = rows[0]["generation_provenance"][0]
    assert any(link["product_atom_id"] is None for link in path["atom_correspondence"])
    assert path["validation"]["stereo_status"] == "Fully specified"
    assert "data-atom" in viewer_svg(core, {oxygen}, set(), set(), hydrogens=True)
    run = tmp_path / "new run"
    if folder_exists:
        run.mkdir()
    write_selected_run(run, rows, outcomes)
    loaded = load_run_folder(run).candidates.iloc[0]
    assert loaded["generation_provenance"][0]["core"]["mapped_smiles"] == core.mapped_smiles
    assert (run / "boltz_ligands" / f"{rows[0]['candidate_id']}.yaml").is_file()
    with pytest.raises(FileExistsError):
        write_selected_run(run, rows, outcomes)
    unrelated = run / "notes.txt"
    unrelated.write_text("Keep this file", encoding="utf-8")
    rows[0]["candidate_name"] = "Replacement candidate"
    write_selected_run(run, rows, outcomes, overwrite=True)
    assert load_run_folder(run).candidates.iloc[0]["candidate_name"] == "Replacement candidate"
    assert unrelated.read_text(encoding="utf-8") == "Keep this file"
    with pytest.raises(ValueError, match="different reactant revision"):
        execute(replace(core, version=2), modifier, first)


def test_symmetric_matches_keep_both_pathways_and_correspondence():
    core = prepare_molecule("OCCO", "Ethylene glycol", "core")
    modifier = prepare_molecule("CC(=O)O", "Acid", "modifier")
    rows, outcomes = generate_selected(core, modifier, discover(core, modifier))
    assert {result["status"] for result in outcomes} == {"generated", "duplicate_product"}
    assert len(rows) == 1
    pathways = rows[0]["generation_provenance"]
    assert len(pathways) == 2
    assert pathways[0]["core_site"] != pathways[1]["core_site"]
    assert all(path["product_mapped_smiles"] for path in pathways)


def test_external_template_is_validated_without_gui_changes(tmp_path):
    path = tmp_path / "template.yaml"
    path.write_text("""
schema_version: 1
templates:
  - template_id: custom_condensation
    version: 1
    name: Custom condensation
    description: Test registration
    core_group: Acid
    modifier_group: Amine
    core_smarts: '[CX3:1](=O)[OH:2]'
    modifier_smarts: '[NH2:3]'
    bond_edits: [[1, 2, single, null], [1, 3, null, single]]
    leaving_atoms: [2]
    hydrogen_losses: [3]
    rationale: Validate the template loader.
    limitations: Connectivity only.
""", encoding="utf-8")
    core = prepare_molecule("CC(=O)O", "Acid", "core")
    modifier = prepare_molecule("CN", "Amine", "modifier")
    opportunities = discover(core, modifier, load_templates(path))
    assert {item.template.template_id for item in opportunities} == {"acid_amide", "custom_condensation"}
    _, outcomes = generate_selected(core, modifier, opportunities)
    assert {item["status"] for item in outcomes} == {"generated", "duplicate_product"}


@pytest.mark.parametrize(("smiles", "channel", "formula", "equivalent_paths"), [
    ("O=S(=O)(O)O", "alcohol_sulfate", "C2H6O4S", 2),
    ("O=P(O)(O)O", "alcohol_phosphate", "C2H7O4P", 3),
])
def test_inorganic_acid_condensation_keeps_equivalent_pathways(smiles, channel, formula, equivalent_paths):
    core = prepare_molecule("CCO", "Ethanol", "core")
    modifier = prepare_molecule(smiles, "Donor", "modifier")
    approvals = discover(core, modifier)
    assert len(approvals) == equivalent_paths
    rows, outcomes = generate_selected(core, modifier, approvals)
    assert len(rows) == 1 and len(outcomes) == equivalent_paths
    assert {outcome["reaction_channel"] for outcome in outcomes} == {channel}
    assert rows[0]["molecular_formula"] == formula


def test_targeted_generation_preserves_alkene_stereochemistry():
    modifier = prepare_molecule("NCC/C=C\\F", "Specified alkene", "modifier")
    core = prepare_molecule("CC(=O)O", "Acid", "core")
    rows, _ = generate_selected(core, modifier, discover(core, modifier))
    assert rows[0]["isomeric_smiles"] == Chem.MolToSmiles(Chem.MolFromSmiles("CC(=O)NCC/C=C\\F"))


def test_connection_table_uses_same_registration_pipeline(tmp_path):
    from ba_conjugate_generator.molecules import parse_mol_block

    before = prepare_molecule("[13CH3][C@H](F)[NH3+]", "Tagged amine", "modifier")
    block = before.mol_block
    received = prepare_molecule(block, "Connection table", "modifier", geometry=parse_mol_block(block), source_format="MOL block")
    assert received.isomeric_smiles == before.isomeric_smiles
    assert received.original_input == block
    assert received.provenance["input_format"] == "MOL block"
    MolecularLibrary(tmp_path / "library.db").save(received)
    restored, _ = MolecularLibrary(tmp_path / "library.db").list()
    assert restored == [received]


def test_invalid_product_is_reported_with_exact_provenance():
    from ba_conjugate_generator.reaction_templates import TEMPLATES

    core = prepare_molecule("CC(=O)O", "Acid", "core")
    modifier = prepare_molecule("CN", "Amine", "modifier")
    invalid_template = replace(TEMPLATES[0], bond_edits=((1, 3, "single", None), (1, 4, None, "triple")))
    opportunities = discover(core, modifier, [invalid_template])
    rows, outcomes = generate_selected(core, modifier, opportunities)
    assert not rows
    assert outcomes[0]["status"] == "invalid_product"
    assert outcomes[0]["provenance"]["core_site"]
    assert outcomes[0]["reason"]


def test_committed_registration_survives_immediate_process_exit(tmp_path):
    import subprocess
    import sys

    path = tmp_path / "abrupt exit library.sqlite3"
    command = (
        "from pathlib import Path; import os, sys; "
        "from ba_conjugate_generator.molecular_library import MolecularLibrary; "
        "from ba_conjugate_generator.molecules import prepare_molecule; "
        "MolecularLibrary(Path(sys.argv[1])).save(prepare_molecule('C[C@@H](F)Cl', 'Persisted', 'modifier')); "
        "os._exit(0)"
    )
    subprocess.run([sys.executable, "-c", command, str(path)], check=True)
    records, warnings = MolecularLibrary(path).list()
    assert not warnings and records[0].name == "Persisted"
    assert records[0].stereo_status == "Fully specified"


def test_generation_products_can_be_registered_with_their_atom_ids_and_pathway(tmp_path):
    core = prepare_molecule("CC(=O)O", "Acid", "core")
    modifier = prepare_molecule("CN", "Amine", "modifier")
    rows, _ = generate_selected(core, modifier, discover(core, modifier))
    product = rows[0]
    pathway = product["generation_provenance"][0]
    candidate = prepare_molecule(
        product["product_mapped_smiles"], "New core", "core", preserve_input_ids=True,
        provenance={"pathway": pathway["opportunity_id"]}, source_format="generated product",
    )
    path = tmp_path / "products.db"
    MolecularLibrary(path).save(candidate)
    registered = MolecularLibrary(path).list()[0][0]
    assert registered.isomeric_smiles == product["isomeric_smiles"]
    assert set(atom_index(registered.mol())) == {link["product_atom_id"] for link in pathway["atom_correspondence"] if link["product_atom_id"]}
    assert registered.provenance["pathway"] == pathway["opportunity_id"]


def test_approved_generation_spans_selected_reactant_pairs():
    from ba_conjugate_generator.selected_generation import generate_approved

    core = prepare_molecule("CC(=O)O", "Acid", "core")
    methylamine = prepare_molecule("CN", "Methylamine", "modifier")
    ethanol = prepare_molecule("CCO", "Ethanol", "modifier")
    approved = [(core, modifier, discover(core, modifier)[0]) for modifier in (methylamine, ethanol)]
    rows, outcomes = generate_approved(approved)
    assert [outcome["status"] for outcome in outcomes] == ["generated", "generated"]
    assert {row["isomeric_smiles"] for row in rows} == {"CNC(C)=O", "CCOC(C)=O"}
    assert {row["generation_provenance"][0]["modifier"]["id"] for row in rows} == {
        methylamine.molecule_id, ethanol.molecule_id
    }
