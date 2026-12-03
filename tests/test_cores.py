import pytest
from rdkit import Chem

from ba_conjugate_generator.config import GeneratorConfig
from ba_conjugate_generator.cores import CHOLANE_REFERENCE_SMILES, CORE_REGISTRY, get_cores
from ba_conjugate_generator.generator import generate_candidates
from ba_conjugate_generator.molecules import predefined_molecules
from ba_conjugate_generator.partners import built_in_partners
from ba_conjugate_generator.reaction_templates import discover
from ba_conjugate_generator.reactions import ba_o_acyl, c24_amides
from ba_conjugate_generator.selected_generation import generate_selected
from ba_conjugate_generator.site_validation import clear_atom_maps, validate_modified_site


VERIFIED_CORES = {
    "3-oxo-LCA": "KIQFUORWRVZTHT-OPTMKGCMSA-N",
    "7oxoCDCA": "DXOCDBGWDZAYRQ-AURDAFMXSA-N",
    "12-oxo-LCA": "CVNYHSDFZXHMMJ-VPUMZWJWSA-N",
    "3-oxo-DCA": "WMUMZOAFCDOTRW-OVEHVULHSA-N",
    "7-oxo-DCA": "RHCPKKNRWFXMAT-RRWYKFPJSA-N",
    "3,7-dioxo-LCA": "IOOKJGQHLHXYEF-FFFIEFPASA-N",
    "isoLCA": "SMEROWZSTRWXGI-WFVDQZAMSA-N",
    "isoDCA": "KXGVEGMKQFWNSR-OFYXWCICSA-N",
    "isoCDCA": "RUDATBOHQWOJDD-JGFDLHJZSA-N",
    "isoUDCA": "RUDATBOHQWOJDD-DNMBCGTGSA-N",
    "alloLCA": "SMEROWZSTRWXGI-NWFSOSCSSA-N",
    "isoalloLCA": "SMEROWZSTRWXGI-XBESLWPFSA-N",
    "5β-cholanic acid": "RPKLZQLYODPWTM-LVVAJZGHSA-N",
    "HDCA": "DGABKXLVXPYZII-SIBKNCMHSA-N",
    "HCA": "DKPMWHFRUGMUKF-KWXDGCAGSA-N",
    "α-MCA": "DKPMWHFRUGMUKF-CRKPLTDNSA-N",
    "β-MCA": "DKPMWHFRUGMUKF-GDYCBZMLSA-N",
    "ω-MCA": "DKPMWHFRUGMUKF-NTPBNISXSA-N",
}


def test_core_registry_loads_all_default_acids():
    assert set(CORE_REGISTRY) == {"CA", "CDCA", "DCA", "LCA", "UDCA", "7oxoCA"} | VERIFIED_CORES.keys()
    assert all(core.mol is not None for core in get_cores())


@pytest.mark.parametrize("abbrev,inchikey", VERIFIED_CORES.items())
def test_verified_cores_keep_stereochemistry_in_mapped_templates(abbrev, inchikey):
    core = CORE_REGISTRY[abbrev]
    assert Chem.MolToInchiKey(core.mol) == inchikey
    assert Chem.MolToInchiKey(clear_atom_maps(core.mapped_mol)) == inchikey
    assert {atom.GetAtomMapNum() for atom in core.mapped_mol.GetAtoms()} >= set(range(1, 25)) | {124, 224}


def test_cholane_is_a_reference_and_oxo_core_keeps_legacy_key():
    reference = Chem.MolFromSmiles(CHOLANE_REFERENCE_SMILES)
    assert Chem.MolToInchiKey(reference) == "QSHQKIURKJITMZ-OBUPQJQESA-N"
    assert "5β-cholane" not in CORE_REGISTRY
    assert get_cores(["7-oxo-LCA"]) == get_cores(["7oxoCDCA"])


def test_ornithine_and_c6_generate_at_the_requested_sites():
    partners = {partner.normalized_name: partner for partner in built_in_partners()}
    ornithine = partners["ornithine"]
    assert Chem.MolToInchiKey(ornithine.mol) == "AHLPHDHHMVZTML-BYPYZUCNSA-N"
    core = CORE_REGISTRY["HDCA"]
    amides = c24_amides(core, ornithine)
    assert len(amides) == 2
    assert len({Chem.MolToInchiKey(clear_atom_maps(product.mol)) for product in amides}) == 2
    assert all(validate_modified_site(core, product.mol, "C24").passed for product in amides)
    esters = ba_o_acyl(core, ornithine, "C6")
    assert len(esters) == 1
    assert validate_modified_site(core, esters[0].mol, "C6").passed


def test_candidate_names_locate_both_ornithine_attachments_and_core_sites():
    ornithine = next(partner for partner in built_in_partners() if partner.normalized_name == "ornithine")
    rows, invalid, _ = generate_candidates(get_cores(["HDCA"]), [ornithine], GeneratorConfig())
    assert not invalid
    amides = [row for row in rows if row["reaction_channel"] == "C24_amide"]
    assert len(amides) == 2
    for row in amides:
        assert "HDCA [C24-COOH]" in row["candidate_name"]
        atom_number = row["partner_attachment_atom_index"] + 1
        assert f"atom {atom_number}]" in row["candidate_name"]
    assert any("[C6-OH]" in row["candidate_name"] and "[carboxyl C, atom 4]" in row["candidate_name"] for row in rows)

    core = next(record for record in predefined_molecules() if record.molecule_id == "predefined:core:HDCA")
    modifier = next(record for record in predefined_molecules() if record.name == "L-ornithine")
    selected, outcomes = generate_selected(core, modifier, discover(core, modifier))
    assert all(outcome["status"] == "generated" for outcome in outcomes)
    names = {row["candidate_name"] for row in selected}
    assert any("[C24] + L-ornithine [N:7]" in name for name in names)
    assert any("[C24] + L-ornithine [N:9]" in name for name in names)
    assert any("[C6-OH] + L-ornithine [C:4]" in name for name in names)


def test_each_core_has_expected_available_sites():
    assert CORE_REGISTRY["CA"].hydroxyl_sites == ("C3-OH", "C7-OH", "C12-OH")
    assert CORE_REGISTRY["CDCA"].hydroxyl_sites == ("C3-OH", "C7-OH")
    assert CORE_REGISTRY["DCA"].hydroxyl_sites == ("C3-OH", "C12-OH")
    assert CORE_REGISTRY["LCA"].hydroxyl_sites == ("C3-OH",)
    assert CORE_REGISTRY["UDCA"].hydroxyl_sites == ("C3-OH", "C7-OH")
    assert CORE_REGISTRY["7oxoCA"].hydroxyl_sites == ("C3-OH", "C12-OH")
    assert CORE_REGISTRY["7oxoCDCA"].hydroxyl_sites == ("C3-OH",)
