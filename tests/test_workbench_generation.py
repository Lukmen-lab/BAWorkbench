import pandas as pd
import pytest

from ba_conjugate_generator.cores import CORE_REGISTRY
import ba_conjugate_workbench.generation_controls as generation_controls
from ba_conjugate_workbench.generation_controls import WorkbenchGenerationRequest, run_generation


def test_default_batch_exports_into_empty_folder_and_protects_saved_files(tmp_path):
    request = WorkbenchGenerationRequest(
        cores=list(CORE_REGISTRY), mode="primary_docking", output=tmp_path,
        enabled_channels=frozenset(),
    )
    run_generation(request)
    candidates_file = tmp_path / "candidates_full.csv"
    original = candidates_file.read_bytes()
    rows = pd.read_csv(candidates_file)
    assert set(rows["parent_core_abbrev"]) == set(CORE_REGISTRY)
    assert len(list((tmp_path / "boltz_ligands").glob("*.yaml"))) == len(CORE_REGISTRY)
    assert not (tmp_path / ".baworkbench-run.lock").exists()

    with pytest.raises(FileExistsError, match="empty output folder"):
        run_generation(request)
    assert candidates_file.read_bytes() == original


def test_workbench_generation_includes_lca_and_tauro_conjugates(tmp_path):
    summary = run_generation(
        WorkbenchGenerationRequest(
            cores=["CA", "LCA"],
            mode="primary_docking",
            output=tmp_path,
        )
    )

    candidates = pd.read_csv(tmp_path / "candidates_full.tsv", sep="\t")
    csv_candidates = pd.read_csv(tmp_path / "candidates_full.csv")
    tauro = candidates[
        (candidates["partner_normalized_name"] == "taurine")
        & (candidates["reaction_channel"] == "C24_amide")
    ]
    unmodified = candidates[candidates["reaction_channel"] == "unmodified"]
    csv_unmodified = csv_candidates[csv_candidates["reaction_channel"] == "unmodified"]

    assert summary["candidate_count"] == len(candidates)
    assert summary["unmodified_ba_count"] == 2
    assert candidates["candidate_id"].is_unique
    assert set(candidates["parent_core_abbrev"]) == {"CA", "LCA"}
    assert set(tauro["parent_core_abbrev"]) == {"CA", "LCA"}
    assert set(tauro["molecular_formula"]) == {"C26H45NO7S", "C26H45NO5S"}
    assert tauro["site_validation_passed"].all()
    assert set(unmodified["parent_core_abbrev"]) == {"CA", "LCA"}
    assert set(unmodified["molecular_formula"]) == {"C24H40O5", "C24H40O3"}
    assert (unmodified["mass_shift_from_parent_core"] == 0.0).all()
    assert unmodified["docking_ready"].all()
    assert len(csv_unmodified) == 2
    assert set(csv_unmodified["parent_core_abbrev"]) == {"CA", "LCA"}
    assert csv_unmodified["candidate_name"].notna().all()
    assert csv_unmodified["isomeric_smiles"].notna().all()
    assert csv_unmodified["neutral_monoisotopic_mass"].notna().all()


def test_manual_review_filter_never_removes_unmodified_ba_references(tmp_path):
    summary = run_generation(
        WorkbenchGenerationRequest(
            cores=["CA", "LCA"],
            mode="manual_review",
            output=tmp_path,
            include_manual_review=False,
        )
    )

    candidates = pd.read_csv(tmp_path / "candidates_full.csv")
    unmodified = candidates[candidates["reaction_channel"] == "unmodified"]

    assert summary["candidate_count"] == 2
    assert summary["unmodified_ba_count"] == 2
    assert set(unmodified["parent_core_abbrev"]) == {"CA", "LCA"}
    assert not unmodified["manual_review_required"].any()
    assert unmodified["docking_ready"].all()


def test_workbench_repairs_missing_unmodified_rows_instead_of_crashing(tmp_path, monkeypatch):
    monkeypatch.setattr(
        generation_controls,
        "generate_candidates",
        lambda cores, partners, config: ([], [], []),
    )

    summary = run_generation(
        WorkbenchGenerationRequest(
            cores=["CA", "LCA"],
            mode="primary_docking",
            output=tmp_path,
        )
    )
    candidates = pd.read_csv(tmp_path / "candidates_full.csv")

    assert summary["candidate_count"] == 2
    assert summary["unmodified_ba_count"] == 2
    assert summary["unmodified_ba_repaired"]
    assert set(candidates["parent_core_abbrev"]) == {"CA", "LCA"}
    assert set(candidates["reaction_channel"]) == {"unmodified"}


def test_batch_channels_remain_independently_selectable(tmp_path):
    summary = run_generation(
        WorkbenchGenerationRequest(
            cores=["CA"], mode="broad_covalent", output=tmp_path, max_saccharide_dp=2,
            enabled_channels=frozenset({"BA_O_phosphorylation", "BA_O_glycoside"}),
        )
    )
    rows = pd.read_csv(tmp_path / "candidates_full.csv")
    assert summary["candidate_count"] == len(rows)
    assert set(rows["reaction_channel"]) == {"unmodified", "BA_O_phosphorylation", "BA_O_glycoside"}
    assert "BA_polymeric_fragment_model" not in set(rows["candidate_category"])
