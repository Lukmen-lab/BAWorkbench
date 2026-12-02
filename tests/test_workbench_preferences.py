from __future__ import annotations

from pathlib import Path

import pytest
import yaml

from ba_conjugate_generator.exports import export_boltz_ligands
from ba_conjugate_workbench.preferences import (
    DEFAULTS, GENERATION_WORKSPACE, PATH_LABELS, read_settings, write_settings,
)


def test_settings_path_roundtrip_and_corrupt_settings_retained(tmp_path: Path):
    config = tmp_path / "settings.json"
    expected = DEFAULTS.copy()
    for key in (*PATH_LABELS, "run_folder", "candidate_file", "selected_output"):
        expected[key] = rf"\\network-server\science café\{key}"
    write_settings(config, expected)
    assert read_settings(config) == expected
    assert not list(tmp_path.glob("tmp*"))
    config.write_text("{broken", encoding="utf-8")
    with pytest.raises(ValueError):
        read_settings(config)
    assert config.read_text(encoding="utf-8") == "{broken"


def test_legacy_generation_workspace_name_is_migrated(tmp_path: Path):
    config = tmp_path / "settings.json"
    write_settings(config, {**DEFAULTS, "workspace": "Generation"})
    assert read_settings(config)["workspace"] == GENERATION_WORKSPACE


def test_boltz_yaml_preserves_alkene_stereo_and_refuses_collisions(tmp_path: Path):
    candidate = {"candidate_id": "stereo_1", "isomeric_smiles": "F/C=C\\Cl", "candidate_name": 'Quoted "name"'}
    destination = tmp_path / "ligands"
    assert export_boltz_ligands([candidate], destination, overwrite=False) == 1
    path = destination / "stereo_1.yaml"
    assert yaml.safe_load(path.read_text(encoding="utf-8"))["ligand"] == {
        "id": "stereo_1", "smiles": "F/C=C\\Cl", "name": 'Quoted "name"',
    }
    with pytest.raises(FileExistsError):
        export_boltz_ligands([candidate], destination, overwrite=False)
