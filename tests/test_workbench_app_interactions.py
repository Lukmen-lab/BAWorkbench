import pytest

from pathlib import Path
from unittest.mock import patch

from streamlit.testing.v1 import AppTest

from ba_conjugate_workbench.preferences import ADD_WORKSPACE, GENERATION_WORKSPACE, LOAD_WORKSPACE


APP_PATH = Path(__file__).resolve().parents[1] / "ba_conjugate_workbench" / "app.py"


@pytest.fixture(autouse=True)
def isolated_preferences(tmp_path, monkeypatch):
    monkeypatch.setenv("BAWORKBENCH_HOME", str(tmp_path))


def choose_path(app, key, value):
    with patch("ba_conjugate_workbench.path_picker.choose_native_path", return_value=str(value)):
        app.button(key=f"browse_{key}").click().run()
    assert not app.exception


def test_candidate_row_selection_updates_selected_details_state():
    app = AppTest.from_file(APP_PATH, default_timeout=60).run()
    assert not app.exception

    candidate_table = app.dataframe[0].value
    first_candidate = str(candidate_table.iloc[0]["candidate_id"])
    second_candidate = str(candidate_table.iloc[1]["candidate_id"])
    assert app.session_state["selected_candidate_id"] == first_candidate

    app.session_state["candidate_table"] = {
        "selection": {"rows": [1], "columns": []}
    }
    app.run(timeout=60)

    assert not app.exception
    assert app.session_state["selected_candidate_id"] == second_candidate
    assert app.session_state["last_detail_candidate_id"] == second_candidate

    app.session_state["last_3d_result"] = object()
    app.session_state["conformer_key"] = ("old structure",)
    app.session_state["candidate_table"] = {"selection": {"rows": [], "columns": []}}
    app.run().run()
    assert not app.exception
    assert app.session_state["selected_candidate_id"] == ""
    assert app.session_state["last_detail_candidate_id"] == ""
    assert app.session_state["last_3d_result"] is None
    assert not app.get("iframe")


def test_run_folder_control_exposes_discovered_runs():
    app = AppTest.from_file(APP_PATH, default_timeout=60).run()
    assert not app.exception

    assert app.sidebar.button[0].label == "Terminate Workbench"

    app.radio(key="workspace").set_value(LOAD_WORKSPACE).run()
    run_folder = next(
        widget for widget in app.selectbox if widget.label == "Load existing run folder"
    )
    assert run_folder.value == "Bundled example"


def test_workspace_navigation_retains_selection_and_curation_draft():
    app = AppTest.from_file("ba_conjugate_workbench/app.py", default_timeout=60).run()
    selected = app.session_state["selected_candidate_id"]
    app.radio(key="workspace").set_value("Export").run()
    app.text_area(key="curation_notes_input").set_value("Draft").run()
    app.radio(key="workspace").set_value(GENERATION_WORKSPACE).run()
    assert not app.exception
    assert [header.value for header in app.header] == [GENERATION_WORKSPACE]
    app.radio(key="workspace").set_value("Export").run()
    assert not app.exception
    assert [header.value for header in app.header] == ["Export"]
    assert app.text_area(key="curation_notes_input").value == "Draft"
    app.radio(key="workspace").set_value("Inspection").run()
    assert not app.exception
    assert app.session_state["selected_candidate_id"] == selected
    assert "Curation notes" not in [widget.label for widget in app.text_area]


def test_settings_commit_immediately_and_restore_in_new_session(tmp_path):
    first = AppTest.from_file("ba_conjugate_workbench/app.py", default_timeout=60).run()
    path = str(tmp_path / "science café")
    choose_path(first, "settings_curation_folder", path)
    first = AppTest.from_file(APP_PATH, default_timeout=60).run()
    first.checkbox(key="show_2d").set_value(False).run()
    first.radio(key="workspace").set_value("Export").run()
    second = AppTest.from_file("ba_conjugate_workbench/app.py", default_timeout=60).run()
    assert not second.exception
    assert second.session_state["curation_folder"] == path
    assert not second.session_state["show_2d"]
    assert second.radio(key="workspace").value == "Export"


def test_registered_reactants_restore_and_filter_after_restart(tmp_path):
    from ba_conjugate_generator.molecular_library import MolecularLibrary

    first = AppTest.from_file(APP_PATH, default_timeout=60).run()
    first.radio(key="workspace").set_value(ADD_WORKSPACE).run()
    first.text_input(key="keep_name_core").set_value("Test diol").run()
    first.text_area(key="keep_smiles_core").set_value("C[C@H](O)CO").run()
    first.button(key="save_core").click().run()
    assert not first.exception
    first.text_input(key="keep_name_modifier").set_value("Test acid").run()
    first.text_area(key="keep_smiles_modifier").set_value("CC(=O)O").run()
    first.button(key="save_modifier").click().run()
    assert not first.exception
    saved = {item.category: item for item in MolecularLibrary(tmp_path / "molecules.sqlite3").list()[0]}

    second = AppTest.from_file(APP_PATH, default_timeout=60).run()
    assert second.radio(key="workspace").value == ADD_WORKSPACE
    second.radio(key="workspace").set_value(GENERATION_WORKSPACE).run()
    second.checkbox(key=f"keep_choose_core_{saved['core'].molecule_id}").check().run()
    second.checkbox(key=f"keep_choose_modifier_{saved['modifier'].molecule_id}").check().run()
    assert not second.exception
    assert second.metric[0].value == "0 / 2"
    next(button for button in second.button if button.label == "Select all compatible").click().run()
    assert second.metric[0].value == "2 / 2"
    second.radio(key="workspace").set_value("Export").run()
    second.radio(key="workspace").set_value(GENERATION_WORKSPACE).run()
    assert second.metric[0].value == "2 / 2"
    second.multiselect(key="keep_atom_selection_core").set_value([3]).run()
    assert second.metric[0].value == "0 / 1"
    assert not second.exception


@pytest.mark.parametrize("role", ["core", "modifier"])
def test_open_mol_file_registers_through_library_draft(tmp_path, role):
    from rdkit import Chem
    from rdkit.Chem import rdDepictor
    from ba_conjugate_generator.molecular_library import MolecularLibrary

    mol = Chem.MolFromSmiles("C[C@H](O)CO")
    rdDepictor.Compute2DCoords(mol)
    path = tmp_path / "editor export.mol"
    path.write_text(Chem.MolToMolBlock(mol, forceV3000=True), encoding="utf-8")
    app = AppTest.from_file(APP_PATH, default_timeout=60).run()
    app.radio(key="workspace").set_value(ADD_WORKSPACE).run()
    app.text_input(key=f"keep_name_{role}").set_value("Imported diol")
    app.radio(key=f"keep_input_format_{role}").set_value("MOL block").run()
    with patch("ba_conjugate_workbench.targeted_workspace.choose_native_path", return_value=str(path)):
        app.button(key=f"open_mol_{role}").click().run()
    assert not app.exception and not app.error
    assert app.text_area(key=f"keep_mol_{role}").value == path.read_text(encoding="utf-8")
    app.button(key=f"save_{role}").click().run()
    records, _ = MolecularLibrary(tmp_path / "molecules.sqlite3").list()
    assert [(record.category, record.isomeric_smiles) for record in records] == [
        (role, Chem.MolToSmiles(mol))
    ]


def test_library_design_is_separate_from_generation():
    app = AppTest.from_file(APP_PATH, default_timeout=60).run()
    app.radio(key="workspace").set_value(ADD_WORKSPACE).run()
    assert [header.value for header in app.header] == [ADD_WORKSPACE]
    assert len([widget for widget in app.text_input if widget.label == "Name"]) == 2
    assert any(widget.label == "Isomeric SMILES" for widget in app.text_area)

    app.radio(key="workspace").set_value(GENERATION_WORKSPACE).run()
    assert [header.value for header in app.header] == [GENERATION_WORKSPACE]
    assert not [widget for widget in app.text_input if widget.label == "Name"]
    assert not [widget for widget in app.button if widget.label in {"Register molecule", "Save new revision"}]


def test_reset_preferences_preserves_custom_library(tmp_path):
    from ba_conjugate_generator.molecular_library import MolecularLibrary
    from ba_conjugate_generator.molecules import prepare_molecule

    location = tmp_path / "curated library café.db"
    item = prepare_molecule("CCO", "Ethanol", "core")
    library = MolecularLibrary(location)
    library.save(item)
    app = AppTest.from_file(APP_PATH, default_timeout=60).run()
    choose_path(app, "settings_library_path", location)
    app = AppTest.from_file(APP_PATH, default_timeout=60).run()
    choose_path(app, "settings_curation_folder", tmp_path / "changed")
    app = AppTest.from_file(APP_PATH, default_timeout=60).run()
    next(widget for widget in app.button if widget.label == "Reset preferences").click().run()
    assert not app.exception
    assert app.session_state["library_path"] == str(location)
    assert app.session_state["curation_folder"] == "outputs/workbench_curation"
    assert library.list()[0] == [item]


def test_load_previous_candidate_file_retains_saved_curation(tmp_path):
    candidate_file = tmp_path / "historical candidates.tsv"
    candidate_file.write_text(
        "candidate_id\tcandidate_name\tisomeric_smiles\tcuration_status\tcuration_notes\n"
        "older-1\tSaved ethanol\tCCO\thigh_priority_for_MS\tFrom the previous run\n",
        encoding="utf-8",
    )
    app = AppTest.from_file(APP_PATH, default_timeout=60).run()
    app.radio(key="workspace").set_value(LOAD_WORKSPACE).run()
    choose_path(app, "load_candidate_file", candidate_file)
    assert app.session_state["candidate_file"] == str(candidate_file)
    reopened = AppTest.from_file(APP_PATH, default_timeout=60).run()
    assert reopened.radio(key="workspace").value == "Inspection"
    assert reopened.dataframe[0].value.iloc[0]["candidate_id"] == "older-1"
    reopened.radio(key="workspace").set_value("Export").run()
    assert reopened.selectbox(key="curation_status_input").value == "high_priority_for_MS"
    assert reopened.text_area(key="curation_notes_input").value == "From the previous run"


def test_export_filters_and_saves_curation(tmp_path):
    from ba_conjugate_workbench.curation import load_curation
    from ba_conjugate_workbench.preferences import DEFAULTS, write_settings

    preferences = {**DEFAULTS, "curation_folder": str(tmp_path / "curation"),
                   "export_folder": str(tmp_path / "export"), "workspace": "Export"}
    write_settings(tmp_path / "settings.json", preferences)
    app = AppTest.from_file(APP_PATH, default_timeout=60).run()
    app.multiselect(key="keep_filter_parent_ba_core").set_value(["LCA"]).run()
    assert all("LCA_" in label for label in app.selectbox(key="keep_curation_candidate").options)
    app.selectbox(key="curation_status_input").select("include_for_docking")
    app.text_input(key="reviewer_input").set_value("Reviewer")
    app.text_area(key="curation_notes_input").set_value("Reviewed in Export")
    next(button for button in app.button if button.label == "Save curation for selected").click().run()
    records = load_curation(tmp_path / "curation" / "curation_state.tsv")
    assert len(records) == 1
    assert records.iloc[0]["curation_status"] == "include_for_docking"
    assert records.iloc[0]["curation_notes"] == "Reviewed in Export"
    app.multiselect(key="keep_filter_curation_status").set_value(["include_for_docking"]).run()
    next(button for button in app.button if button.label == "Export visible candidates").click().run()
    rows = (tmp_path / "export" / "visible_candidates.tsv").read_text(encoding="utf-8").splitlines()
    assert len(rows) == 2 and "Reviewed in Export" in rows[1]


def test_molecule_choices_keep_multiple_checked_and_show_overflow():
    app = AppTest.from_file(APP_PATH, default_timeout=60).run()
    app.radio(key="workspace").set_value(GENERATION_WORKSPACE).run()
    app.checkbox(key="keep_choose_core_predefined:core:CA").check()
    app.checkbox(key="keep_choose_core_predefined:core:DCA").check()
    modifier_keys = [widget.key for widget in app.checkbox if widget.key and widget.key.startswith("keep_choose_modifier_")]
    for key in modifier_keys[:10]:
        app.checkbox(key=key).check()
    app.run()
    assert not app.exception and not app.error
    assert app.checkbox(key="keep_choose_core_predefined:core:CA").value
    assert app.checkbox(key="keep_choose_core_predefined:core:DCA").value
    assert len(app.session_state["keep_modifier_registry"]) == 10
    assert any(expander.label == "+1 more selected" for expander in app.expander)
    assert int(app.metric[0].value.split("/")[-1].replace(",", "")) > 2


def test_expanded_defaults_appear_in_both_generation_workflows():
    app = AppTest.from_file(APP_PATH, default_timeout=60).run()
    app.radio(key="workspace").set_value(ADD_WORKSPACE).run()
    assert any(expander.label == "5β-cholane reference" for expander in app.expander)
    app.text_input(key="keep_search_core").set_value("HDCA").run()
    app.button(key="select_all_core").click().run()
    assert app.checkbox(key="keep_choose_core_predefined:core:HDCA").value
    app.radio(key="workspace").set_value(GENERATION_WORKSPACE).run()
    app.text_input(key="keep_search_core").set_value("HDCA")
    app.text_input(key="keep_search_modifier").set_value("ornithine").run()
    app.button(key="select_all_modifier").click().run()
    assert next(widget for widget in app.checkbox if widget.label == "L-ornithine · predefined").value
    assert len(app.session_state["keep_core_registry"]) == 1
    assert len(app.session_state["keep_modifier_registry"]) == 1
    assert not app.exception and not app.error
    assert int(app.metric[0].value.split("/")[-1].replace(",", "")) >= 2
    app.text_input(key="keep_search_core").set_value("LCA").run()
    assert "predefined:core:HDCA" in app.session_state["keep_core_registry"]
    app.button(key="deselect_all_core").click().run()
    assert app.session_state["keep_core_registry"] == []
    app.text_input(key="keep_search_core").set_value("HDCA").run()
    assert not app.checkbox(key="keep_choose_core_predefined:core:HDCA").value
    assert len(app.session_state["keep_modifier_registry"]) == 1
    app.button(key="deselect_all_modifier").click().run()
    assert app.session_state["keep_modifier_registry"] == []
    app.button(key="deselect_all_keep_enabled_templates").click().run()
    assert app.multiselect(key="keep_enabled_templates").value == []

    app.radio(key="keep_generation_workflow").set_value("Predefined bile acid reactions").run()
    assert not app.exception and not app.error
    choices = app.multiselect(key="keep_ba_core_selection")
    assert len(choices.options) == 24
    assert "HDCA" in choices.value and "5β-cholanic acid" in choices.value
    assert "5β-cholane" not in choices.options
    choices.set_value(["HDCA"]).run()
    app.button(key="select_all_keep_ba_core_selection").click().run()
    assert len(app.multiselect(key="keep_ba_core_selection").value) == 24
    app.button(key="deselect_all_keep_ba_core_selection").click().run()
    assert app.multiselect(key="keep_ba_core_selection").value == []
    app.button(key="deselect_all_batch_channels").click().run()
    channels = [widget.value for widget in app.checkbox if (widget.key or "").startswith("keep_legacy_channel_")]
    assert channels and not any(channels)


def test_bulk_selection_on_inspection_and_export_lists():
    app = AppTest.from_file(APP_PATH, default_timeout=60).run()
    app.button(key="select_all_keep_additional_columns").click().run()
    columns = app.multiselect(key="keep_additional_columns")
    assert columns.value == columns.options and columns.value
    app.button(key="deselect_all_keep_additional_columns").click().run()
    assert app.multiselect(key="keep_additional_columns").value == []
    app.radio(key="workspace").set_value("Export").run()
    app.button(key="select_all_keep_filter_parent_ba_core").click().run()
    cores = app.multiselect(key="keep_filter_parent_ba_core")
    assert cores.value == cores.options and cores.value
    app.button(key="deselect_all_keep_filter_parent_ba_core").click().run()
    assert app.multiselect(key="keep_filter_parent_ba_core").value == []
    assert not app.exception and not app.error


def test_selected_output_accepts_new_name_and_confirms_overwrite(tmp_path):
    app = AppTest.from_file(APP_PATH, default_timeout=60).run()
    app.radio(key="workspace").set_value(GENERATION_WORKSPACE).run()
    app.text_input(key="keep_search_core").set_value("HDCA")
    app.text_input(key="keep_search_modifier").set_value("ornithine").run()
    app.button(key="select_all_core").click().run()
    app.button(key="select_all_modifier").click().run()
    next(button for button in app.button if button.label == "Select all compatible").click().run()
    output = tmp_path / "New run"
    with patch("ba_conjugate_workbench.path_picker.choose_native_path", return_value=str(output)) as picker:
        app.button(key="browse_selected_output").click().run()
    assert picker.call_args.kwargs["folder_name"]
    assert not output.exists()

    output.mkdir()
    existing = output / "candidates_full.csv"
    existing.write_text("Original", encoding="utf-8")
    with patch("ba_conjugate_workbench.path_picker.choose_native_path", return_value=str(output)) as picker:
        app.button(key="browse_existing_selected_output").click().run()
    assert not picker.call_args.kwargs["folder_name"]

    def generate():
        return next(button for button in app.button if button.label == "Generate Selected Modifications")

    generate().click().run()
    assert not app.exception and not app.error
    assert app.button(key="confirm_selected_overwrite")
    app.button(key="cancel_selected_overwrite").click().run()
    assert existing.read_text(encoding="utf-8") == "Original"
    generate().click().run()
    with patch("ba_conjugate_workbench.targeted_workspace.start_generation") as start:
        app.button(key="confirm_selected_overwrite").click().run()
    assert start.call_args.args[1] == output
    assert start.call_args.kwargs == {"overwrite": True}


def test_generate_conjugations_can_remove_a_saved_user_core(tmp_path):
    from ba_conjugate_generator.molecular_library import MolecularLibrary
    from ba_conjugate_generator.molecules import prepare_molecule

    library = MolecularLibrary(tmp_path / "molecules.sqlite3")
    core = prepare_molecule("CCO", "Test core", "core")
    library.save(core)
    app = AppTest.from_file(APP_PATH, default_timeout=60).run()
    app.radio(key="workspace").set_value(GENERATION_WORKSPACE).run()
    app.checkbox(key="keep_choose_core_predefined:core:CA").check().run()
    assert not any(widget.label.startswith("Confirm removal") for widget in app.checkbox)
    app.checkbox(key=f"keep_choose_core_{core.molecule_id}").check().run()
    app.selectbox(key="keep_core_focus").select(core.molecule_id).run()
    app.checkbox(key=f"keep_delete_confirm_core_{core.molecule_id}").check().run()
    app.button(key="delete_core").click().run()
    assert not app.exception and not app.error
    assert library.list()[0] == []
    assert app.session_state["keep_core_registry"] == ["predefined:core:CA"]


def test_previous_run_dropdown_loads_discovered_folder(tmp_path):
    from ba_conjugate_workbench.preferences import DEFAULTS, write_settings

    folder = tmp_path / "historical run"
    folder.mkdir()
    (folder / "candidates_full.csv").write_text(
        "candidate_id,candidate_name,isomeric_smiles\narchive-1,Archived conjugation,CCO\n", encoding="utf-8"
    )
    write_settings(tmp_path / "settings.json", {**DEFAULTS, "run_search_root": str(tmp_path), "workspace": LOAD_WORKSPACE})
    app = AppTest.from_file(APP_PATH, default_timeout=60).run()
    discovered = folder.as_posix()
    assert discovered in app.selectbox(key="keep_discovered_run").options
    app.selectbox(key="keep_discovered_run").select(discovered)
    next(button for button in app.button if button.label == "Load selected run").click().run()
    assert not app.exception and not app.error
    assert app.radio(key="workspace").value == "Inspection"
    assert app.dataframe[0].value.iloc[0]["candidate_id"] == "archive-1"
