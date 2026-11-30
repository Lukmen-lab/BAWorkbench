import pytest

from pathlib import Path

from streamlit.testing.v1 import AppTest


APP_PATH = Path(__file__).resolve().parents[1] / "ba_conjugate_workbench" / "app.py"


@pytest.fixture(autouse=True)
def isolated_preferences(tmp_path, monkeypatch):
    monkeypatch.setenv("BAWORKBENCH_HOME", str(tmp_path))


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


def test_run_folder_control_exposes_discovered_runs():
    app = AppTest.from_file(APP_PATH, default_timeout=60).run()
    assert not app.exception

    assert app.sidebar.button[0].label == "Terminate Workbench"

    run_folder = next(
        widget for widget in app.selectbox if widget.label == "Load existing run folder"
    )
    assert run_folder.value == "Bundled example"


def test_workspace_navigation_retains_selection_and_curation_draft():
    app = AppTest.from_file("ba_conjugate_workbench/app.py", default_timeout=60).run()
    selected = app.session_state["selected_candidate_id"]
    app.text_area(key="curation_notes_input").set_value("Draft").run()
    app.radio(key="workspace").set_value("Generation").run()
    assert not app.exception
    assert [header.value for header in app.header] == ["Generation"]
    app.radio(key="workspace").set_value("Export").run()
    assert not app.exception
    assert [header.value for header in app.header] == ["Export"]
    app.radio(key="workspace").set_value("Inspection").run()
    assert not app.exception
    assert app.session_state["selected_candidate_id"] == selected
    assert app.text_area(key="curation_notes_input").value == "Draft"


def test_settings_commit_immediately_and_restore_in_new_session(tmp_path):
    first = AppTest.from_file("ba_conjugate_workbench/app.py", default_timeout=60).run()
    path = str(tmp_path / "science café")
    first.text_input(key="curation_folder").set_value(path).run()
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
    first.radio(key="workspace").set_value("Generation").run()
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
    assert second.radio(key="workspace").value == "Generation"
    second.selectbox(key="keep_core_registry").select(saved["core"].molecule_id).run()
    second.selectbox(key="keep_modifier_registry").select(saved["modifier"].molecule_id).run()
    assert not second.exception
    assert second.metric[0].value == "0 / 2"
    next(button for button in second.button if button.label == "Select all compatible").click().run()
    assert second.metric[0].value == "2 / 2"
    second.radio(key="workspace").set_value("Export").run()
    second.radio(key="workspace").set_value("Generation").run()
    assert second.metric[0].value == "2 / 2"
    second.multiselect(key="keep_atom_selection_core").set_value([3]).run()
    assert second.metric[0].value == "0 / 1"
    assert not second.exception


def test_reset_preferences_preserves_custom_library(tmp_path):
    from ba_conjugate_generator.molecular_library import MolecularLibrary
    from ba_conjugate_generator.molecules import prepare_molecule

    location = tmp_path / "curated library café.db"
    item = prepare_molecule("CCO", "Ethanol", "core")
    library = MolecularLibrary(location)
    library.save(item)
    app = AppTest.from_file(APP_PATH, default_timeout=60).run()
    app.text_input(key="library_path").set_value(str(location)).run()
    app.text_input(key="curation_folder").set_value(str(tmp_path / "changed")).run()
    next(widget for widget in app.button if widget.label == "Reset preferences").click().run()
    assert not app.exception
    assert app.session_state["library_path"] == str(location)
    assert app.session_state["curation_folder"] == "outputs/workbench_curation"
    assert library.list()[0] == [item]
