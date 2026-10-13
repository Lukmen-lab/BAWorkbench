from pathlib import Path

from streamlit.testing.v1 import AppTest


APP_PATH = Path(__file__).resolve().parents[1] / "ba_conjugate_workbench" / "app.py"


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
    assert run_folder.value == "examples/example_run"


def test_sidebar_workflow_blocks_are_separated_and_ordered():
    app = AppTest.from_file(APP_PATH, default_timeout=60).run()
    assert not app.exception

    sidebar_items = list(app.sidebar)
    headers = [item.value for item in app.sidebar.header]
    assert headers == [
        "Load generated results",
        "New generation",
        "Filtering",
        "Export",
        "Visualization",
    ]
    assert sum(type(item).__name__ == "Divider" for item in sidebar_items) == 5

    def position(element_type, text):
        return next(
            index
            for index, item in enumerate(sidebar_items)
            if type(item).__name__ == element_type
            and (getattr(item, "label", None) == text or getattr(item, "value", None) == text)
        )

    assert position("TextInput", "Load candidates_full.tsv/csv/json") < position("Button", "Reload")
    assert position("Button", "Reload") < position("Header", "New generation")
    assert position("Header", "New generation") < position("TextInput", "New run name")
    assert position("TextInput", "New run name") < position("Selectbox", "Generation mode")
