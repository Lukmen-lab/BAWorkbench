from pathlib import Path
from types import SimpleNamespace

import tkinter as tk
from tkinter import filedialog

from ba_conjugate_workbench.native_path_dialog import select_path
from ba_conjugate_workbench import path_picker


class FakeRoot:
    def __init__(self):
        self.calls = []

    def withdraw(self):
        self.calls.append("withdraw")

    def attributes(self, *args):
        self.calls.append(("attributes", args))

    def update(self):
        self.calls.append("update")

    def destroy(self):
        self.calls.append("destroy")


def test_streamlit_wrapper_uses_main_thread_helper(monkeypatch, tmp_path):
    captured = {}

    def run(command, **options):
        captured["command"] = command
        captured["options"] = options
        return SimpleNamespace(returncode=0, stdout='"R:\\\\selected"\n', stderr="")

    monkeypatch.setattr(path_picker.subprocess, "run", run)
    selected = path_picker.choose_native_path("Choose", "", tmp_path)

    assert selected == "R:\\selected"
    assert captured["command"][1:3] == ["-m", "ba_conjugate_workbench.native_path_dialog"]
    assert captured["options"]["creationflags"] == getattr(path_picker.subprocess, "CREATE_NO_WINDOW", 0)


def test_native_folder_browser_starts_at_nearest_existing_folder(tmp_path, monkeypatch):
    root = FakeRoot()
    captured = {}
    monkeypatch.setattr(tk, "Tk", lambda: root)

    def askdirectory(**options):
        captured.update(options)
        return str(tmp_path)

    monkeypatch.setattr(filedialog, "askdirectory", askdirectory)
    selected = select_path("Choose output", "future/run", tmp_path, directory=True)

    assert selected == str(tmp_path)
    assert Path(captured["initialdir"]) == tmp_path
    assert captured["mustexist"] is False
    assert root.calls[-1] == "destroy"


def test_native_file_browser_uses_open_dialog_and_filters(tmp_path, monkeypatch):
    root = FakeRoot()
    chosen = tmp_path / "candidates.tsv"
    captured = {}
    monkeypatch.setattr(tk, "Tk", lambda: root)

    def askopenfilename(**options):
        captured.update(options)
        return str(chosen)

    monkeypatch.setattr(filedialog, "askopenfilename", askopenfilename)
    selected = select_path(
        "Choose candidates", chosen, tmp_path, directory=False, allow_new=False,
        suffixes=(".tsv", ".csv"),
    )

    assert selected == str(chosen)
    assert captured["initialfile"] == "candidates.tsv"
    assert captured["filetypes"][0] == ("Supported files", "*.tsv *.csv")
    assert root.calls[-1] == "destroy"
