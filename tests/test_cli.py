import subprocess
import sys

import pytest

from ba_conjugate_workbench import launcher


def test_cli_help():
    result = subprocess.run([sys.executable, "-m", "ba_conjugate_generator.cli", "--help"], capture_output=True, text=True)
    assert result.returncode == 0
    assert "generate" in result.stdout


def test_workbench_console_launcher(monkeypatch):
    captured = {}

    def fake_call(command):
        captured["command"] = command
        return 0

    monkeypatch.setattr(launcher.subprocess, "call", fake_call)
    monkeypatch.setattr(launcher, "available_port", lambda: 8507)

    with pytest.raises(SystemExit, match="0"):
        launcher.main()

    command = captured["command"]
    assert command[:4] == [sys.executable, "-m", "streamlit", "run"]
    assert command[4].endswith("ba_conjugate_workbench\\app.py") or command[4].endswith(
        "ba_conjugate_workbench/app.py"
    )
    assert command[command.index("--server.port") + 1] == "8507"
    assert command[-2:] == ["--browser.gatherUsageStats", "false"]


def test_available_port_skips_occupied_port():
    with launcher.socket.socket(launcher.socket.AF_INET, launcher.socket.SOCK_STREAM) as occupied:
        occupied.bind(("127.0.0.1", 0))
        port = occupied.getsockname()[1]
        assert launcher.available_port(port, port + 1) == port + 1
