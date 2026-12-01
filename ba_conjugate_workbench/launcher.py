"""Console launcher for the Streamlit Workbench."""

from __future__ import annotations

import socket
import subprocess
import sys
from pathlib import Path


def available_port(first: int = 8501, last: int = 8599) -> int:
    """Return an unused loopback port without joining an older server."""
    for port in range(first, last + 1):
        with socket.socket(socket.AF_INET, socket.SOCK_STREAM) as probe:
            if hasattr(socket, "SO_EXCLUSIVEADDRUSE"):
                probe.setsockopt(socket.SOL_SOCKET, socket.SO_EXCLUSIVEADDRUSE, 1)
            try:
                probe.bind(("127.0.0.1", port))
            except OSError:
                continue
            return port
    raise RuntimeError(f"No free Workbench port found between {first} and {last}")


def main() -> None:
    app = Path(__file__).with_name("app.py")
    port = available_port()
    command = [
        sys.executable,
        "-m",
        "streamlit",
        "run",
        str(app),
        "--server.address",
        "127.0.0.1",
        "--server.port",
        str(port),
        "--browser.gatherUsageStats",
        "false",
    ]
    raise SystemExit(subprocess.call(command))


if __name__ == "__main__":
    main()
