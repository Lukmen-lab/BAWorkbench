# Windows build and installation

Use Windows 10/11 x64 with a supported browser, Python 3.11, and the runtime packages in pyproject.toml. Source development can use setup_env.bat followed by run_workbench.bat. This launches the current Python distribution through conda or mamba.

For a wheel build from an existing build environment, install setuptools 77 or later and wheel. From the repository root run the following. Use a short working path on Windows if the interpreter or build tools hit legacy path-length limits.

    python -m pip wheel . --no-deps --wheel-dir dist
    python -m pip install .\dist\baworkbench-0.2.0.dev0-py3-none-any.whl
    baworkbench

For a Windows offline install, prepare the pip wheels or an equivalent conda environment on a connected machine with the same Python ABI and architecture. Use release/requirements-win-py311.lock as the observed version inventory. Verify the actual artifacts and their notices before redistributing an offline dependency archive. The Workbench itself can be installed with --no-index --no-deps once its dependencies are available.

To regenerate the dependency inventory and SBOM, use Python 3.11 with runtime, pytest and build dependencies installed and run python tools/dependency_inventory.py. A standalone .exe or installer build and full native binary redistribution audit are outside this preview.
