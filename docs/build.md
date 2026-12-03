# Windows build and installation

Use Windows 10/11 x64 with a supported browser, Python 3.11, and the runtime packages in pyproject.toml. From the BAWorkbench repository directory, run setup_env.bat once and then run_workbench.bat. The launcher locates the existing environment and starts the checkout that contains the launcher. Run it from PowerShell to keep startup messages visible.

For a wheel build from an existing build environment, install setuptools 77 or later and wheel. From the repository root run the following. Use a short working path on Windows if the interpreter or build tools hit legacy path-length limits.

    python -m pip wheel . --no-deps --wheel-dir dist
    python -m pip install .\dist\baworkbench-0.2.2-py3-none-any.whl
    baworkbench

For a Windows offline install, prepare the pip wheels or an equivalent conda environment on a connected machine with the same Python ABI and architecture. Use release/requirements-win-py311.lock as the observed version inventory. Verify the actual artifacts and their notices before redistributing an offline dependency archive. The Workbench itself can be installed with --no-index --no-deps once its dependencies are available.

To regenerate the dependency inventory and SBOM, use Python 3.11 with runtime, pytest and build dependencies installed and run python tools/dependency_inventory.py. A standalone .exe or installer build and full native binary redistribution audit are outside this preview.

## Optional molecular editors

Download an editor separately if you want to draw a molecule. [Ketcher Standalone](https://github.com/epam/ketcher/releases/tag/v3.21.0) and [JSME](https://jsme-editor.github.io/) can export MOL files. See the [README for local setup and import steps](../README.md#import-a-molecule-from-an-external-editor). The Workbench installer does not include either editor.
