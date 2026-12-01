"""Main-thread helper for native operating-system path dialogs."""

from __future__ import annotations

import json
import sys
from pathlib import Path


def _start_folder(path: Path) -> Path:
    for candidate in (path, *path.parents):
        try:
            if candidate.is_dir():
                return candidate
        except OSError:
            continue
    return Path.cwd()


def _file_types(suffixes) -> list[tuple[str, str]]:
    if not suffixes:
        return [("All files", "*.*")]
    patterns = " ".join(f"*{suffix}" for suffix in suffixes)
    return [("Supported files", patterns), ("All files", "*.*")]


def select_path(label, initial, base, *, directory=True, allow_new=True, suffixes=()):
    """Show the native chooser on this process's main thread."""
    import tkinter as tk
    from tkinter import filedialog

    path = Path(initial).expanduser() if initial else Path(base)
    if not path.is_absolute():
        path = Path(base) / path
    folder = _start_folder(path if directory or not path.suffix else path.parent)
    root = tk.Tk()
    root.withdraw()
    try:
        root.attributes("-topmost", True)
        root.update()
        options = {"parent": root, "title": label, "initialdir": str(folder)}
        if directory:
            selected = filedialog.askdirectory(mustexist=not allow_new, **options)
        else:
            options["filetypes"] = _file_types(suffixes)
            if initial and path.name:
                options["initialfile"] = path.name
            picker = filedialog.asksaveasfilename if allow_new else filedialog.askopenfilename
            selected = picker(**options)
    finally:
        root.destroy()
    return str(Path(selected)) if selected else None


def main() -> None:
    try:
        options = json.loads(sys.argv[1])
        selected = select_path(**options)
    except Exception as exc:
        print(str(exc), file=sys.stderr)
        raise SystemExit(1) from exc
    print(json.dumps(selected))


if __name__ == "__main__":
    main()
