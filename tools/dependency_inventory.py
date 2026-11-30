"""Generate an installed-environment Python dependency inventory and CycloneDX SBOM.

Run from the repository root on Python 3.11+ with development tools installed.
Native binaries and vendored browser assets require their own artifact audit.
"""

from __future__ import annotations

import importlib.metadata as metadata
import json
from pathlib import Path
import platform
import sqlite3
import tomllib

from packaging.markers import default_environment
from packaging.requirements import Requirement
from packaging.utils import canonicalize_name


ROOT = Path(__file__).resolve().parents[1]

LICENSE_OVERRIDES = {
    "rdkit": ("BSD-3-Clause", "https://github.com/rdkit/rdkit"),
    "pandas": ("BSD-3-Clause", "https://github.com/pandas-dev/pandas"),
    "py3dmol": ("MIT", "https://github.com/3dmol/3Dmol.js"),
    "openpyxl": ("MIT", "https://foss.heptapod.net/openpyxl/openpyxl"),
    "pyyaml": ("MIT", "https://github.com/yaml/pyyaml"),
    "pytz": ("MIT", "https://github.com/stub42/pytz"),
    "six": ("MIT", "https://github.com/benjaminp/six"),
    "python-dateutil": ("Apache-2.0 OR BSD-3-Clause", "https://github.com/dateutil/dateutil"),
    "et-xmlfile": ("MIT", "https://foss.heptapod.net/openpyxl/et_xmlfile"),
    "colorama": ("BSD-3-Clause", "https://github.com/tartley/colorama"),
}


def dependency_closure(requirements):
    found, edges = {}, {}
    pending = [(None, Requirement(item), "") for item in requirements]
    seen = set()
    active = default_environment()
    while pending:
        parent, requirement, extra = pending.pop()
        if requirement.marker and not requirement.marker.evaluate({**active, "extra": extra}):
            continue
        name = canonicalize_name(requirement.name)
        distribution = metadata.distribution(name)
        if requirement.specifier and distribution.version not in requirement.specifier:
            raise ValueError(f"{name} {distribution.version} does not satisfy {requirement.specifier}")
        found[name] = distribution
        if parent:
            edges.setdefault(parent, set()).add(name)
        extras = tuple(sorted(requirement.extras))
        if (name, extras) in seen:
            continue
        seen.add((name, extras))
        for item in distribution.requires or ():
            pending.extend((name, Requirement(item), flag) for flag in ("", *extras))
    return found, edges


def inventory_entry(name, dist, scopes):
    meta = dist.metadata
    labels = meta.get_all("Classifier", [])
    classifiers = [value.rsplit(" :: ", 1)[-1] for value in labels if value.startswith("License ::")]
    old_license = meta.get("License", "").strip()
    license_text = meta.get("License-Expression") or (old_license if len(old_license) <= 100 else None)
    urls = {}
    for item in meta.get_all("Project-URL", []):
        if "," in item:
            label, url = item.split(",", 1)
            urls[label.strip().lower()] = url.strip()
    source = next((urls[key] for key in ("repository", "source code", "source", "github", "code") if key in urls), "")
    if not source:
        source = next((url for url in [meta.get("Home-page", ""), *urls.values()]
                       if url.startswith(("https://github.com/", "https://gitlab.com/", "https://foss.heptapod.net/"))), "")
    override_license, override_source = LICENSE_OVERRIDES.get(name, ("", ""))
    license_files = sorted(str(item) for item in (dist.files or ())
                           if ".dist-info/" in str(item) and any(word in item.name.upper() for word in ("LICENSE", "LICENCE", "COPYING", "NOTICE")))
    return {
        "name": name, "version": dist.version, "scope": ", ".join(scopes),
        "declared_license": meta.get("License-Expression") or override_license or license_text or ", ".join(classifiers) or "NOASSERTION",
        "source": source or override_source or f"https://pypi.org/project/{name}/{dist.version}/",
        "wheel_license_files": license_files,
        "distribution": "Installed separately. Not embedded in the BAWorkbench wheel.",
    }


def main():
    config = tomllib.loads((ROOT / "pyproject.toml").read_text(encoding="utf-8"))
    project = config["project"]
    runtime, runtime_edges = dependency_closure(project["dependencies"])
    test, test_edges = dependency_closure(project["optional-dependencies"]["test"])
    build, build_edges = dependency_closure([*config["build-system"]["requires"], "wheel", "pip"])
    entries = [
        inventory_entry(name, runtime.get(name) or test.get(name) or build[name],
                        [scope for scope, packages in (("runtime", runtime), ("test", test), ("build", build)) if name in packages])
        for name in sorted(runtime.keys() | test.keys() | build.keys())
    ]
    release = ROOT / "release"
    release.mkdir(exist_ok=True)
    platform_info = {"python": platform.python_version(), "platform": platform.system(),
                     "architecture": platform.machine(), "sqlite": sqlite3.sqlite_version}
    (release / "dependency-inventory.json").write_text(
        json.dumps({"environment": platform_info, "dependencies": entries}, indent=2) + "\n", encoding="utf-8",
    )
    (release / "requirements-win-py311.lock").write_text(
        "# Observed Windows CPython 3.11 runtime dependencies. See LICENSE_AUDIT.md.\n"
        + "".join(f"{name}=={runtime[name].version}\n" for name in sorted(runtime)), encoding="utf-8",
    )

    def ref(entry):
        return f"pkg:pypi/{entry['name']}@{entry['version']}"

    refs = {entry["name"]: ref(entry) for entry in entries}
    root = f"pkg:pypi/{project['name']}@{project['version']}"
    components = [
        {"type": "library", "name": entry["name"], "version": entry["version"],
         "bom-ref": ref(entry), "purl": ref(entry),
         "scope": "required" if "runtime" in entry["scope"] else "optional",
         "licenses": [{"license": {"name": entry["declared_license"]}}],
         "externalReferences": [{"type": "website", "url": entry["source"]}],
         "properties": [{"name": "baworkbench:scope", "value": entry["scope"]}]}
        for entry in entries
    ]
    dependencies = {
        "pkg:generic/cpython@" + platform_info["python"]: [],
        "pkg:generic/sqlite@" + platform_info["sqlite"]: [],
        "pkg:npm/3dmol@2.5.5": [],
    }
    for reference, name, version, license_name, source, scope in (
        (list(dependencies)[0], "CPython", platform_info["python"], "PSF-2.0", "https://github.com/python/cpython", "externally installed interpreter"),
        (list(dependencies)[1], "SQLite", platform_info["sqlite"], "Public domain", "https://sqlite.org/src", "interpreter-provided SQLite"),
        (list(dependencies)[2], "3Dmol.js", "2.5.5", "BSD-3-Clause", "https://github.com/3dmol/3Dmol.js", "optional remotely fetched viewer"),
    ):
        components.append({"type": "library", "bom-ref": reference, "purl": reference, "name": name,
                           "version": version, "licenses": [{"license": {"name": license_name}}],
                           "externalReferences": [{"type": "vcs", "url": source}],
                           "properties": [{"name": "baworkbench:scope", "value": scope}]})
    root_names = {canonicalize_name(Requirement(spec).name) for spec in project["dependencies"]}
    dependencies[root] = sorted(refs[name] for name in root_names) + list(dependencies)
    for name, reference in refs.items():
        children = runtime_edges.get(name, set()) | test_edges.get(name, set()) | build_edges.get(name, set())
        dependencies[reference] = sorted(refs[child] for child in children)
    sbom = {"$schema": "http://cyclonedx.org/schema/bom-1.6.schema.json", "bomFormat": "CycloneDX",
            "specVersion": "1.6", "version": 1,
            "metadata": {"component": {"type": "application", "name": project["name"],
                                       "version": project["version"], "bom-ref": root, "purl": root}},
            "components": components,
            "dependencies": [{"ref": key, "dependsOn": values} for key, values in dependencies.items()]}
    (release / "baworkbench.cdx.json").write_text(json.dumps(sbom, indent=2) + "\n", encoding="utf-8")


if __name__ == "__main__":
    main()
