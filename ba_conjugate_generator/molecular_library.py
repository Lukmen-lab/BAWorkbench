"""Transactional local storage for immutable user-molecule revisions."""

from __future__ import annotations

from contextlib import contextmanager
from dataclasses import replace
import json
import os
from pathlib import Path
import sqlite3
from tempfile import NamedTemporaryFile

from .molecules import MoleculeRecord, now


SCHEMA_VERSION = 1


class MolecularLibrary:
    def __init__(self, path: Path):
        self.path = Path(path)

    @contextmanager
    def _connect(self, *, write=False):
        self.path.parent.mkdir(parents=True, exist_ok=True)
        db = sqlite3.connect(self.path, timeout=5)
        try:
            version = db.execute("PRAGMA user_version").fetchone()[0]
            if version == 0 or write:
                db.execute("BEGIN IMMEDIATE")
                version = db.execute("PRAGMA user_version").fetchone()[0]
            if version == 0:
                if db.execute("SELECT name FROM sqlite_master WHERE type='table'").fetchone():
                    raise ValueError("Unrecognized library schema. Existing tables were preserved.")
                db.execute(
                    "CREATE TABLE molecule_revisions (id TEXT, version INTEGER, category TEXT, identity TEXT, "
                    "deleted INTEGER NOT NULL DEFAULT 0, payload TEXT NOT NULL, PRIMARY KEY (id, version))"
                )
                db.execute("PRAGMA user_version = 1")
            elif version != SCHEMA_VERSION:
                raise ValueError(f"Library schema {version} cannot be opened by this version.")
            if version == 0 and not write:
                db.commit()
            yield db
            db.commit()
        except Exception:
            db.rollback()
            raise
        finally:
            db.close()

    @staticmethod
    def _current(db):
        return db.execute(
            "SELECT r.payload FROM molecule_revisions r JOIN "
            "(SELECT id, MAX(version) AS version FROM molecule_revisions GROUP BY id) latest "
            "USING (id, version) WHERE r.deleted=0 ORDER BY r.category, r.id"
        )

    def list(self) -> tuple[list[MoleculeRecord], list[str]]:
        records, warnings = [], []
        with self._connect() as db:
            for (payload,) in self._current(db):
                try:
                    records.append(MoleculeRecord.from_dict(json.loads(payload)))
                except (ValueError, KeyError, TypeError, AttributeError, RuntimeError) as exc:
                    warnings.append(f"A damaged library record was skipped: {exc}")
        return records, warnings

    def save(self, record: MoleculeRecord, *, allow_duplicate=False) -> None:
        if record.origin != "user" or not record.name.strip():
            raise ValueError("Enter a name for a user-defined molecule.")
        record.mol()
        with self._connect(write=True) as db:
            old = db.execute(
                "SELECT version, deleted FROM molecule_revisions WHERE id=? ORDER BY version DESC LIMIT 1",
                (record.molecule_id,),
            ).fetchone()
            if (old is None and record.version != 1) or (old is not None and (old[1] or old[0] + 1 != record.version)):
                raise ValueError("Library entry has changed. Reload the current revision before saving.")
            if not allow_duplicate:
                duplicate = db.execute(
                    "SELECT id FROM molecule_revisions r JOIN "
                    "(SELECT id, MAX(version) AS version FROM molecule_revisions GROUP BY id) latest "
                    "USING (id, version) WHERE r.deleted=0 AND r.id<>? AND r.category=? AND r.identity=? LIMIT 1",
                    (record.molecule_id, record.category, record.isomeric_smiles),
                ).fetchone()
                if duplicate:
                    raise ValueError(f"Identical stereochemical structure already registered (ID {duplicate[0]}).")
            self._insert(db, record)

    @staticmethod
    def _insert(db, record, deleted=False):
        db.execute(
            "INSERT INTO molecule_revisions VALUES (?, ?, ?, ?, ?, ?)",
            (record.molecule_id, record.version, record.category, record.isomeric_smiles, deleted,
             json.dumps(record.to_dict(), ensure_ascii=False, sort_keys=True)),
        )

    def delete(self, record: MoleculeRecord) -> None:
        with self._connect(write=True) as db:
            latest = db.execute(
                "SELECT version, deleted FROM molecule_revisions WHERE id=? ORDER BY version DESC LIMIT 1",
                (record.molecule_id,),
            ).fetchone()
            if latest != (record.version, 0):
                raise ValueError("Library entry has changed. Reload it before deleting.")
            self._insert(db, replace(record, version=record.version + 1, modified_at=now()), deleted=True)

    def backup(self, output: Path) -> None:
        output = Path(output)
        output.parent.mkdir(parents=True, exist_ok=True)
        with NamedTemporaryFile(dir=output.parent, delete=False) as temp:
            staging = Path(temp.name)
        try:
            target = sqlite3.connect(staging)
            try:
                with self._connect() as db:
                    db.backup(target)
            finally:
                target.close()
            # A hard link publishes the complete file without replacing an existing backup.
            os.link(staging, output)
        finally:
            staging.unlink(missing_ok=True)

    def restore(self, source: Path) -> int:
        source = Path(source)
        if self.path.resolve() == source.resolve():
            raise ValueError("Choose a different database to import.")
        uri = source.resolve().as_uri() + "?mode=ro"
        db = sqlite3.connect(uri, uri=True)
        try:
            if db.execute("PRAGMA integrity_check").fetchone() != ("ok",):
                raise ValueError("Backup database failed its integrity check.")
            if db.execute("PRAGMA user_version").fetchone() != (SCHEMA_VERSION,):
                raise ValueError("Backup uses an unsupported library schema.")
            revisions = [(MoleculeRecord.from_dict(json.loads(payload)), deleted) for payload, deleted in
                         db.execute("SELECT payload, deleted FROM molecule_revisions ORDER BY id, version")]
            if any(record.origin != "user" for record, _ in revisions):
                raise ValueError("Backup contains a non-user record.")
        finally:
            db.close()
        imported = 0
        with self._connect(write=True) as db:
            for record, deleted in revisions:
                current = db.execute(
                    "SELECT payload, deleted FROM molecule_revisions WHERE id=? AND version=?",
                    (record.molecule_id, record.version),
                ).fetchone()
                if current is None:
                    self._insert(db, record, deleted)
                    imported += 1
                elif (MoleculeRecord.from_dict(json.loads(current[0])), current[1]) != (record, deleted):
                    raise ValueError(f"Conflicting revision for {record.name!r}. Import was rolled back.")
        return imported
