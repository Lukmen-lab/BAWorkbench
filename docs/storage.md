# Local storage, backups, and restoration

## Settings

The default storage root is %LOCALAPPDATA%\BAWorkbench on Windows. On other platforms the app uses $XDG_DATA_HOME/BAWorkbench or ~/.local/share/BAWorkbench. Set BAWORKBENCH_HOME to override it, for example to test with a separate profile.

The version 1 settings.json stores workspace, output, inspection, import, Boltz, cache, library and template paths, 2D and 3D preferences, and configurable panel dimensions. Settings are saved when a widget commits a change and when the app's Terminate Workbench button is used. Relative paths resolve against the configured project directory, or the launch directory by default. Existing external paths are preserved if unavailable. Workbench settings do not control the browser's window position or screen dimensions.

Settings writes use a flushed sibling temporary file and atomic replacement. When settings are malformed, the app uses defaults and reports the file. Save operations remain paused until a user explicitly resets the preferences or repairs the file and restarts. **Reset preferences** retains the library location and data.

## Molecular library and history

The default user library is molecules.sqlite3. Set **User library database** in Settings to work with another file. The predefined molecules are resource records and are read-only. A copy can be made as a new user entry. The active library is independent of app installations and settings resets.

SQLite schema version 1 uses a molecule_revisions table keyed by molecule ID and revision number. Updating creates a new revision. Confirmed deletion creates a tombstone. The current list returns the newest active revisions. Transactions acquire a write lock, verify the expected prior version, and commit before the UI reports success. Concurrent local application instances serialize through SQLite. Network file systems must provide SQLite-compatible locking. A local disk is preferable for concurrent writers.

Each record includes original input and format, canonical isomeric identity, mapped isomeric serialization, an ID-bearing V3000 block with coordinates, conventional labels where known, prior and removed atom IDs, stereo diagnostics, description, provenance, and UTC creation/update timestamps. The mapped serialization is chemistry state, and the connection table supplies drawing coordinates. Imported atom maps may provide explicit correspondence for edits. When an unannotated edit has multiple graph correspondences, new IDs are allocated; removed IDs are recorded and never reused within the revision history.

### Backup and restore

1. In **Add new core/modifier**, open **Library backup and import**.
2. Enter a new database filename and select **Create library backup**. The app publishes the complete SQLite snapshot without overwriting an existing file. The target filesystem must support hard links.
3. To restore a copy, point **User library database** at a new database location in Settings. Enter the backup path and select **Import library revisions**.
4. Import validates the source schema, integrity and molecular records. It merges immutable revisions transactionally, skips identical revisions, and rolls back a conflicting revision.

Copy settings.json separately if you want to restore app preferences. Generated candidate directories and any curation_state.tsv reside outside the library. Back them up independently. The selected-generation JSON and sidecar contain complete snapshots so later library updates or deletion do not alter the run's provenance.

### Schema evolution

Version 1 initializes a new database. An unrecognized table layout or future version is rejected without rewriting it. No prior released user-library database schema exists. For a future migration, add a specific version-to-version transaction, take a SQLite backup first, validate every migrated stereochemical identity and atom map, update the schema version only after successful validation, and test recovery with a representative database from each supported source version.

### Future editor integration

A browser adapter should provide load, changed-structure, connection-table, isomeric SMILES, and error events. Prefer an ID-bearing MOL block for editing. Convert the editor payload to an RDKit molecule, then use the same prepare_molecule registration path. Check its canonical isomeric identity against any accompanying SMILES and compare the connection table with the input when the user made no edit. Render the validated result before registration. The current MOL block input is a local way to exercise this boundary.
