# Physics and Boundary refactor

Implemented:
- `BoundaryType` enum (`Outflow`, `Periodic`, `Reflect`) and enum-based constructor.
- String constructor retained only for existing configuration/CLI compatibility.
- Removed `flip` and the unused `Mesh` argument from the private boundary value helper by eliminating the helper.
- Added `IndexedArray::operator[](int)` for logical indexing, with checked bounds.
- Added unified `SimulationState` arrays for Eulerian and Lagrangian variables, with a constructor selecting allocated arrays.
- Removed arithmetic operator overloads for `Conservative` and expanded their uses in Time, Riemann, Initial and Schemes.

Still pending:
- Existing Eulerian algorithms use storage-index `get`/`set` and the legacy constructor; they have not been migrated to logical indexing.
- `CrossState` and `CrossSpatial` are still present as compatibility structures for the existing VNR pipeline; migrating it to the unified state and mesh-owned positions requires changes to CrossScheme, CrossTime, IO and CFDToolkit.
- Boundary currently applies only to conservative Eulerian fields, not Lagrangian nodal velocities and cell fields.
