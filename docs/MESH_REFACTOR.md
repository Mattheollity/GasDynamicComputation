# Mesh refactor (2026-12-17)

- Each C++ module keeps `include/`, `src/`, and `CMakeLists.txt` with no `cfd/<module>` nesting. Empty placeholder `tests/` folders were removed.
- `Mesh` owns node coordinates for a potentially moving 1D grid; `RegularMesh final : Mesh` stores only `left_` and `step_`, leaving inherited `nodes_` empty.
- Geometry uses signed logical indices: physical cells `0..N-1`, left ghosts `-g..-1`, right ghosts `N..N+g-1`; faces `-g..N+g`.
- `move` is virtual; `RegularMesh::move` rejects movement. Mesh constructor checks strictly increasing nodes.
- For compatibility with existing Euler solvers, `Mesh::first`, `end`, `total` and scalar `dx()` remain available. Existing Euler `SimulationState` still stores data in zero-based vectors including ghost cells and uses shifted storage indices. Its complete transition to logical `operator[]` is a separate change.
- The VNR implementation still uses `CrossState::positions` as the authoritative moving coordinates; the new `Mesh` movable representation is not yet wired into the VNR stepper. This is an outstanding integration task.
- `Mesh::dx()` on a nonuniform mesh is a compatibility helper returning width of physical cell zero; variable-cell algorithms must use `dx(i)`.
