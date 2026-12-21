# CFDToolkit architecture (refactored)

## Scheme

- `Scheme::evaluate(Step&)` performs exactly one numerical update; caller owns time advancement and ghost-cell preparation.
- `Scheme::solve(Mesh&, SimulationState&, SolveParameters)` performs the integration loop, CFL time-step selection, and output callbacks; returns number of steps.
- `SolveParameters` includes start/end time, min/max step, CFL, OpenMP mode/thread count, optional `Output*`, and requested output times.
- `GodunovScheme`, `GodunovKolganScheme`, `GodunovKolganRodionovScheme`, and `CrossScheme` have separate public headers and implementation files.
- Euler schemes share a private implementation file `EulerSchemeInternal.cpp`.
- `CrossScheme` uses `Mesh` for node coordinates and the single `SimulationState` for velocity, mass, and internal energy.

## Other modules

- `Mesh` / `RegularMesh`: mesh geometry.
- `Physics`: gas physics and single `SimulationState` with `IndexedArray` logical indexing.
- `Boundary`: abstract interface with `OutflowBoundary`, `PeriodicBoundary`, `ReflectBoundary`.
- `Riemann`: exact and HLL Riemann solvers.
- `Initial`: initial data.
- `Parallel`: existing serial/OpenMP helper.
- `IO` / `Filesystem`: output and configuration.
- `CFDToolkit`: composition and boundary application.
- There is no `time` module.

## Current limitations

- `evaluate` assumes ghost cells are prepared by the caller. The CFDToolkit facade does this for Euler schemes.
- Time integration of Euler schemes is currently forward Euler; the previous SSPRK2 option is not yet implemented in the new scheme classes.
- Parallel mode currently sets OpenMP runtime threads when enabled; Euler face loops have not yet been parallelized in this refactor.
- The old detailed verification and VNR tests need porting to the new API. The new smoke and architecture tests do not replace full numerical regression validation.
- The existing IO/CFDToolkit wrappers retain some legacy configuration fields and old state helper methods for compatibility.


## Unified computation API (December 2026)

`ComputationTask` groups references to `Mesh` and `SimulationState` with owned `SolveParameters`.
The sole public full-run entry point is `Scheme::solve(ComputationTask&)`.
`Scheme::evaluate(Step&)` advances one step without modifying `state.time`; the caller owns time advancement.
`SolveParameters::startTime` explicitly resets the state clock at the start of `solve`.
`Riemann` is abstract, with `ExactRiemann` and `HLLRiemann`; sampling is private to the reference-profile module.
`Time` is no longer a build module.

Outstanding: the application retains a boundary-decorating adapter for Euler schemes,
while CrossScheme handles boundary velocities internally. The output/reference layer
remains coupled to the original uniform-grid validation format.
