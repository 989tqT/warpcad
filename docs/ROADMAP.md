# Roadmap

Each phase ends with verifiable exit criteria. No phase starts until the preceding phase's mandatory checks pass.

## Phase 0 — Technical Foundation (Completed)

Closed at commit `3a4be27` with 5/5 remote CI checks passing (`windows-msvc`, `linux-gcc`, `linux-clang`, `linux-sanitizers`, `docs-check`). License intentionally unset pending distribution decision.

Deliverables (completed):
- Normative [PHYSICS-CONVENTIONS.md](PHYSICS-CONVENTIONS.md) ratified.
- `core` module: SI unit types, scalar-first quaternion math (`q_BI`), coordinate frames (`F_I`, `F_S`, `F_CM`, `F_L`), scale-normalized `Mat3` Jacobi solver, bounded RFC 8259/UTF-8 JSON parser, JSON Schema Draft 2020-12 + hardened fail-closed project validator with cycle detection and Windows ADS/junction tests.
- Cross-platform CMake/CTest + GitHub Actions matrix.

## Phase 1 — Core Space Simulation (Level 1 — Completed)

Frozen at commit `2ac8069` with 5/5 remote CI checks passing (8/8 `CTest` targets across GCC, MSVC, Sanitizers; Clang + `docs-check` passing). Normative spec: [PHASE1-SPEC.md](PHASE1-SPEC.md).

Completed deliverables:
- Headless physics kernel: `State7`, point-mass 3-DOF translation, two-body gravity, single throttleable engine, exact flameout/event clipping.
- RK4 and adaptive Dormand-Prince RK45 integrators with bounded sub-stepping.
- Classical orbital elements converter (`is_circular`, `is_equatorial`, `is_elliptical`, `is_parabolic`) and deterministic `SimulationRunner`.
- Analytical verification tests (`inertial_coast`, `kepler_orbit`, `orbital_elements`, `tsiolkovsky`, `integrator_convergence`).
- Minor API backlog item: add sensible upper-bound check on `state_to_elements(..., tol)` before exposing externally.

## Phase 2 — Spacecraft Assembly & 6-DOF Dynamics (Completed)

Completed across vertical slices 2A–2D and closed at commit `6ae82a9` with 5/5 remote CI checks passing (13/13 `CTest` targets across GCC, Clang, MSVC, Sanitizers; `docs-check` passing). Normative spec: [PHASE2-SPEC.md](PHASE2-SPEC.md).

Completed deliverables:
- `cad/assembly` model connecting components, `fixed_centroid_lumped` / `axial_settled` tank models, thruster mounts (authoritative thrust/Isp/tank link), and live `MassProperties` + analytical moving-CoM derivative.
- Coupled 6-DOF `AugmentedState` (`13 + N_tanks`), separated `constant_inertia` and `quasi_static_inertia` modes, independent/simultaneous per-tank depletion splitting (bounded `1 - 1e-13` pre-depletion backoff), and structural datum reconstruction.
- Verified Vectors A–F plus `enforce_non_negative_tanks` RK45 trial-stage validation.

## Phase 3 — Solar-System Multi-Body Gravity & Ephemeris Provenance (Planning Active)

Normative spec: [PHASE3-SPEC.md](PHASE3-SPEC.md).

Deliverables:
- Time-scale conversions (`UTC` / `TAI` / `TT` / `TDB`) with versioned leap-second table.
- Celestial body library (`Sun`, `Earth`, `Moon`, `Mars`, `Jupiter`, `Custom Body`) with verified JPL DE440 `GM` constants and `EphemerisProvenance`.
- Multi-body gravity (direct barycentric + cancellation-free Battin `f(q)` third-body form) with per-body impact reporting.
- Analytical & cross-validated tests (Vectors 3A–3F).
- GUI, 3D viewport, and Open CASCADE remain deferred.

## Phase 4 — Variable-Mass Rotational Control-Volume & Perturbations (Level 2 Complete)

Deliverables:
- Complete open-system variable-mass rotational control-volume dynamics ($\dot{\mathbf{I}}_{\mathrm{cm}}\vec\omega_B$ + ejected-mass angular-momentum flux / jet-damping terms), replacing Phase 2's `quasi_static_inertia` approximation.
- RCS groups, reaction wheels, basic attitude controller.
- Atmospheric drag (optional LEO model), SRP with shadow check, gravity-gradient torque.
- Stability and telemetry strip charts + multi-run comparison.

Exit checks:
- Variable-mass rotational angular-momentum balance matches control-volume reference within tolerance.
- Off-axis thrust matches $\mathbf{I}\dot{\vec\omega} = \vec r \times \vec F$ in constant-inertia mode.
- Angular momentum conserved in torque-free rigid-body tumble (within tolerance).
- Atmospheric drag vanishes identically outside atmosphere bounds / in vacuum mode.

## Phase 5 — Engineering Expansion (Level 3)

Deliverables (scoped separately after Phase 4):
- Lumped-node thermal balance model.
- Electrical power generation/storage/load budget.
- Sandboxed scripting interface with resource limits.
- Optional external coupling for FEA/CFD exports (not built-in CFD/FEA initially).
