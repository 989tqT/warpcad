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

## Phase 3 — Solar-System Multi-Body Gravity & Ephemeris Provenance (Completed)

Completed across vertical slices 3A–3C and verified at commit `9ff605b` with 5/5 remote CI checks passing (16/16 `CTest` targets across GCC, Clang, MSVC, Sanitizers; `docs-check` passing). Normative spec: [PHASE3-SPEC.md](PHASE3-SPEC.md).

Completed deliverables:
- Phase 3A (`6b341dd`): split-epoch time-scale conversions (`UTC` / `TAI` / `TT` / `TDB`) with overflow guards, full 1972–2017 IERS Bulletin C72 leap-second table (`23:59:60` preserved distinctly), JPL DE440 body catalog with separate GM/radius provenance (preserving legacy Phase 1 Earth GM), `EphemerisProvenance` (`native_time_scale`), and offline static/Kepler providers enforcing canonical `TdbEpoch`.
- Phase 3B (`e52bcbf`): direct barycentric multi-body gravity, unit-scaled exponent-balanced Battin `f(q)` third-body perturbation (`std::frexp`/`std::ldexp` + nonzero-`r_sc` zero-bracket guard), specific potential helper, `NumericalError` classification for non-finite body states, and deterministic per-body impact selection.
- Phase 3C (`9ff605b`): independent `PrescribedMultiBodyRunner` (`F_I` frame shift + central-body inertial acceleration restoration, static vs dynamic conservation tags, moving-provider guard) and `ClosedNBodyRunner` (sorted deterministic body ordering, pairwise Newton 3rd law, `run_rk4` / `run_rk45`, simultaneous `P`/`L`/`E` conservation, canonical collision pair IDs), with consistent failure-snapshot `epoch_tdb`, `derived_telemetry_valid`, and non-recursive derived-telemetry recomputation.
- Verified Vectors 3A–3F locally and in remote CI (16/16 `CTest`). GUI, 3D viewport, and Open CASCADE remain deferred.

## Phase 4 — Variable-Mass Rotational Control-Volume & Perturbations (Completed)

Completed across vertical slices 4A–4D and verified at commit `d11d479` with 5/5 remote CI checks passing (20/20 `CTest` targets across GCC, Clang, MSVC, Sanitizers; `docs-check` passing). Normative spec: [PHASE4-SPEC.md](PHASE4-SPEC.md).

Completed deliverables:
- Phase 4A (`0fa79e4`): open-system variable-mass rotational control-volume dynamics (`physics/dynamics/control_volume_rotational.hpp`), finite-area circular exit tensor `J_nozzle` (with explicit `PointExitApprox` mode when `exit_radius_m == 0`), body-frame `i_dot_cm_b`, positive outflow convention, optional stored wheel momentum, fail-closed `exit_axis_in_s` default + `from_thruster_direction()`, and `analytical_jet_damping` (Vector 4A + independent bus+wheel angular-momentum residual).
- Phase 4B (`1cfc714`): extended `ActuatedRigidBodyState` (`13 + N_tanks + N_wheels`), separated motor torque & `[h_min, h_max]` momentum-limit reaction wheels (`physics/actuators/reaction_wheel.hpp`), canonical shortest-arc PD quaternion controller with 180° tie-break and `DesiredRateFrame`, axis-directional RCS torque allocator with finite-checked `std::hypot` overflow guards, and `analytical_actuators_6dof` (Vectors 4B–4C).
- Phase 4C (`4ec82c5`): barycentric co-rotating exponential atmospheric drag with hard vacuum cutoff, cannonball SRP (IAU 2015 `S_0 = 1361 W/m²`, `cylindrical_umbra`), exponent-balanced `frexp`/`ldexp` gravity-gradient torque with exact isotropic-inertia short-circuit after validation/impact/normalization, and `analytical_perturbations` (Vectors 4D–4F).
- Phase 4D (`d11d479`): coupled `Actuated6DofRunner` (`simulation/actuated_6dof_runner.hpp`) orchestrating Phase 1–4C APIs, analytical `compute_assembly_inertia_rate_cm_b()` (`FixedCentroidLumped` and `AxialSettled`), bounded RK45 event splitting with sub-ULP depletion/saturation snapping, §5 conservation tagging (`DiagnosticOnly` vs `ConservedCheck`), scale-normalized warm-started KKT-aware BVLS `allocate_reaction_wheel_torque()` with `rwa_residual_torque_b_n_m` / `rwa_allocation_saturated` telemetry, and `numerical_phase4_coupled` (including 3-wheel counterexample, skewed bound-release, and KKT assertions).

Known limitations & deferred items:
- `rotational_kinetic_energy_j` and `total_mechanical_energy_j` reflect bus inertia only (reaction-wheel rotor spin KE excluded because `ReactionWheelSpec` carries no rotor inertia parameter).
- `quasi_steady_no_internal_swirl` rotational model, `cylindrical_umbra` SRP shading, and axis-directional RCS heuristic v0.1 remain scoped as documented.
- GUI stability/telemetry strip charts and multi-run comparison UI remain deferred until the desktop UI milestone.
- Long-term BVLS hardening backlog: nearly dependent wheel axes, extreme motor-bound ratios, KKT tolerance behavior near active-bound transitions, and wheel-permutation determinism tests.

## Phase 5 — Engineering Expansion (Level 3 — Specification Draft v0.1)

Draft normative spec for thermal & EPS core: [PHASE5-SPEC.md](PHASE5-SPEC.md) (no Phase 5 code implemented yet; Phase 0–4 APIs frozen at `315a772`).

Planned slices (independent specs and CI gates):
- Phase 5A: lumped-node thermal balance (`physics/thermal/`, `simulation/thermal_runner.hpp`).
- Phase 5B: electrical power subsystem / EPS budget (`physics/power/`, `simulation/eps_runner.hpp`) with explicit First-Law residual and shunt/load-shed event splitting.
- Phase 5C: thin read-only coupled orchestrator (`simulation/system_budget_runner.hpp`) consuming frozen Phase 4D snapshots without mutating Phase 0–4 internals.
- Deferred separate specs: sandboxed scripting interface (independent threat model), external FEA/CFD export adapters, bidirectional thermal↔EPS derating, and desktop UI / OCCT.
