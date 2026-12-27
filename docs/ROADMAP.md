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

## Phase 2 — Spacecraft Assembly & 6-DOF Dynamics (Planning Active)

Normative spec: [PHASE2-SPEC.md](PHASE2-SPEC.md).

Deliverables:
- `cad/assembly` model connecting validated project components, `fixed_centroid_lumped` / `axial_settled` tank fill models, and body-mounted thrusters to live `MassProperties`.
- Coupled 6-DOF rigid-body dynamics (`State14`, scalar-first `q_BI`, Euler's equations in `F_CM`, thruster lever-arm torques) keeping Phase 1 3-DOF interface intact.
- Analytical rigid-body tests (axisymmetric precession, off-axis torque, tank CoM/inertia shift, coupled orbital tumble conservation).
- GUI, 3D viewport, and Open CASCADE B-Rep remain deferred until headless assembly + 6-DOF pass verification.

## Phase 3 — Solar System Environment

Deliverables:
- Celestial body library: `Sun`, `Earth`, `Moon`, `Mars`, `Jupiter`, `Custom Body`.
- Local reference frame switching and multi-body gravity summation.
- Realistic (epoch ephemeris) and Custom modes.

Exit checks:
- Multi-body trajectory test matches published reference (e.g., GMAT or analytical benchmark).
- Camera-relative rendering shows zero precision jitter at Earth-Sun (`1 AU`) and Jupiter (`5.2 AU`) scales.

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
