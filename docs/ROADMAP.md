# Roadmap

Each phase ends with verifiable exit criteria. No phase starts until the preceding phase's mandatory checks pass.

## Phase 0 — Technical Foundation (Completed)

Closed at commit `3a4be27` with 5/5 remote CI checks passing (`windows-msvc`, `linux-gcc`, `linux-clang`, `linux-sanitizers`, `docs-check`). License intentionally unset pending distribution decision.

Deliverables (completed):
- Normative [PHYSICS-CONVENTIONS.md](PHYSICS-CONVENTIONS.md) ratified.
- `core` module: SI unit types, scalar-first quaternion math (`q_BI`), coordinate frames (`F_I`, `F_S`, `F_CM`, `F_L`), scale-normalized `Mat3` Jacobi solver, bounded RFC 8259/UTF-8 JSON parser, JSON Schema Draft 2020-12 + hardened fail-closed project validator with cycle detection and Windows ADS/junction tests.
- Cross-platform CMake/CTest + GitHub Actions matrix.

## Phase 1 — Core Space Simulation (Level 1 — Active)

Normative spec: [PHASE1-SPEC.md](PHASE1-SPEC.md).

Deliverables:
- Headless physics kernel: point-mass 3-DOF translation, two-body gravity, single throttleable engine, exact flameout clipping.
- RK4 and adaptive Dormand-Prince RK45 integrators with bounded sub-stepping.
- Classical orbital elements converter and deterministic `SimulationRunner` producing read-only snapshots.
- Analytical verification tests (`inertial_coast`, `kepler_orbit`, `orbital_elements`, `tsiolkovsky`, `integrator_convergence`).
- Optional visualization/telemetry UI deferred until headless solver passes all analytical checks.

Exit checks:
- Zero-force coast test passes.
- Two-body circular and eccentric Kepler orbit checks pass.
- Engine cutoff produces zero thrust and zero artificial drag.
- Tsiolkovsky delta-v matches analytical value within solver tolerance.
- Integrator convergence order check passes.

## Phase 2 — Spacecraft CAD

Deliverables:
- Hierarchical assembly tree (Structure, Propulsion, Power, Navigation, Thermal, Payload).
- Component editor, material library, parametric shapes (and OCCT B-Rep integration if selected).
- Live mass, CoM, and $3 \times 3$ inertia tensor recomputation.
- Display modes: Solid, Wireframe, X-Ray, Section View.
- Multi-tank propellant routing.

Exit checks:
- Moving components updates CoM and inertia strictly per parallel-axis theorem.
- Analytical solid inertia tests (box, cylinder, hollow tube, sphere) match expected tensors.
- Propellant drain updates total mass, CoM, and inertia in real time.

## Phase 3 — Solar System Environment

Deliverables:
- Celestial body library: `Sun`, `Earth`, `Moon`, `Mars`, `Jupiter`, `Custom Body`.
- Local reference frame switching and multi-body gravity summation.
- Realistic (epoch ephemeris) and Custom modes.

Exit checks:
- Multi-body trajectory test matches published reference (e.g., GMAT or analytical benchmark).
- Camera-relative rendering shows zero precision jitter at Earth-Sun (`1 AU`) and Jupiter (`5.2 AU`) scales.

## Phase 4 — Advanced Dynamics (Level 2)

Deliverables:
- Full 6-DOF rigid-body dynamics with quaternions and inertia tensor.
- Off-axis thruster torque, RCS groups, reaction wheels, basic attitude controller.
- Atmospheric drag (optional LEO model), SRP with shadow check, gravity-gradient torque.
- Stability and telemetry strip charts + multi-run comparison.

Exit checks:
- Off-axis thrust matches $\mathbf{I}\dot{\vec\omega} = \vec r \times \vec F$.
- Angular momentum conserved in torque-free rigid-body tumble (within tolerance).
- Atmospheric drag vanishes identically outside atmosphere bounds / in vacuum mode.

## Phase 5 — Engineering Expansion (Level 3)

Deliverables (scoped separately after Phase 4):
- Lumped-node thermal balance model.
- Electrical power generation/storage/load budget.
- Sandboxed scripting interface with resource limits.
- Optional external coupling for FEA/CFD exports (not built-in CFD/FEA initially).
