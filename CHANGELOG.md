# Changelog

All notable changes to this project will be documented in this file.

The format is based on [Keep a Changelog](https://keepachangelog.com/en/1.1.0/),
and this project adheres to [Semantic Versioning](https://semver.org/spec/v2.0.0.html).

## [Unreleased]

### Added

- Initial repository scaffold (`.editorconfig`, `.gitattributes`, `.gitignore`, `.github/` templates, `docs-check` workflow).
- Product & Technical Specification v0.1 ([docs/SPEC-v0.1.md](docs/SPEC-v0.1.md)).
- Architecture boundary and dependency evaluation document ([docs/ARCHITECTURE.md](docs/ARCHITECTURE.md)).
- Phased roadmap with quantitative exit criteria ([docs/ROADMAP.md](docs/ROADMAP.md)).
- Git, signing, tagging, and release command reference ([docs/GIT_WORKFLOW.md](docs/GIT_WORKFLOW.md)).
- Contribution and security baseline docs ([CONTRIBUTING.md](CONTRIBUTING.md), [SECURITY.md](SECURITY.md)).
- Normative physics and coordinate conventions ([docs/PHYSICS-CONVENTIONS.md](docs/PHYSICS-CONVENTIONS.md)) covering control-volume rocket equation, scalar-first `q_BI` quaternions, `F_I`/`F_S`/`F_CM`/`F_L` frames, tank propellant distribution, ephemeris time scales, and energy conservation tagging.

- Phase 3A time-scale & ephemeris foundation (`core/time/time_scales.hpp`, `environment/celestial_body.hpp`, `environment/ephemeris_provider.hpp`) with midnight-based `SplitEpoch`, full 1972–2017 IERS Bulletin C72 leap-second table (`23:59:60` preserved distinctly), frozen NASA 2-term `TDB - TT`, DE440 presets (preserving legacy Phase 1 Earth GM), `EphemerisProvenance` (`native_time_scale`), offline static/Kepler providers, and `unit_time_and_ephemeris` `CTest` target.
- Phase 3 Solar-System Multi-Body Gravity & Ephemeris Provenance specification v0.2 ([docs/PHASE3-SPEC.md](docs/PHASE3-SPEC.md)) with corrected JPL DE440 Earth GM (`3.98600435507e14`, preserving legacy Phase 1 constant separately), split-epoch time-scale precision, frozen NASA 2-term `TDB - TT` (`0.9856003°`), IERS Bulletin C72 leap-second table (`23:59:60` handling), explicit `native_time_scale` provenance, and separate prescribed vs closed mutual N-body interfaces.
- Phase 2D variable-mass `quasi_static_inertia` 6-DOF slice: authoritative `max_thrust_vac_n` / `isp_vac_s` on `ResolvedThruster`, analytical moving-CoM derivative `evaluate_com_velocity_in_s()`, `evaluate_variable_mass_thrusters()`, `enforce_non_negative_tanks` RK45 trial-stage guard, independent & simultaneous per-tank depletion splitting in `RigidBodyRunner`, strictly `diagnostic_only` rotational tagging, and `analytical_variable_mass_6dof` `CTest` target.
- Phase 2C coupled constant-inertia 6-DOF slice (`physics/propulsion/body_thruster.hpp`, `simulation/rigid_body_runner.hpp`) with body-to-inertial thrust rotation, thruster lever-arm torques, immutable `RigidBodySnapshot`, structural datum reconstruction, `analytical_rigid_body_coupled` `CTest` target (Vectors B & D, pure couple, impact/validation checks).
- Phase 2A/2B polish: finite checks in `expect_mat_near()`, `tank_id_at()` / `tank_index()` public lookups on `SpacecraftAssembly`, exhaustive `TankDistributionModel` enum validation, checked `AugmentedState::total_propellant_mass_kg()` overflow guard, and documented `validate_rigid_inertia()` conditioning limit.
- Phase 2B torque-free constant-inertia 6-DOF slice (`physics/dynamics/rigid_body_state.hpp`, `physics/integrators/rigid_body_rk45.hpp`) with augmented `13 + N_tanks` state, scalar-first `q_BI` kinematics, pre-normalization quaternion drift telemetry, and `analytical_rigid_body_6dof` / `numerical_rigid_body_convergence` `CTest` targets.
- Phase 2A headless assembly module (`cad/assembly/component_node.hpp`, `cad/assembly/spacecraft_assembly.hpp`) with hierarchical `q_parent_from_local` transform resolution, stateless `fixed_centroid_lumped` / `axial_settled` tank evaluation, thruster lever-arm resolution, structural datum reconstruction, and `analytical_assembly_mass_shift` `CTest` target.
- Phase 2 Spacecraft Assembly & 6-DOF Dynamics specification v0.2 ([docs/PHASE2-SPEC.md](docs/PHASE2-SPEC.md)) with separated `constant_inertia` / `quasi_static_inertia` modes, augmented `13 + N_tanks` per-tank state, instantaneous CoM reference point with `F_S` reconstruction, vertical slices 2A–2D, and Vectors A–F.
- Phase 1 headless C++20 orbital dynamics engine (`physics/dynamics/`, `physics/gravity/`, `physics/propulsion/`, `physics/integrators/`, `simulation/`) with RK4, adaptive Dormand-Prince RK45, exact burn-window/flameout event splitting, classical orbital elements, conservation telemetry tagging, and 5 new analytical/numerical `CTest` suites.
- Phase 1 Orbital Dynamics Engine specification ([docs/PHASE1-SPEC.md](docs/PHASE1-SPEC.md)) with governing ODEs, flameout clipping, RK4/RK45 contracts, classical orbital element conversions, and Wolfram + Python verified analytical test vectors.
- Headless C++20 Phase 0 core (`CMakeLists.txt`, `core/math/`, `core/units/`, `core/coordinates/`, `core/validation/`, `core/project/`, `physics/mass_properties/`, `schemas/project-v0.1.schema.json`).
- Unit and analytical `CTest` suite (`tests/unit/test_math_units.cpp`, `tests/unit/test_project_validator.cpp`, `tests/analytical/test_mass_properties.cpp`).
- Cross-platform C++ CI workflow ([.github/workflows/ci.yml](.github/workflows/ci.yml)) covering Windows MSVC, Linux GCC, Linux Clang, and Linux ASan/UBSan.

### Changed

- Phase 3A hardening: removed velocity field from `StaticEphemerisProvider` so stationary bodies strictly return zero velocity (`dr/dt = 0`), enforced canonical `is_valid_uniform_epoch()` on both ephemeris providers, added checked float-to-`int64_t` and signed day-subtraction overflow guards in `time_scales.hpp`, split `gm_source`/`gm_version` vs `radius_source`/`radius_version` in `celestial_body.hpp`, and added tests covering all 27 historical leap-second transitions, malformed epochs, and overflow guards.
- Fixed Phase 2D CI failure in `test_variable_mass_6dof.cpp`: made Vector E torque-neutral (collinear `+x` thrust along tank axis) while keeping a bounded short off-axis variable-mass torque test; added failure diagnostics (`status`, `error`, `time`, steps, `omega`), mirrored CoM checks, `fixed_centroid_lumped` `com_dot` check, depletion-at-burn-boundary test, and simultaneous-depletion determinism check; documented `1 - 1e-13` pre-depletion backoff approximation in `docs/PHASE2-SPEC.md` and `simulation/rigid_body_runner.hpp`.
- Phase 1 hardening: added finite-angle and positive-finite `tol` validation plus explicit `OrbitalElements::is_parabolic` flag in `orbital_elements.hpp`; added parabolic, hyperbolic, retrograde-equatorial, RK45 tolerance-sensitivity, and `max_rejected_per_step` bound tests.
- Phase 0 closure fixes: guarded aggregate mass/CoM/inertia overflow in `project_validator.cpp` and `combine_mass_properties()`, enforced Jacobi off-diagonal convergence flag and non-finite result checks in `mat3.hpp`, rejected Windows Alternate Data Streams (`:`), clarified lexical vs filesystem path validation contract, renamed PRNG loop to deterministic mutation stress test, and added real NTFS junction / POSIX symlink escape tests.
- Hardened Phase 0 core per audit: fail-closed path & Windows reparse-point checks (`project_validator.cpp`), locale-independent `std::from_chars` + strict RFC 3629 UTF-8 validation (`json.cpp`), synchronized schema enum/type validation + iterative 3-color `parent_id` cycle detection, scale-normalized `Mat3` Jacobi solver with trace residual check, zero-mass consistency check, and expanded scale/fuzz/security tests.
- Hardened [docs/PHYSICS-CONVENTIONS.md](docs/PHYSICS-CONVENTIONS.md) and [docs/SPEC-v0.1.md](docs/SPEC-v0.1.md): renamed `uniform_homogeneous` to `fixed_centroid_lumped`, clarified Phase 4 rotational variable-mass control-volume boundary, separated conservation telemetry per quantity, and noted Phase 1 fixed-central-body assumption.
- Hardened [docs/SPEC-v0.1.md](docs/SPEC-v0.1.md), [docs/ARCHITECTURE.md](docs/ARCHITECTURE.md), and [docs/ROADMAP.md](docs/ROADMAP.md) to eliminate SOI frame-switching ambiguity, tighten project-file security bounds, and align Phase 0 exit checks with Windows + Linux CI.
