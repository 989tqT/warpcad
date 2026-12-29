# warpCAD

Desktop engineering workstation for designing spacecraft assemblies and simulating their physical motion in 3D space.

Status: Phase 0–3 complete (`core/`, `cad/assembly/`, `environment/`, `physics/`, `simulation/`) with 16 unit, analytical, and numerical `CTest` targets. No GUI, CAD kernel, or 3D viewport exists yet.

## Build & Test (Headless Core)

Requires CMake `>= 3.20` and a C++20 compiler (`MSVC`, `GCC`, or `Clang`). Zero third-party dependencies.

```powershell
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build --config Release
ctest --test-dir build -C Release --output-on-failure
```

## Documentation

- [docs/SPEC-v0.1.md](docs/SPEC-v0.1.md) — Product & Technical Specification v0.1 (scope, subsystems, physics requirements, component data model, UI layout, verification matrix, decisions).
- [docs/PHASE1-SPEC.md](docs/PHASE1-SPEC.md) — Phase 1 Orbital Dynamics Engine specification (completed at `2ac8069`).
- [docs/PHASE2-SPEC.md](docs/PHASE2-SPEC.md) — Phase 2 Spacecraft Assembly & 6-DOF Dynamics specification v0.2 (completed at `6ae82a9`).
- [docs/PHASE3-SPEC.md](docs/PHASE3-SPEC.md) — Phase 3 Solar-System Multi-Body Gravity & Ephemeris Provenance specification v0.2 (completed at `9ff605b`).
- [docs/PHASE4-SPEC.md](docs/PHASE4-SPEC.md) — Phase 4 Variable-Mass Rotational Control-Volume, Actuators & Perturbations specification Draft v0.1 (Vectors 4A–4F).
- [docs/PHYSICS-CONVENTIONS.md](docs/PHYSICS-CONVENTIONS.md) — Normative math, frame, quaternion, variable-mass rocket, propellant distribution, ephemeris time-scale, and energy-tagging rules.
- [docs/ARCHITECTURE.md](docs/ARCHITECTURE.md) — Module boundaries, coordinate/render separation, and candidate dependency evaluation (Open CASCADE, Basilisk, NASA GMAT, Orekit).
- [docs/ROADMAP.md](docs/ROADMAP.md) — Phased implementation plan (Phase 0 through Phase 5) with concrete exit checks.
- [docs/GIT_WORKFLOW.md](docs/GIT_WORKFLOW.md) — Local git, SSH-signed commits, SemVer tags, and GitHub release commands.
- [CONTRIBUTING.md](CONTRIBUTING.md) — Engineering invariants, branch/PR conventions, and verification rules.
- [SECURITY.md](SECURITY.md) — Vulnerability reporting and project-file/plugin safety boundaries.
- [CHANGELOG.md](CHANGELOG.md) — Documented milestones and specification changes.

## Repository Layout

```text
warpcad/
├── .github/
│   ├── ISSUE_TEMPLATE/        # bug report and spec proposal forms
│   ├── pull_request_template.md
│   └── workflows/
│       ├── ci.yml             # windows msvc + linux gcc/clang build and ctest
│       └── docs-check.yml     # required files, yaml syntax, markdown links
├── cad/
│   └── assembly/              # hierarchical nodes, tank fill models, thruster mounts
├── core/
│   ├── coordinates/frames.hpp
│   ├── math/                  # vec3, mat3, quat, rigid transforms
│   ├── project/               # v0.1 project validator
│   ├── time/                  # split-epoch utc/tai/tt/tdb and iers c72 leap seconds
│   ├── units/si_units.hpp
│   └── validation/            # bounded strict json parser
├── docs/
│   ├── ARCHITECTURE.md
│   ├── GIT_WORKFLOW.md
│   ├── PHASE1-SPEC.md
│   ├── PHASE2-SPEC.md
│   ├── PHASE3-SPEC.md
│   ├── PHASE4-SPEC.md
│   ├── PHYSICS-CONVENTIONS.md
│   ├── ROADMAP.md
│   └── SPEC-v0.1.md
├── environment/               # de440 celestial bodies, ephemeris provenance, offline providers
├── physics/
│   ├── dynamics/              # state7, rigid-body augmented state, conservation tags, orbital elements
│   ├── gravity/               # point-mass and multi-body gravity (barycentric, battin f(q))
│   ├── integrators/           # rk4, dormand-prince rk45, rigid-body rk45
│   ├── mass_properties/       # analytical solids and parallel-axis combiner
│   └── propulsion/            # engine spec, exhaust velocity, mass flow, body thrusters
├── schemas/
│   └── project-v0.1.schema.json
├── simulation/                # 3-dof, 6-dof, prescribed multi-body, and closed n-body runners
├── tests/
│   ├── analytical/
│   ├── numerical/
│   └── unit/
├── .editorconfig
├── .gitattributes
├── .gitignore
├── CHANGELOG.md
├── CMakeLists.txt
├── CONTRIBUTING.md
├── README.md
└── SECURITY.md
```

## Non-Goals & Current Limitations

- Headless library and test binaries only; no 3D viewport, CAD kernel (OCCT), or GUI (Qt) is implemented yet.
- Not a game engine or pre-scripted animation tool; every trajectory and attitude response must come from a validated physical model.
- Computational fluid dynamics (CFD), finite element analysis (FEA), and full multi-physics thermal/structural coupling are deferred beyond initial milestones.
- Project license is intentionally undecided. Do not assume MIT, Apache-2.0, or GPL until a `LICENSE` file is added (see licensing constraints for Open CASCADE and Qt in [docs/ARCHITECTURE.md](docs/ARCHITECTURE.md)).

## Checks

The GitHub Actions workflow in [.github/workflows/docs-check.yml](.github/workflows/docs-check.yml) validates required files, YAML syntax under `.github/`, and relative Markdown links.
