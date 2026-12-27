# warpCAD

Desktop engineering workstation for designing spacecraft assemblies and simulating their physical motion in 3D space.

Status: specification and architecture stage (`v0.1`). No runnable binary or build system exists in this repository yet.

## Documentation

- [docs/SPEC-v0.1.md](docs/SPEC-v0.1.md) — Product & Technical Specification v0.1 (scope, subsystems, physics requirements, component data model, UI layout, verification matrix, decisions).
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
│   └── workflows/docs-check.yml
├── docs/
│   ├── ARCHITECTURE.md
│   ├── GIT_WORKFLOW.md
│   ├── PHYSICS-CONVENTIONS.md
│   ├── ROADMAP.md
│   └── SPEC-v0.1.md
├── .editorconfig
├── .gitattributes
├── .gitignore
├── CHANGELOG.md
├── CONTRIBUTING.md
├── README.md
└── SECURITY.md
```

## Non-Goals & Current Limitations

- No compiled application, CAD kernel integration, or physics solver code is checked in yet.
- Not a game engine or pre-scripted animation tool; every trajectory and attitude response must come from a validated physical model.
- Computational fluid dynamics (CFD), finite element analysis (FEA), and full multi-physics thermal/structural coupling are deferred beyond initial milestones.
- Project license is intentionally undecided. Do not assume MIT, Apache-2.0, or GPL until a `LICENSE` file is added (see licensing constraints for Open CASCADE and Qt in [docs/ARCHITECTURE.md](docs/ARCHITECTURE.md)).

## Checks

The GitHub Actions workflow in [.github/workflows/docs-check.yml](.github/workflows/docs-check.yml) validates required files, YAML syntax under `.github/`, and relative Markdown links.
