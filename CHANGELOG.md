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

### Changed

- Hardened [docs/SPEC-v0.1.md](docs/SPEC-v0.1.md), [docs/ARCHITECTURE.md](docs/ARCHITECTURE.md), and [docs/ROADMAP.md](docs/ROADMAP.md) to eliminate SOI frame-switching ambiguity, tighten project-file security bounds, and align Phase 0 exit checks with Windows + Linux CI.
