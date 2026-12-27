# Contributing

warpCAD is currently in specification stage (`v0.1`). Open an issue or spec proposal before writing large subsystem implementations.

## Non-Negotiable Engineering Rules

1. **SI units by default.** Every physical quantity carries explicit SI units (`m`, `kg`, `s`, `N`, `N·m`, `kg·m²`, `K`, `W`) and a named reference frame.
2. **Physics owns state.** CAD supplies geometry and mass properties; Physics integrates state; Visualization renders read-only snapshots. Rendering code must never modify physical state or coordinates.
3. **No unmodeled numbers.** Do not display synthetic telemetry or stub outputs as real simulation values. Mark unimplemented models explicitly as unsupported.
4. **Reproducibility.** Identical project file, initial conditions, and solver configuration must yield identical results within defined floating-point tolerance.
5. **Independent verification.** Every physics module ships with unit tests checked against analytical solutions, conservation laws, or reference outputs (e.g. Kepler two-body, Tsiolkovsky rocket equation, inertia parallel-axis theorem).
6. **Versioned, safe project files.** Loading a project file validates against a versioned schema and must never execute embedded code or arbitrary scripts.

## Workflow

- Branch from `main`: `feat/<scope>`, `fix/<scope>`, `docs/<scope>`, or `spec/<scope>`.
- Use Conventional Commits: `feat:`, `fix:`, `docs:`, `refactor:`, `test:`, `chore:`, `ci:`.
- Keep pull requests focused on one subsystem or doc revision and fill out [.github/pull_request_template.md](.github/pull_request_template.md).
- Run the local checks listed in [docs/GIT_WORKFLOW.md](docs/GIT_WORKFLOW.md) before pushing.
- Note: a project `LICENSE` has not been selected yet; clarify contribution licensing before accepting external code contributions.
