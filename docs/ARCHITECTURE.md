# Architecture

## Layer Boundaries

```text
+-------------------------------------------------------+
| UI (Workstation, Explorer, Inspector, Timeline, CLI)  |
+---------------------------+---------------------------+
                            | commands / read-only snapshots
+---------------------------v---------------------------+
| Simulation Engine (Scenario, Clock, Solver, Logger)   |
+-------------+---------------------------+-------------+
              |                           |
+-------------v-------------+ +-----------v-------------+
| CAD (Geometry, Assembly,  | | Physics (3/6-DOF, Force |
| Materials, Mass Props)    | | Models, Integrators)    |
+-------------+-------------+ +-----------+-------------+
              |                           |
+-------------v---------------------------v-------------+
| Core (SI Units, Coordinate Frames, Project Schema)    |
+-------------------------------------------------------+

Visualization reads immutable Simulation + CAD snapshots only.
```

Strict dependency rule:
- `core` depends on nothing else in warpCAD.
- `cad` and `physics` depend on `core` (not on `ui` or `visualization`).
- `simulation` coordinates `cad`, `physics`, and `environment`.
- `visualization` consumes read-only state snapshots and converts `float64` simulation coordinates to camera-relative `float32` render coordinates.
- `ui` issues typed commands and displays telemetry; it never runs integration loops directly.

## Scale & Precision Strategy

Spacecraft dimensions (`~1–50 m`) and solar-system distances (`~1.5e11 m`) span 10+ orders of magnitude.

- Physics state lives in `float64` SI meters inside one explicit global inertial or solar-system barycentric integration frame (`F_I`).
- Local body-centric frames (`F_L`) are for analysis, orbital element display, and render origin rebasing only. Crossing a Sphere of Influence (SOI) boundary must **never** discontinuously switch the integration frame or rewrite physical state.
- The renderer computes `p_render = float32((p_sim - p_camera_sim) * view_scale)`. Camera-relative origin prevents jitter near distant bodies.
- Display scaling of celestial body or spacecraft markers never modifies physical collision radii, gravity distances, or telemetry values.

## Candidate Dependencies & License Notes

| Component | Role | Language | Verified License | Integration Constraint |
| --- | --- | --- | --- | --- |
| Open CASCADE (OCCT 7.8 / 7.9) | B-Rep CAD kernel, solid modeling, mass properties | C++ | LGPL 2.1 + Open CASCADE Exception 1.0 | Dynamic linking required for non-LGPL/proprietary builds; OCCT 7.9 emits CMake warning on static linking |
| Basilisk (`AVSLab/basilisk`) | 6-DOF spacecraft dynamics, thrusters, RW, SRP reference/backend | C, C++, Rust, Python | ISC | Permissive; evaluate build complexity on Windows before committing as core backend |
| NASA GMAT (`nasa/GMAT`) | Mission analysis, propagators, sequence/UI reference | C++ | Apache License 2.0 | Reference design for resource tree, mission sequence, and verification comparisons |
| Orekit (`CS-SI/Orekit`) | Astrodynamics & frames reference | Java | Apache License 2.0 | Reference library only (avoid pulling JVM into C++ desktop app) |
| Qt Widgets | Native 2000s-style dockable engineering workstation UI | C++ | LGPL v3 / GPL / Commercial | Confirm dynamic linking and license compatibility before choosing project license |

Do not bundle multiple competing physics kernels. Prototype and benchmark one backend behind a thin `ISimulationBackend` boundary first.

## Initial Recommended Split

For Phase 0–1, prefer a small, self-contained C++ (or C++ core + automated tests) physics library with zero CAD/GUI linkage so analytical verification tests (`Kepler`, `Tsiolkovsky`, `Inertia`, `Convergence`) run headless in milliseconds on CI.
