# warpCAD Product & Technical Specification v0.1

- Status: Draft v0.1
- Date: 2026-12-27
- Repository: `https://github.com/989tqT/warpcad`
- Tagline: *Design. Calculate. Simulate. Analyze.*

---

## 1. Executive Summary & Positioning

warpCAD is a desktop engineering workstation combining three domains inside one verifiable data loop:

1. **Spacecraft CAD** — hierarchical assembly design, parametric geometry, materials, mass, center of mass (CoM), inertia tensor, and component interfaces.
2. **Astrodynamics** — multi-body gravity, orbital propagation, propulsion, perturbations, and full 6-degree-of-freedom (6-DOF) rigid-body dynamics.
3. **Engineering Simulation** — propulsion mass depletion, attitude control, telemetry logging, and staged expansion into thermal, power, and structural analysis.

Primary rule: every motion shown in the 3D viewport is the output of a numerical physics model driven by spacecraft mass properties and environmental forces. Pre-scripted flight animations are out of scope.

### Engineering Questions warpCAD Must Answer

- Replacing engine A with engine B: how do delta-v, burn duration, and trajectory change?
- Offsetting a fuel tank from the centerline: how do CoM, inertia tensor, thrust torque, and controllability change?
- Losing one engine mid-burn: what torque and trajectory divergence occur?
- Adding 500 kg of payload: how do velocity change and propellant requirements shift?
- Passing near Jupiter: how does its gravity field bend the trajectory?
- Cutting all thrust in vacuum: does the spacecraft coast indefinitely along its ballistic path?

---

## 2. Core Engineering Loop

```text
Design (assembly, geometry, materials)
  -> Calculate Properties (mass, CoM, inertia tensor, thruster lever arms)
  -> Configure Environment (celestial bodies, initial state, force models, solver)
  -> Run Simulation (double-precision numerical integration, 6-DOF dynamics)
  -> Analyze Results (3D trajectory, force/torque vectors, plots, CSV export)
```

---

## 3. Non-Negotiable Technical Invariants

1. **SI units internally.** All state vectors, constants, mass properties, and solver equations operate strictly in SI (`m`, `kg`, `s`, `N`, `N·m`, `kg·m²`, `K`, `W`, `rad`). Display unit conversions happen only at the UI boundary.
2. **Single direction of truth.** CAD defines geometry and material properties. Physics integrates state. Visualization reads immutable snapshots and never writes back to physical state or coordinates.
   - **Normative physics contract.** Mathematical conventions (variable-mass rocket equation, quaternion order/direction, structural vs CoM frame, tank mass distribution, ephemeris time scales, and energy telemetry tagging) are locked in [PHYSICS-CONVENTIONS.md](PHYSICS-CONVENTIONS.md).
3. **Double precision physics.** All simulation positions, velocities, quaternions, masses, and inertia tensors use IEEE-754 `double` (`float64`). Single-precision floats (`float32`) are allowed only inside GPU vertex buffers relative to a local camera-centered origin.
4. **No unmodeled telemetry.** Unimplemented subsystems must report `N/A` or `Not modeled`; synthetic placeholder readings are forbidden.
5. **Deterministic reproducibility.** Running the same versioned project file, initial conditions, seed (if any), and solver settings must reproduce the same state history within floating-point tolerances.
6. **Verified models only.** Every physical force, integrator, and mass-property calculation requires automated verification tests before being marked complete.
7. **Safe project documents.** Project files are versioned, schema-validated data. Opening a project must never execute embedded scripts or arbitrary code.

---

## 4. Scope Levels & Non-Goals

| Level | Scope | Included in Initial Roadmap? |
| --- | --- | --- |
| Level 1 | Newtonian point-mass + single engine + 2-body gravity + mass depletion + telemetry | Yes (Phase 1) |
| Level 2 | Rigid-body 6-DOF, inertia tensor, RCS, reaction wheels, N-body gravity, drag, SRP, gravity-gradient torque | Yes (Phase 2–4) |
| Level 3 | Coupled thermal, electrical power budget, flexible-body vibration, structural FEA, CFD | Deferred (Phase 5+, separate specialized solvers) |

Explicit non-goals for v0.1–v0.4:
- Full fluid dynamics (CFD) or nonlinear structural FEA inside the core simulator.
- Photorealistic planetary rendering, clouds, or volumetric shaders taking priority over solver accuracy.
- Arbitrary un-sandboxed scripting plugins executed automatically on file load.

---

## 5. Subsystems & Functional Requirements

### 5.1 Core (`core`)

- **Project Manager**: create, open, save, validate, and migrate versioned project documents (`schema_version`).
- **Unit System**: SI internal representation with typed quantities (`Length`, `Velocity`, `Mass`, `Force`, `Torque`, `Angle`, `Temperature`) and boundary-only display formatting (`m`/`km`/`AU`, `deg`/`rad`, `N`/`kN`).
- **Coordinate Frames**: explicit right-handed frame registry (see [PHYSICS-CONVENTIONS.md](PHYSICS-CONVENTIONS.md)):
  - Global inertial / barycentric frame (`F_I`, e.g., ICRF/J2000-aligned) — **sole numerical integration frame**.
  - Structural body frame (`F_S`) fixed to CAD datum, separated explicitly from instantaneous CoM frame (`F_CM`).
  - Local body-centric analysis/render frames (`F_L`) for telemetry readability and camera-relative rendering. SOI boundaries never trigger automatic integration-frame switches.
- **Event Bus**: typed publish/subscribe notifications decoupling CAD edits, simulation ticks, selection changes, and telemetry updates.

### 5.2 Spacecraft CAD (`cad`)

Spacecraft must be represented as a hierarchical assembly tree, not flat primitive drops:

```text
Spacecraft
├── Structure (Main Hull, Frame, Structural Beams, Pressure Vessel)
├── Propulsion (Main Engine, RCS Thrusters, Fuel Tanks, Fuel Lines)
├── Power System (Solar Panels, Batteries, Power Distribution)
├── Navigation & Control (Reaction Wheels, Gyroscopes, Star Trackers, Flight Computer)
├── Thermal System (Radiators, Thermal Insulation)
└── Payload (Scientific Instruments, Cargo, Communications)
```

Required capabilities:
- Parametric primitives and B-Rep solid modeling (via Open CASCADE evaluation; see [ARCHITECTURE.md](ARCHITECTURE.md)).
- Material library with SI properties (`density [kg/m³]`, `specific_heat [J/(kg·K)]`, `thermal_conductivity [W/(m·K)]`, `reflectivity`, `emissivity`).
- Component attachment/parenting graph (`connections`) with explicit local transforms.
- **Live Mass Properties Recomputation**: whenever geometry, material, position, orientation, or propellant fill changes, recompute total mass $m$, global CoM $\vec r_{\mathrm{cm}}$, and $3 \times 3$ inertia tensor $\mathbf{I}$ about the CoM using the parallel-axis theorem:

$$\mathbf{I}_{\mathrm{total}} = \sum_{i} \left( \mathbf{R}_i \mathbf{I}_i \mathbf{R}_i^T + m_i \left[ (\vec d_i \cdot \vec d_i)\mathbf{E} - \vec d_i \otimes \vec d_i \right] \right), \quad \vec d_i = \vec r_i - \vec r_{\mathrm{cm}}$$

### 5.3 Physics & Dynamics (`physics`)

#### Translational Dynamics (3-DOF)

Control-volume thrust-as-effective-force convention (no double-counting exhaust momentum flux; see [PHYSICS-CONVENTIONS.md](PHYSICS-CONVENTIONS.md)):

$$m(t)\frac{d\vec v}{dt} = \vec F_{\mathrm{gravity}} + \vec F_{\mathrm{thrust}} + \vec F_{\mathrm{drag}} + \vec F_{\mathrm{SRP}} + \vec F_{\mathrm{external}}$$

$$\dot m_{\mathrm{propellant}} = -\sum_k \frac{\|\vec F_{\mathrm{thrust}, k}\|}{I_{\mathrm{sp}, k} g_0}$$

Tracked quantities: position $\vec r$ (`m`), velocity $\vec v$ (`m/s`), acceleration $\vec a$ (`m/s²`), net and per-source force vectors (`N`), mass (`kg`), local gravitational acceleration (`m/s²`), linear momentum $\vec p$ (`kg·m/s`).

#### Rotational Dynamics (6-DOF Rigid Body)

$$\mathbf{I}\dot{\vec\omega} + \vec\omega \times (\mathbf{I}\vec\omega) + \dot{\mathbf{I}}\vec\omega = \sum \vec\tau$$

Attitude representation uses scalar-first unit Hamilton quaternions `q_BI = [w, x, y, z]` mapping body-frame vectors to inertial-frame vectors (full rules in [PHYSICS-CONVENTIONS.md](PHYSICS-CONVENTIONS.md)); Euler angles (pitch, yaw, roll) are computed strictly for UI display.
Tracked quantities: attitude quaternion, angular velocity $\vec\omega$ (`rad/s`), angular acceleration $\dot{\vec\omega}$ (`rad/s²`), net and per-source torque $\vec\tau$ (`N·m`), angular momentum $\vec L$ (`kg·m²/s`), reaction wheel momentum, and thruster lever-arm torque $\vec\tau_k = (\vec r_k - \vec r_{\mathrm{cm}}) \times \vec F_k$.

#### Propulsion

Per-engine parameters:
- Nominal vacuum thrust (`N`), throttle (`0.0–1.0`), gimbal pitch/yaw angles (`rad`) with mechanical limits.
- Specific impulse $I_{\mathrm{sp}}$ (`s`), effective exhaust velocity $v_e = I_{\mathrm{sp}} g_0$ (`m/s`, $g_0 = 9.80665\ \text{m/s}^2$).
- Mass flow rate $\dot m = F / (I_{\mathrm{sp}} g_0)$ (`kg/s`).
- Fuel type, linked tank ID(s), chamber pressure (`Pa`, display/model parameter when modeled).

Requirements:
- Propellant drains linked tanks; tank fill updates total mass, CoM, and inertia tensor according to the tank's declared distribution model (`fixed_centroid_lumped` approximation by default, or `axial_settled`; fluid sloshing is out of scope for Level 1–2; see [PHYSICS-CONVENTIONS.md](PHYSICS-CONVENTIONS.md)).
- Engine flameout occurs cleanly when linked propellant reaches `0.0 kg`.
- Asymmetric thrust or off-axis CoM produces physical torque automatically.

#### Environmental Forces (Toggleable & Explicit)

| Force / Torque | Physical Assumption | Phase |
| --- | --- | --- |
| Point-mass gravity | $\vec a = -\mu \vec r / \|\vec r\|^3$ | Phase 1 |
| N-body gravity | Sum over active celestial bodies; optional J2 zonal harmonic | Phase 3 |
| Atmospheric drag | $\vec F_d = -\frac{1}{2}\rho(h) C_d A \|\vec v_{\mathrm{rel}}\| \vec v_{\mathrm{rel}}$; strictly zero in ideal vacuum | Phase 4 |
| Solar radiation pressure (SRP) | Inverse-square solar flux, area, reflectivity, eclipse shadow check | Phase 4 |
| Gravity-gradient torque | $\vec\tau_{\mathrm{gg}} = \frac{3\mu}{r^5} \vec r \times (\mathbf{I}\vec r)$ | Phase 4 |
| Magnetic torque | Dipole field interaction when magnetorquers/dipole moment configured | Phase 4 |
| External user forces | Explicit user-defined force/torque pulses with start/end epoch | Phase 1 |

Invariant: mass (`kg`) and weight (`N`) are always distinguished; weight depends on local gravitational acceleration.

#### Numerical Integrators

Solver interface must be modular and swappable per scenario:
- Fixed-step RK4 (baseline Phase 1 debugging and comparison).
- Adaptive embedded Runge-Kutta (e.g., Dormand-Prince RK45 / RK78) for orbital accuracy.
- Optional symplectic / Verlet option for long-duration energy conservation diagnostics.
- Bounded step sizes, configurable `atol`/`rtol`, explicit NaN/divergence abort.

### 5.4 Space Environment (`environment`)

Initial celestial body presets: `Sun`, `Earth`, `Moon`, `Mars`, `Jupiter`, plus `Custom Body`.

Per-body data: `id`, `name`, `mass [kg]`, `equatorial_radius [m]`, `mu [m³/s²]`, `position [m]`, `velocity [m/s]`, `rotation_rate [rad/s]`, `axial_tilt [rad]`, optional `orbital_elements`, optional `atmosphere_model`, `surface_properties`, `reference_frame`.

Two environment modes:
- **Realistic Mode**: epoch-based ephemeris positions/velocities carrying explicit `source`, `version`, `epoch`, `time_scale` (`UTC`/`TAI`/`TT`/`TDB`), `reference_frame`, and `units` metadata (see [PHYSICS-CONVENTIONS.md](PHYSICS-CONVENTIONS.md)).
- **Custom Mode**: user-defined mass, radius, position, velocity, and atmosphere parameters. Visual appearance never overrides physical parameters.

### 5.5 Simulation Engine (`simulation`)

- Time controller: Play, Pause, Step, Reset, rewind/snapshot restore, configurable time-warp factor, maximum wall-frame sub-step cap (prevents spiral-of-death freezes).
- Scenario manager: initial conditions, active force models, solver choice, maneuver schedule (burn start/stop, delta-v events).
- Data logger: fixed-rate or adaptive ring/file logging, CSV export, multi-run comparison overlay.

### 5.6 Visualization (`visualization`)

- **Scale separation**: Simulation Coordinates (`float64`, meters) vs. Render Coordinates (camera-relative `float32`, scaled per view mode). Never alter simulation coordinates for rendering.
- **Two background presets**:
  - `CAD Light` (default in Design/Assembly mode): white or light neutral gray background, crisp technical edges, RGB XYZ triad.
  - `Orbit Dark` (default in wide Solar System / Orbit view): dark background with concentric AU/altitude reference rings.
- **Reference overlays** (individually toggleable): infinite-feel visual grid (explicitly non-physical — zero drag/friction), X/Y/Z axes, origin marker, CoM marker, principal inertia axes.
- **Display modes**: Solid (shaded with optional edge lines), Wireframe, X-Ray (translucent hull, opaque internals), Section View (clipping plane).
- **Camera**: Orbit, Pan, Zoom, Perspective and Orthographic projections, target lock (spacecraft, celestial body, system barycenter).
- **Vector overlays**: velocity, acceleration, net force, per-source force (gravity, thrust, drag, SRP), and torque vectors.

### 5.7 Telemetry & Workstation UI (`ui`)

Visual aesthetic follows classic 2000s CAD/mission-analysis engineering workstations (dense numeric tables, dockable panels, crisp toolbar icons, light CAD viewport), built on modern usability and accessibility standards.

```text
┌────────────────────────────────────────────────────────────────┐
│ warpCAD   File  Edit  View  Insert  Simulation  Tools  Help    │
├────────────────────────────────────────────────────────────────┤
│ [New][Open][Save][Undo][Redo] | [Select][Move][Measure] | [Run]│
├───────────────┬───────────────────────────────┬────────────────┤
│ Project       │                               │ Properties     │
│ Explorer      │                               │                │
│               │         3D WORKSPACE          │ Transform      │
│ Spacecraft    │   (CAD Light / Orbit Dark)    │ Mass / Inertia │
│ ├─ Structure  │                               │ Material       │
│ ├─ Propulsion │      [Spacecraft / Orbit]     │ Dynamics       │
│ ├─ Power      │                               │ Component      │
│ └─ Payload    │                               │ Parameters     │
│ Environment   │                               │                │
│ ├─ Sun/Earth  │                               │                │
│ └─ Mars/...   │                               │                │
├───────────────┴───────────────────────────────┴────────────────┤
│ TELEMETRY & STRIP CHARTS                                       │
│ Time | Pos (m) | Vel (m/s) | Acc (m/s²) | Mass (kg) | Fuel (kg)│
│ Synced plots: Altitude, Speed, Thrust, Fuel, Orbital Elements  │
├────────────────────────────────────────────────────────────────┤
│ Ready | SI Units | Frame: ECI J2000 | Solver: RK45 | CoM valid │
└────────────────────────────────────────────────────────────────┘
```

Telemetry modules: Position, Velocity, Acceleration, Force Breakdown, Mass/CoM/Inertia, Propulsion, Attitude (Q / PYR), Orbital Elements (`a`, `e`, `i`, `Ω`, `ω`, `ν`, `r_a`, `r_p`), Specific Energy (`K`, `U`, `E`), Thermal (`N/A` until modeled).

UI layer communicates with `simulation` and `cad` strictly through abstract interfaces/commands — never invoking numerical integrators directly from widget event handlers.

---

## 6. Component Data Model (v0.1 Logical Schema)

```json
{
  "schema_version": "0.1.0",
  "project": {
    "id": "uuid",
    "name": "string",
    "epoch_utc": "2026-01-01T00:00:00Z",
    "reference_frame": "ECI_J2000"
  },
  "component": {
    "id": "uuid",
    "parent_id": "uuid | null",
    "name": "Main Engine",
    "category": "propulsion",
    "kind": "engine",
    "enabled": true,
    "geometry": {
      "type": "parametric | brep_ref",
      "dimensions_m": { "radius": 0.6, "length": 1.8 },
      "asset_path": null
    },
    "transform": {
      "position_m": [0.0, 0.0, -3.5],
      "orientation_quat_wxyz": [1.0, 0.0, 0.0, 0.0]
    },
    "material_id": "inconel_718",
    "mass_properties": {
      "dry_mass_kg": 420.0,
      "propellant_mass_kg": 0.0,
      "com_local_m": [0.0, 0.0, 0.0],
      "inertia_tensor_kg_m2": [
        [100.0, 0.0, 0.0],
        [0.0, 100.0, 0.0],
        [0.0, 0.0, 50.0]
      ],
      "computed_from": "geometry_and_material | override"
    },
    "connections": [
      { "port": "mount_fore", "target_component_id": "hull_uuid" },
      { "port": "fuel_inlet", "target_component_id": "tank_uuid" }
    ],
    "thermal": {
      "temperature_k": null,
      "status": "not_modeled"
    },
    "parameters": {
      "thrust_vac_n": 250000.0,
      "isp_vac_s": 320.0,
      "throttle": 0.0,
      "gimbal_rad": [0.0, 0.0],
      "gimbal_limit_rad": 0.1047,
      "fuel_type": "lox_rp1",
      "linked_tank_ids": ["tank_uuid"]
    }
  }
}
```

Validation and file-safety rules:
- Formal versioned JSON Schema with explicit migration path between `schema_version` revisions.
- Quaternions use scalar-first `[w, x, y, z]` order and must satisfy `| ||q|| - 1.0 | <= 1e-9` on load (or rejected).
- Mass values must be `>= 0`; total spacecraft dry mass must be `> 0` before simulation starts.
- Inertia tensors must be symmetric positive semi-definite (triangle inequality on principal moments).
- `asset_path` must be relative to project root, normalized, rejected on traversal, **and rejected on symlink/reparse-point escapes**.
- Enforce hard parser bounds on project file byte size, JSON nesting depth, total component/array count, and imported geometry asset size.

---

## 7. Physics Verification Criteria

No physics milestone passes on visual inspection alone. Mandatory automated checks:

1. **Inertial coast (zero force, zero gravity)**: constant velocity $\vec v(t) = \vec v_0$ and constant position drift $\vec r(t) = \vec r_0 + \vec v_0 t$ to solver tolerance.
2. **Kepler two-body orbit**: circular and eccentric orbits match analytical **state vectors** $[\vec r(t), \vec v(t)]$ (via Kepler's equation, not period alone), orbital period $T = 2\pi\sqrt{a^3/\mu}$, specific energy $\varepsilon = v^2/2 - \mu/r$, and angular momentum $\|\vec h\| = \|\vec r \times \vec v\|$.
3. **Engine cutoff**: setting throttle to `0.0` produces zero thrust immediately; spacecraft does not artificially decelerate in vacuum.
4. **Tsiolkovsky delta-v**: constant-thrust vacuum burn without gravity matches $\Delta v = I_{\mathrm{sp}} g_0 \ln(m_0 / m_f)$ and propellant consumption $m_0 - m_f = \dot m \Delta t$.
5. **Mass-property shift**: moving a component by $\vec d$ shifts global CoM and updates inertia strictly per parallel-axis theorem (cross-checked against analytical cylinder/box/sphere formulas and NASA NTRS 20150001264 methodology).
6. **Off-axis thrust torque**: firing a thruster displaced from CoM produces angular acceleration matching $\mathbf{I}\dot{\vec\omega} = (\vec r_t - \vec r_{\mathrm{cm}}) \times \vec F_t$.
7. **Numerical convergence**: halving step size or tightening tolerance reduces global error at the expected integrator order (`O(dt^4)` for RK4).
8. **Quaternion conventions**: Hamilton product, `q_BI` vector rotation, matrix equivalence, inverse, and kinematics $\dot q = \frac{1}{2} q \otimes [0, \vec\omega_B]$ verified against closed-form axis-angle rotations.
9. **Determinism**: two identical runs produce bit-identical or tolerance-bounded identical telemetry CSV outputs.
10. **Energy conservation tagging**: telemetry tags energy/momentum as `conserved_check` only under conservative force sets and `diagnostic_only` during thrust/drag/SRP/external pulses.

---

## 8. Implementation Decisions (Baseline vs Open)

| Item | Recommended Baseline | Status |
| --- | --- | --- |
| Core language | C++20 (`CMake` + `CTest`) | Recommended |
| Phase 0–1 physics | Custom minimal `float64` headless kernel | Recommended |
| UI & CAD timing | Headless first; Qt Widgets & OCCT deferred past Phase 1 | Recommended |
| Primary OS / CI | Windows-first dev; Windows + Linux CI builds | Recommended |
| Project license | Apache-2.0 (if OSS) or proprietary/source-available | **Open (user decision)** |

---

## 9. References

- Basilisk Astrodynamics Framework (`AVSLab/basilisk`, ISC License): https://avslab.github.io/basilisk/
- Basilisk 6-DOF Spacecraft Dynamics: https://hanspeterschaub.info/basilisk/Documentation/simulation/dynamics/spacecraft/spacecraft.html
- Basilisk Facet SRP Dynamic Effector: https://hanspeterschaub.info/basilisk/Documentation/simulation/dynamics/facetSRPDynamicEffector/facetSRPDynamicEffector.html
- Open CASCADE Technology (LGPL 2.1 + Exception 1.0): https://occt3d.com/dev/doc/overview/html/
- NASA GMAT (`nasa/GMAT`, Apache License 2.0): https://github.com/nasa/GMAT
- NASA Trajectory Design Overview: https://www.nasa.gov/ames-engineering/spaceflight-division/flight-dynamics/trajectory-design/
- NASA 6-DOF Verification Report (NTRS 20150001264): https://ntrs.nasa.gov/api/citations/20150001264/downloads/9-10-25%2020150001264.pdf
- NOAA Satellite Drag: https://www.spaceweather.gov/impacts/satellite-drag
- Orekit Flight Dynamics Library (Apache License 2.0): https://github.com/CS-SI/Orekit
