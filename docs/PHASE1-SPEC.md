# warpCAD Phase 1 Specification — Orbital Dynamics Engine (Level 1)

- Status: Draft v0.1 (ready for implementation)
- Prerequisite: Phase 0 closed at commit `3a4be27` (5/5 remote CI checks passing)
- Scope: headless C++20 point-mass 3-DOF orbital dynamics engine. Zero GUI, Qt, Open CASCADE, or 3D rendering dependencies.
- Normative parent docs: [SPEC-v0.1.md](SPEC-v0.1.md), [PHYSICS-CONVENTIONS.md](PHYSICS-CONVENTIONS.md), [ARCHITECTURE.md](ARCHITECTURE.md).

---

## 1. Phase 1 Scope & Explicit Non-Goals

Included:
- Point-mass 3-DOF translational state (`position`, `velocity`, `propellant_mass`, `time_s`) in `F_I` (fixed-central-body inertial approximation).
- Single central-body Newtonian point-mass gravity (`mu > 0` or zero-gravity mode for inertial/Tsiolkovsky checks).
- Single throttleable engine with constant vacuum `F_vac`, `I_sp`, explicit thrust direction unit vector in `F_I`, and exact propellant flameout clipping.
- Classical fixed-step **RK4** and adaptive embedded **Dormand-Prince RK45** integrators with strict step/iteration bounds.
- Deterministic simulation runner (`init`, `step`, `run_until`, `reset`, immutable telemetry snapshots, optional CSV writer).
- Analytical classical orbital elements converter (`state <-> {a, e, i, Omega, omega, nu, r_a, r_p, T}`).
- Per-quantity conservation telemetry tagging (`conserved_check` vs `diagnostic_only`).

Explicit non-goals for Phase 1:
- Attitude / 6-DOF rigid-body rotation, thruster lever-arm torque, reaction wheels.
- Multi-body N-body gravity, J2 perturbations, atmospheric drag, solar radiation pressure.
- Real-world ephemeris lookup (`UTC`/`TT`/`TDB` conversions) — Phase 1 runs idealized simulation time `t [s]` from `t = 0`.
- GUI, 3D viewport, or CAD kernel integration.

---

## 2. State Vector & Equations of Motion

### 2.1 State Representation

All values are IEEE-754 `double` (`float64`) in SI units inside `F_I`:

```text
y(t) = [ r_x, r_y, r_z, v_x, v_y, v_z, m_prop ]
```

Derived mass: `m(t) = m_dry + m_prop(t)` with invariants `m_dry > 0` and `m_prop >= 0`.

### 2.2 Governing ODE System

Control-volume thrust-as-effective-force convention (no double-counting exhaust momentum flux; see [PHYSICS-CONVENTIONS.md](PHYSICS-CONVENTIONS.md) Section 4):

$$\frac{d\vec r}{dt} = \vec v$$

$$\frac{d\vec v}{dt} = \vec a_{\mathrm{grav}}(\vec r) + \frac{\vec F_{\mathrm{thrust}}(t, m_{\mathrm{prop}}) + \vec F_{\mathrm{ext}}(t)}{m_{\mathrm{dry}} + m_{\mathrm{prop}}}$$

$$\frac{dm_{\mathrm{prop}}}{dt} = -\dot m(t) = -\frac{\|\vec F_{\mathrm{thrust}}(t, m_{\mathrm{prop}})\|}{I_{\mathrm{sp}}\, g_0}, \qquad g_0 = 9.80665\ \text{m/s}^2$$

Point-mass gravity (`mu >= 0`, `r = ||r_vec||`):

$$\vec a_{\mathrm{grav}}(\vec r) = -\frac{\mu}{r^3}\vec r \quad (\mu > 0)$$

Safety / singularity guard:
- If `mu > 0` and `r <= r_min_m` (e.g. central-body surface radius or configurable floor, default `1.0 m` when body radius is unset), abort the step cleanly with `SimStatus::ImpactOrSingularity`.
- If any state component or derivative becomes non-finite (`NaN`/`Inf`), abort cleanly with `SimStatus::NumericalError`.

### 2.3 Exact Propellant Flameout & Burn-Event Clipping

A discontinuous drop from `F_thrust > 0` to `0` inside the middle of an RK4/RK45 stage degrades integration order and can drive `m_prop < 0`.

Required segment-splitting rule in the runner:
1. For a requested step `[t, t + dt]` with constant active burn (`throttle > 0`, `m_prop > 0`, `m_dot > 0`):
   - Compute remaining burn time `dt_burn = m_prop / m_dot`.
   - If `dt_burn < dt`: integrate `[t, t + dt_burn]` with thrust ON, clamp `m_prop = 0.0` (exact cutoff), set engine state to `flameout`, then integrate the remainder `[t + dt_burn, t + dt]` with thrust OFF (`m_dot = 0`).
2. Similarly split steps at scheduled burn `t_start` / `t_end` or external force pulse boundaries so each integrator call sees a smooth RHS.

---

## 3. Numerical Integrators

### 3.1 Fixed-Step Classical RK4

- Standard 4-stage explicit Runge-Kutta (`O(dt⁴)` global error, `O(dt⁵)` local error).
- Used as baseline verification integrator and explicit order-of-convergence test target.
- Bounds: `dt > 0` finite; `max_steps` limit enforced in `run_until`.

### 3.2 Adaptive Embedded Dormand-Prince RK45 (DOPRI5)

- 7-stage explicit pair (5th-order solution propagates state; 4th-order embedded solution yields local error estimate `err = y5 - y4`).
- Mixed error scale per component $j \in \{0..6\}$:
  $$\mathrm{sc}_j = \mathrm{atol}_j + \mathrm{rtol} \cdot \max(|y_{n,j}|, |y_{n+1,j}|)$$
  $$E = \sqrt{\frac{1}{N} \sum_{j=0}^{N-1} \left(\frac{\mathrm{err}_j}{\mathrm{sc}_j}\right)^2}$$
- Accept step iff `E <= 1.0`.
- Step update factor: `fac = clamp(0.9 * E^(-0.2), 0.2, 5.0)` (capped at `1.0` immediately after a rejected step).
- Recommended defaults:
  - `rtol = 1e-10`
  - `atol_pos = 1e-6 m`, `atol_vel = 1e-9 m/s`, `atol_mass = 1e-12 kg`
  - `h_min = 1e-9 s`, `h_max = 600.0 s`
  - `max_rejected_per_step = 64`, `max_total_steps = 1000000`
- Abort cleanly with `SimStatus::StepSizeUnderflow` or `SimStatus::MaxStepsExceeded` if bounds are hit (never spin forever).

---

## 4. Conservation Telemetry Classification

Per [PHYSICS-CONVENTIONS.md](PHYSICS-CONVENTIONS.md) Section 8, every `TelemetrySnapshot` tags each quantity individually:

| Field | Phase 1 Value | Status Tag When Only Central Gravity Active | Status Tag When Thrust or External Force Active |
| --- | --- | --- | --- |
| `linear_momentum` | `m * v` (`kg·m/s`) | `diagnostic_only` (fixed central body exerts external force; `conserved_check` only when `mu == 0`) | `diagnostic_only` |
| `angular_momentum` | `r × (m * v)` (`kg·m²/s`) | `conserved_check` (central force exerts zero torque about origin) | `diagnostic_only` |
| `orbital_specific_energy` | `0.5 * v² - mu / r` (`J/kg`) | `conserved_check` | `diagnostic_only` |
| `total_mechanical_energy` | `m * (0.5 * v² - mu / r)` (`J`) | `conserved_check` | `diagnostic_only` |

---

## 5. Classical Orbital Elements Conversion Contract

Matches standard Earth-equatorial / inertial frame (`X-Y` reference plane, `+Z` north, right-handed):

- Inputs: `r`, `v` in `F_I`, `mu > 0`.
- Outputs (`OrbitalElements`):
  - Specific angular momentum $\vec h = \vec r \times \vec v$, node vector $\vec n = \hat z \times \vec h$
  - Eccentricity vector $\vec e = \frac{1}{\mu}\left[(v^2 - \frac{\mu}{r})\vec r - (\vec r \cdot \vec v)\vec v\right]$, $e = \|\vec e\|$
  - Semi-major axis $a = -\frac{\mu}{2\varepsilon}$ (undefined / `NaN` for parabolic `|1 - e| < 1e-12`)
  - Inclination $i = \arccos(h_z / h) \in [0, \pi]$
  - RAAN $\Omega \in [0, 2\pi)$ (undefined / `0` with `is_equatorial = true` when $n / h < 10^{-12}$)
  - Argument of perigee $\omega \in [0, 2\pi)$ (falls back cleanly when circular or equatorial)
  - True anomaly $\nu \in [0, 2\pi)$ (flags `is_circular = true` when $e < 10^{-12}$)
  - Apoapsis $r_a = a(1 + e)$ (only when elliptical $e < 1$), periapsis $r_p = a(1 - e)$, period $T = 2\pi\sqrt{a^3/\mu}$ (only when elliptical)
- Inverse (`elements_to_state`): maps perifocal `(r_PQW, v_PQW)` to inertial `F_I` via $\mathbf{Q} = \mathbf{R}_z(\Omega)\mathbf{R}_x(i)\mathbf{R}_z(\omega)$.

---

## 6. C++20 Module Layout & API Contracts

```text
physics/
├── dynamics/
│   ├── translational_state.hpp   # State7, TranslationalState, TelemetrySnapshot, ConservationTag
│   └── orbital_elements.hpp      # OrbitalElements, state_to_elements, elements_to_state
├── gravity/
│   └── point_mass_gravity.hpp    # CentralBody (mu, min_radius_m), earth_j2000(), acceleration()
├── propulsion/
│   ├── engine.hpp                # EngineSpec (thrust_vac_n, isp_vac_s, throttle, dir_i), validate()
│   └── propellant_flow.hpp       # exhaust_velocity(), mass_flow_rate(), remaining_burn_time()
└── integrators/
    ├── rk4.hpp                   # rk4_step()
    └── rk45.hpp                  # Rk45Config, Rk45StepResult, rk45_step(), rk45_integrate()

simulation/
├── scenario.hpp                  # ScenarioConfig, BurnWindow, ExternalForcePulse
├── simulation_state.hpp          # SimStatus, SimulationSnapshot (read-only snapshot)
└── simulation_runner.hpp         # SimulationRunner (init, step, run_until, reset, snapshot)

tests/
├── analytical/
│   ├── test_inertial_coast.cpp
│   ├── test_kepler_orbit.cpp
│   ├── test_orbital_elements.cpp
│   └── test_tsiolkovsky.cpp
└── numerical/
    └── test_integrator_convergence.cpp
```

Strict contract: `SimulationRunner` owns solver state internally. External callers (future CLI/GUI/visualization) receive immutable `SimulationSnapshot` copies and cannot mutate internal integration buffers directly.

---

## 7. Tool-Verified Analytical Test Vectors

All reference numbers below were cross-verified in parallel with **Wolfram Cloud** (30-digit arbitrary precision) and **Python 3.14** (`float64`), agreeing to `>= 15` significant digits. Constants: `mu = 3.986004418e14 m³/s²`, `g_0 = 9.80665 m/s²`.

### Vector 1 — Earth LEO Circular Orbit (`r_0 = 6778137.0 m`, `mu = 3.986004418e14 m³/s²`)

- Initial state: `r = (6778137.0, 0, 0) m`, `v = (0, 7668.558175407055, 0) m/s`
- Period: `T = 5553.624271252228 s`
- Specific energy: `eps = -29403392.24480119 J/kg`
- Exact `t = T/4`: `r = (0, 6778137.0, 0) m`, `v = (-7668.558175407055, 0, 0) m/s`
- Pass criteria (RK45 default tolerances, 10 orbits):
  - Position error at `t = T` and `t = 10*T`: `<= 1.0 m` (relative `<= 1.5e-7`)
  - Velocity error: `<= 1e-3 m/s`
  - Relative `|Δeps / eps|` and `|Δh / h|`: `<= 1e-9`

### Vector 2 — Eccentric Orbit (`a = 26600000.0 m`, `e = 0.5`, start at perigee)

- `r_p = 13300000.0 m`, `r_a = 39900000.0 m`
- `v_p = 6704.844296858263 m/s`, `v_a = 2234.948098952754 m/s`
- Period: `T = 43175.10828214549 s`
- `h = 89174429148.21490 m²/s`, `eps = -7492489.507518797 J/kg`
- Exact state at `t = 0.25 * T` (`M = π/2`, `E = 2.020979938089770 rad`, Kepler residual `= 0` at 30 digits):
  - `r = (-24874480.85037647, 20741107.60743508, 0) m`
  - `v = (-2862.565529439801, -1198.081264410332, 0) m/s`
- Pass criteria (RK45):
  - State vector position error at `t = 0.25 * T` and `t = T`: `<= 1.0 m`
  - State vector velocity error: `<= 1e-3 m/s`
  - Relative `|Δeps / eps|` and `|Δh / h|`: `<= 1e-9`

### Vector 3 — Tsiolkovsky Constant-Thrust Vacuum Burn (`mu = 0`)

- Inputs: `m_dry = 1000.0 kg`, `m_prop0 = 500.0 kg`, `F = 10000.0 N` along `+X`, `I_sp = 320.0 s`, `r_0 = 0`, `v_0 = 0`
- Exact derived values:
  - `v_e = 3138.128 m/s`
  - `m_dot = 3.186613165556026 kg/s`
  - `t_burn = 156.9064 s`
  - `Δv = 1272.401408777258 m/s`
  - `x(t_burn) = 93096.5184068642 m` (closed-form integral of `v(t)`)
- Post-burn coast check: run extra `100.0 s` after flameout -> `m_prop == 0.0`, `v_x` unchanged to `<= 1e-12 m/s`, `x` advances by `Δv * 100.0` to `<= 1e-9 m`.
- Pass criteria (`t_burn` with flameout clipping):
  - `|v_x - Δv| <= 1e-6 m/s`
  - `|x - x(t_burn)| <= 1e-3 m`
  - `m_prop == 0.0` (never negative)

### Vector 4 — Inclined 3D Orbital Elements Round-Trip

- Elements: `a = 10000000.0 m`, `e = 0.2`, `i = 30°`, `Ω = 40°`, `ω = 50°`, `ν = 60°`
- Exact inertial state (`F_I`):
  - `r = (-6851796.624806373, 3521968.417988442, 4100476.890702146) m`
  - `v = (-4629.021525189739, -5439.215201064628, -687.741314015820) m/s`
- Pass criteria:
  - `elements_to_state` matches reference `r` to `<= 1e-6 m` and `v` to `<= 1e-9 m/s`.
  - `state_to_elements` recovers `a, e, i, Ω, ω, ν` to `<= 1e-11` (relative for `a`, absolute for angles/eccentricity).

### Vector 5 — RK4 Convergence Order (`test_integrator_convergence`)

- Propagate Vector 1 for 1 orbit at `dt = {20.0, 10.0, 5.0, 2.5} s`.
- Compute error ratio `R = err(dt) / err(dt / 2)`.
- Pass criterion: `14.5 <= R <= 17.5` (expected theoretical ratio `2^4 = 16.0`), confirming genuine 4th-order accuracy.

### Vector 6 — Inertial Coast & Zero-Thrust Cutoff

- `mu = 0`, `F = 0`, `r_0 = (1000, -2000, 3000) m`, `v_0 = (15.5, -4.2, 8.8) m/s`, `t = 10000.0 s`:
  - `||r(t) - (r_0 + v_0 * t)|| <= 1e-9 m`, `||v(t) - v_0|| <= 1e-12 m/s`.
  - Conservation tags: `linear_momentum`, `angular_momentum`, `orbital_specific_energy`, `total_mechanical_energy` all tagged `conserved_check`.

---

## 8. Phase 1 Definition of Done

1. All modules listed in Section 6 build cleanly with zero Qt/OCCT/Basilisk dependencies.
2. All 6 analytical/numerical tests in Section 7 pass locally and across `windows-msvc`, `linux-gcc`, `linux-clang`, and `linux-sanitizers` CI.
3. Singularity/impact abort, `max_steps` bound, `h_min` underflow abort, negative/NaN parameter rejection, and exact flameout clipping are covered by tests.
4. Identical scenario configs produce identical final states (determinism test).
