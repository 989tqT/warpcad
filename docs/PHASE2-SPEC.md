# warpCAD Phase 2 Specification — Spacecraft Assembly Mass Properties & 6-DOF Dynamics

- Status: Draft v0.1 (planning baseline)
- Prerequisite: Phase 1 frozen at commit `2ac8069` (5/5 remote CI checks passing, 8/8 `CTest` targets)
- Scope: headless C++20 assembly-driven mass properties + coupled 6-DOF rigid-body translational/rotational dynamics. Zero GUI, Qt, Open CASCADE, or 3D rendering dependencies.
- Backward-compatibility rule: Phase 1 `State7` and `SimulationRunner` remain completely intact and independently callable.
- Normative parent docs: [SPEC-v0.1.md](SPEC-v0.1.md), [PHYSICS-CONVENTIONS.md](PHYSICS-CONVENTIONS.md), [PHASE1-SPEC.md](PHASE1-SPEC.md).

---

## 1. Phase 2 Scope & Non-Goals

Included:
- `cad/assembly`: lightweight hierarchical spacecraft assembly model connecting validated project components (`F_S` placement, dry mass, local inertia, propellant tank definitions, body-mounted thrusters) to live `MassProperties` computation.
- Propellant tank fill-model evaluators:
  - `fixed_centroid_lumped`: mass & inertia scale linearly with fill fraction $f \in [0, 1]$, fixed CoM at tank center (explicitly labeled as a lumped approximation — not liquid draining physics).
  - `axial_settled`: right circular cylinder tank filling from base along declared local axis (`fill_height = f * L`), shifting tank CoM and axial/transverse inertia analytically.
- Body-mounted thruster specification (`position_in_s`, `direction_in_s`, `max_thrust_vac_n`, `isp_vac_s`, `throttle`, linked `tank_id`), transforming automatically to lever-arm torque $\vec\tau_B = (\vec r_{t,S} - \vec r_{\mathrm{cm}}) \times \vec F_{t,B}$ in `F_CM`.
- Coupled 6-DOF state vector `State14` and Euler rotational dynamics integrated with unit Hamilton quaternion `q_BI`.
- Dedicated `RigidBodyRunner` (separate from Phase 1 `SimulationRunner`) exposing immutable `RigidBodySnapshot` values.
- Analytical rigid-body, lever-arm, tank-shift, and conservation tests.

Explicit non-goals for Phase 2:
- Fluid sloshing, ullage gas dynamics, or valve/feed-line pressure drop simulation.
- Jet-damping / ejected-mass angular-momentum flux control-volume terms (rotational variable-mass coupling is disclosed explicitly as `quasi_static_inertia` until Phase 4+).
- Atmospheric drag, solar radiation pressure, magnetic torque, gravity-gradient torque, reaction wheels (deferred to Phase 4).
- Open CASCADE B-Rep geometry import, Qt GUI, or 3D viewport.

Also logged from Phase 1 review (minor API backlog, non-blocking):
- Add sensible upper bound check on `state_to_elements(..., tol)` (e.g., `tol < 1e-3`) before promoting orbital-element conversion as a stable external API.

---

## 2. Spacecraft Assembly & Mass-Property Pipeline

```text
Validated Project Components (F_S transforms, dry mass, tanks, thrusters)
  -> Evaluate Tank Fill Models (fixed_centroid_lumped | axial_settled)
  -> Combine via Parallel-Axis Theorem (combine_mass_properties)
  -> Output AssemblyMassState { total_mass_kg, com_in_s_m, inertia_cm_kg_m2 }
  -> Compute Thruster Lever Arms (r_t_cm = r_t_s - com_in_s_m)
```

Invariants:
- Component transforms live in structural frame `F_S` (`position_in_s`, scalar-first unit `q_S_from_local`).
- Assembly `com_in_s` links `F_S` and instantaneous `F_CM` per [PHYSICS-CONVENTIONS.md](PHYSICS-CONVENTIONS.md) Section 2.
- Every tank fill change recomputes `total_mass_kg`, `com_in_s_m`, and `inertia_cm_kg_m2` in `float64`; invalid/non-finite/overflowing tensors fail closed immediately.
- Dry mass of the spacecraft assembly must be strictly `> 0`.

### 2.1 `axial_settled` Cylinder Tank Formula

Right circular cylinder of total propellant mass $m_{\mathrm{full}}$, radius $R$, length $L$, local symmetry axis $+z$ centered at `z = 0` (base at `z = -L/2`):

- Fill fraction $f \in [0, 1]$ -> fluid mass $m_p = f m_{\mathrm{full}}$, fluid height $h = f L$.
- Local tank fluid CoM along $+z$: $z_{\mathrm{cm}}(f) = -\frac{L}{2} + \frac{f L}{2}$.
- Local tank fluid inertia about $z_{\mathrm{cm}}(f)$:
  $$I_{zz} = \frac{1}{2} m_p R^2, \qquad I_{xx} = I_{yy} = \frac{1}{12} m_p \left(3 R^2 + (f L)^2\right)$$
- For $f = 0$: $m_p = 0$ and tank fluid inertia is identically zero.

---

## 3. Coupled 6-DOF State Vector & Equations of Motion

### 3.1 State Representation (`State14`)

All values IEEE-754 `double` (`float64`), SI units:

```text
y(t) = [ r_x, r_y, r_z,        // position in F_I (m)
         v_x, v_y, v_z,        // velocity in F_I (m/s)
         q_w, q_x, q_y, q_z,   // scalar-first unit quaternion q_BI (body -> inertial)
         w_x, w_y, w_z,        // angular velocity omega_B in F_CM (rad/s)
         m_prop ]              // scalar propellant pool mass (kg)
```

Note: multi-tank individual tracking is managed deterministically inside `RigidBodyRunner` alongside `m_prop` depletion, with explicit segment splitting at burn windows and exact flameout.

### 3.2 Translational Equations (in `F_I`)

$$\dot{\vec r}_I = \vec v_I$$

$$\dot{\vec v}_I = \vec a_{\mathrm{grav}}(\vec r_I) + \frac{q_{BI}(\vec F_{\mathrm{thrust}, B}) + \vec F_{\mathrm{ext}, I}}{m_{\mathrm{dry}} + m_{\mathrm{prop}}}$$

### 3.3 Rotational Equations (in `F_CM`)

$$\dot q_{BI} = \frac{1}{2}\, q_{BI} \otimes \begin{bmatrix} 0 \\ \vec\omega_B \end{bmatrix}$$

$$\mathbf{I}_{\mathrm{cm}}\,\dot{\vec\omega}_B = \sum \vec\tau_B - \vec\omega_B \times (\mathbf{I}_{\mathrm{cm}}\,\vec\omega_B)$$

where thruster torque about instantaneous CoM is:

$$\vec\tau_B = \sum_k (\vec r_{k,S} - \vec r_{\mathrm{cm}}) \times \vec F_{k,B}$$

Explicit variable-mass rotational caveat:
- Phase 2 verifies **exact constant-inertia rigid-body dynamics** first.
- During active burns with depleting tanks, `mode = quasi_static_inertia` updates $m$, $\vec r_{\mathrm{cm}}$, and $\mathbf{I}_{\mathrm{cm}}$ from the assembly without adding ejected-mass jet-damping / Coriolis control-volume terms. This approximation must be flagged explicitly in `RigidBodySnapshot` telemetry and never advertised as full variable-mass jet-damping physics.

Quaternion normalization & guards:
- Re-normalize `q_BI` after each accepted step only when finite and `||q|| >= 1e-12`; record cumulative norm drift as a diagnostic metric.
- Abort with `SimStatus::NumericalError` on non-finite state, singular/non-PSD `I_cm`, or `||q|| < 1e-12`.

---

## 4. Conservation Telemetry (6-DOF)

| Quantity | Formula | `conserved_check` Condition |
| --- | --- | --- |
| `linear_momentum` | $m \vec v_I$ | Zero gravity & zero external/thrust forces |
| `angular_momentum_inertial` | $\mathbf{R}_{BI} \mathbf{I}_{\mathrm{cm}} \vec\omega_B$ (spin) / $\vec r_I \times (m \vec v_I)$ (orbital) | Torque-free about `F_CM` (spin) / central force (orbital) |
| `rotational_kinetic_energy` | $\frac{1}{2} \vec\omega_B^T \mathbf{I}_{\mathrm{cm}} \vec\omega_B$ | Torque-free, constant-inertia rigid body |
| `orbital_specific_energy` | $\frac{1}{2} v^2 - \mu / r$ | Static central 2-body gravity only |

---

## 5. Planned Module Layout (No Empty Stubs Before Coding)

```text
cad/
└── assembly/
    ├── component_node.hpp     # tank spec, thruster spec, structural node
    └── spacecraft_assembly.hpp# live mass, CoM, inertia, thruster lever arms

physics/
├── dynamics/
│   └── rigid_body_state.hpp   # State14, RigidBodyTelemetry, RotationalMode
├── propulsion/
│   └── body_thruster.hpp      # body-frame thrust -> force + torque about CoM
└── integrators/
    └── rigid_body_rk45.hpp    # generic or State14 Dormand-Prince RK45 + q norm check

simulation/
└── rigid_body_runner.hpp      # coupled 6-DOF runner, immutable RigidBodySnapshot

tests/
├── analytical/
│   ├── test_assembly_mass_shift.cpp
│   └── test_rigid_body_6dof.cpp
└── numerical/
    └── test_rigid_body_convergence.cpp
```

Consider templating `rk45_integrate` over a small state-traits interface (or adding a clean `State14` specialization) **without changing Phase 1 `State7` call signatures**.

---

## 6. Tool-Verified Analytical Test Vectors

All values cross-verified in parallel with **Wolfram Cloud** (18-digit precision) and **Python 3.14** (`float64`).

### Vector A — Axisymmetric Torque-Free Precession (Exact Closed Form)

- Constant principal inertia: `I = diag(200, 200, 100) kg·m²` (`I_t = 200`, `I_z = 100`)
- Initial body rate: `ω_0 = (0.1, 0.0, 1.0) rad/s`, `q_0 = [1, 0, 0, 0]`, zero torque
- Precession parameter: `λ = ((I_z - I_t) / I_t) * ω_z = -0.5 rad/s`
- Exact `t = 10.0 s`:
  - `ω_x(10) = 0.028366218546323 rad/s`
  - `ω_y(10) = 0.095892427466314 rad/s`
  - `ω_z(10) = 1.0 rad/s`
- Conserved invariants:
  - `T_rot = 51.0 J`
  - `||L_I|| = 101.9803902718557 kg·m²/s`
- Pass criteria (RK45 `rtol = 1e-11`):
  - `||ω(10) - ω_exact|| <= 1e-9 rad/s`
  - `|ΔT_rot / T_rot| <= 1e-10`
  - `||L_I(10) - L_I(0)|| / ||L_I(0)|| <= 1e-10` (checks vector direction in `F_I`, not magnitude alone!)

### Vector B — Off-Axis Thruster Torque (Instantaneous & Short Burn)

- Principal inertia: `I = diag(100, 200, 300) kg·m²`
- CoM in `F_S`: `r_cm = (0, 0, 1) m`; thruster mount: `r_t = (0, 2, -3) m` -> lever arm `(0, 2, -4) m`
- Body thrust: `F_B = (100, 0, 0) N`, `ω_0 = 0`
- Exact torque & initial angular acceleration:
  - `τ_B = (0, -400, -200) N·m`
  - `α_B(0) = (0, -2.0, -0.666666666666667) rad/s²`
- Pass criteria: torque matches identically (`<= 1e-12 N·m`); instantaneous `α_B` matches (`<= 1e-12 rad/s²`).

### Vector C — `axial_settled` Cylindrical Tank CoM & Inertia Shift

- Dry hull at `F_S` origin: `m_dry = 100 kg`, `I_dry = diag(50, 50, 40) kg·m²`
- Tank along `+z`, centered at origin: `m_full = 200 kg`, `R = 1 m`, `L = 4 m` (base at `z = -2 m`)
- Verified system states:

| Fill `f` | `m_total (kg)` | `z_cm (m)` | `I_xx = I_yy (kg·m²)` | `I_zz (kg·m²)` |
| --- | --- | --- | --- | --- |
| `1.0` | `300.0` | `0.0` | `366.666666666667` | `140.0` |
| `0.5` | `200.0` | `-0.5` | `158.333333333333` | `90.0` |
| `0.0` | `100.0` | `0.0` | `50.0` | `40.0` |

- Pass criteria: exact match within `1e-11` across all three fill levels.

### Vector D — Coupled 6-DOF Asymmetric Tumble + Free-Fall Orbit

- Asymmetric inertia `I = diag(100, 200, 300) kg·m²`, initial `ω_0 = (0.3, 0.2, 0.5) rad/s` in Earth LEO circular orbit (`r = 6778137 m`), zero thrust.
- Verify simultaneous conservation of orbital `ε`, orbital `h`, spin `T_rot`, and inertial spin vector `L_I` (`<= 1e-9` relative over 1 orbit at `rtol = 1e-11`) — proves translation and rotation do not cross-corrupt.

---

## 7. Phase 2 Definition of Done

1. Phase 1 `State7` API and all 8 existing `CTest` targets remain untouched and green.
2. Assembly `MassProperties` pipeline connects components, `fixed_centroid_lumped` and `axial_settled` tanks, and body-mounted thrusters with zero non-finite/overflow leaks.
3. Coupled 6-DOF solver passes Vectors A–D and explicit `quasi_static_inertia` tagging checks.
4. All CI jobs (`windows-msvc`, `linux-gcc`, `linux-clang`, `linux-sanitizers`, `docs-check`) pass.
