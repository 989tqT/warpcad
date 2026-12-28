# warpCAD Phase 2 Specification — Spacecraft Assembly Mass Properties & 6-DOF Dynamics

- Status: Draft v0.2 (revised — Blockers A, B, C resolved; ready for vertical-slice implementation)
- Prerequisite: Phase 1 frozen at commit `2ac8069` (5/5 remote CI checks passing, 8/8 `CTest` targets)
- Scope: headless C++20 assembly-driven mass properties + coupled 6-DOF rigid-body translational/rotational dynamics with augmented per-tank state. Zero GUI, Qt, Open CASCADE, or 3D rendering dependencies.
- Backward-compatibility rule: Phase 1 `State7` and `SimulationRunner` remain completely intact and independently callable.
- Normative parent docs: [SPEC-v0.1.md](SPEC-v0.1.md), [PHYSICS-CONVENTIONS.md](PHYSICS-CONVENTIONS.md), [PHASE1-SPEC.md](PHASE1-SPEC.md).

---

## 1. Phase 2 Scope & Non-Goals

Included:
- `cad/assembly`: lightweight hierarchical spacecraft assembly model connecting validated project components (`F_S` placement, dry mass, local inertia, propellant tanks, body-mounted thrusters) to live `MassProperties` computation.
- Propellant tank fill-model evaluators:
  - `fixed_centroid_lumped`: mass & inertia scale linearly with fill fraction $f \in [0, 1]$, fixed CoM at tank center (explicitly labeled as a lumped approximation — not liquid draining physics).
  - `axial_settled`: prescribed uniform-density cylinder fill starting from a designated base along the declared local axis (`fill_height = f * L`). **Does not** compute fluid equilibrium under arbitrary acceleration or gravity.
- Body-mounted thruster specification (`position_in_s`, `direction_in_s`, `max_thrust_vac_n`, `isp_vac_s`, `throttle`, `linked_tank_index`), computing lever-arm torque $\vec\tau_B = (\vec r_{t,S} - \vec r_{\mathrm{cm},S}) \times \vec F_{t,B}$ in `F_CM`.
- Coupled 6-DOF augmented state vector of dimension `13 + N_tanks` (`[r_CM_I, v_CM_I, q_BI, ω_B, m_1, ..., m_N]`).
- Two explicitly separated rotational dynamics modes: `constant_inertia` and `quasi_static_inertia`.
- Dedicated `RigidBodyRunner` (separate from Phase 1 `SimulationRunner`) exposing immutable `RigidBodySnapshot` values including reconstructed structural CAD datum (`r_S,I`, `v_S,I`).

Explicit non-goals for Phase 2:
- Fluid sloshing, equilibrium meniscus under lateral acceleration, ullage gas dynamics, or valve/feed-line pressure drops.
- Complete open-system variable-mass rotational control-volume dynamics ($\dot{\mathbf{I}}_{\mathrm{cm}}\vec\omega_B$ + ejected-mass angular-momentum flux / jet-damping terms — deferred to **Phase 4**).
- Atmospheric drag, solar radiation pressure, magnetic torque, gravity-gradient torque, reaction wheels (Phase 4).
- Open CASCADE B-Rep geometry import, Qt GUI, or 3D viewport.

Also logged from Phase 1 review (minor API backlog, non-blocking):
- Add sensible upper-bound check on `state_to_elements(..., tol)` (e.g., `tol < 1e-3`) before promoting orbital-element conversion as a stable external API.

---

## 2. Spacecraft Assembly & Mass-Property Pipeline

```text
Validated Project Components (F_S transforms, dry mass, tanks, thrusters)
  + Trial Per-Tank Masses [m_1, ..., m_N] (from integrator stage state)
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

Prescribed geometric approximation: right circular cylinder of total propellant mass $m_{\mathrm{full}}$, radius $R$, length $L$, local symmetry axis $+z$ centered at `z = 0` (designated base at `z = -L/2`):

- Fill fraction $f = m_i / m_{\mathrm{full}} \in [0, 1]$ -> fluid height $h = f L$.
- Local tank fluid CoM along $+z$: $z_{\mathrm{cm}}(f) = -\frac{L}{2} + \frac{f L}{2}$.
- Local tank fluid inertia about $z_{\mathrm{cm}}(f)$:
  $$I_{zz} = \frac{1}{2} m_i R^2, \qquad I_{xx} = I_{yy} = \frac{1}{12} m_i \left(3 R^2 + (f L)^2\right)$$
- For $f = 0$: $m_i = 0$ and tank fluid inertia is identically zero.
- Limitation: assumes uniform liquid density packed flat against the designated base regardless of actual spacecraft acceleration or tumble.

---

## 3. Coupled 6-DOF Augmented State & Equations of Motion

### 3.1 Augmented State Vector (`dim = 13 + N_tanks`)

All values IEEE-754 `double` (`float64`), SI units:

```text
y(t) = [ r_cm_x, r_cm_y, r_cm_z,   // instantaneous CoM position in F_I (m)
         v_cm_x, v_cm_y, v_cm_z,   // instantaneous CoM velocity in F_I (m/s)
         q_w, q_x, q_y, q_z,       // scalar-first unit quaternion q_BI (body -> inertial)
         w_x, w_y, w_z,            // angular velocity omega_B in F_CM (rad/s)
         m_1, ..., m_N ]           // per-tank propellant mass (kg), N = number of tanks
```

Derived aggregate quantities at every RK45 trial stage (never held as mutable side state outside `y`):
- Aggregate propellant mass: $m_{\mathrm{prop}} = \sum_{i=1}^{N} m_i$
- Total mass: $m = m_{\mathrm{dry}} + \sum_{i=1}^{N} m_i$
- Assembly CoM $\vec r_{\mathrm{cm},S}(m_1,\dots,m_N)$ and inertia $\mathbf{I}_{\mathrm{cm}}(m_1,\dots,m_N)$
- Structural CAD datum reconstruction for display/telemetry (with $\dot{\vec r}_{\mathrm{cm},S} = 0$ when mass is constant or approximated via finite-difference/analytical derivative when moving):
  $$\vec r_{S,I} = \vec r_{\mathrm{CM},I} - \mathbf{R}_{BI}\vec r_{\mathrm{cm},S}$$
  $$\vec v_{S,I} = \vec v_{\mathrm{CM},I} - \mathbf{R}_{BI}\left(\vec\omega_B \times \vec r_{\mathrm{cm},S} + \dot{\vec r}_{\mathrm{cm},S}\right)$$

### 3.2 Translational Equations (Instantaneous CoM in `F_I`)

$$\dot{\vec r}_{\mathrm{CM},I} = \vec v_{\mathrm{CM},I}$$

$$\dot{\vec v}_{\mathrm{CM},I} = \vec a_{\mathrm{grav}}(\vec r_{\mathrm{CM},I}) + \frac{q_{BI}(\sum_k \vec F_{k,B}) + \vec F_{\mathrm{ext},I}}{m_{\mathrm{dry}} + \sum_{i=1}^N m_i}$$

### 3.3 Per-Tank Propellant Equations

$$\dot m_i = -\sum_{k \in \text{engines}(i)} \frac{\|\vec F_{k,B}\|}{I_{\mathrm{sp},k}\, g_0}$$

Independent tank depletion event detection:
- For each tank $i$ with $\dot m_i < 0$, compute `dt_dep_i = m_i / (-m_dot_i)`.
- Runner splits integration at `min(dt_dep_i)` across all active tanks, sets that tank's `m_i = 0.0` at the exact event boundary, marks connected engine(s) flameout, and starts a fresh smooth RK45 segment. Unclipped negative `m_i` aborts with `SimStatus::NumericalError`.
- Authoritative propulsion ownership: `cad::ThrusterMount` owns `max_thrust_vac_n`, `isp_vac_s`, and `linked_tank_index` (propagated into `ResolvedThruster`). Optional scenario `thruster_max_thrust_vac_n` overrides are rejected unless matching the authoritative mount value.
- One-sided depletion event semantics: integrate the pre-depletion smooth segment using a **bounded one-sided backoff approximation** (`t_int_end = t_s + (t_dep - t_s) * (1 - 1e-13)`) to keep accumulated float64 tank masses strictly `>= 0` at every RK45 trial stage (`enforce_non_negative_tanks = true`), then advance simulation clock `t_s` to `t_dep`, set depleted tank(s) to exact `0.0`, and start a fresh segment with connected engine(s) flamed out. Note: non-depleting states are left at `t_int_end` (error bounded by `O(1e-13 * dt_burn)`), so this is a bounded approximation, not an exact full-state transition to `t_dep`.
- Analytical moving-CoM derivative for `axial_settled` tanks ($\dot z_i = \frac{L_i}{2 m_{i,\mathrm{full}}}\dot m_i$, no finite differences) feeds `reconstruct_structural_datum()`.

### 3.4 Rotational Dynamics Modes (Explicitly Separated)

Quaternion kinematics (both modes, `q_BI` scalar-first):

$$\dot q_{BI} = \frac{1}{2}\, q_{BI} \otimes \begin{bmatrix} 0 \\ \vec\omega_B \end{bmatrix}$$

| `RotationalMode` | Equation Used in `F_CM` | Physical Validity & Telemetry Tag |
| --- | --- | --- |
| `constant_inertia` | $\mathbf{I}_{\mathrm{cm}}\,\dot{\vec\omega}_B = \sum \vec\tau_B - \vec\omega_B \times (\mathbf{I}_{\mathrm{cm}}\,\vec\omega_B)$ (enforces $\dot m_i = 0$ or fixed inertia) | Exact rigid-body dynamics; eligible for `conserved_check` on `T_rot` and `L_I` when torque-free |
| `quasi_static_inertia` | Same Euler form evaluated with instantaneous $\mathbf{I}_{\mathrm{cm}}(m_1,\dots,m_N)$ and $\vec r_{\mathrm{cm},S}(m_1,\dots,m_N)$ at each stage | **Explicit approximation**: omits $\dot{\mathbf{I}}_{\mathrm{cm}}\vec\omega_B$ and ejected-mass angular-momentum flux (jet damping). Rotational conservation telemetry is always tagged `diagnostic_only` |

Full open-system variable-mass rotational control-volume balance ($\dot{\mathbf{I}}_{\mathrm{cm}}\vec\omega_B$ + Coriolis/jet-damping flux terms) is **deferred to Phase 4**.

Thruster torque about instantaneous CoM:

$$\vec\tau_B = \sum_k (\vec r_{k,S} - \vec r_{\mathrm{cm},S}) \times \vec F_{k,B}$$

Quaternion normalization & guards:
- Re-normalize `q_BI` after each accepted step only when finite and `||q|| >= 1e-12`; record cumulative pre-normalization norm drift `max | ||q|| - 1 |` inside `RigidBodySnapshot`.
- Abort with `SimStatus::NumericalError` on non-finite state, singular/non-PSD `I_cm`, or `||q|| < 1e-12`.

---

## 4. Conservation Telemetry (6-DOF)

| Quantity | Formula | `conserved_check` Condition |
| --- | --- | --- |
| `linear_momentum` | $m \vec v_{\mathrm{CM},I}$ | Zero gravity & zero external/thrust forces |
| `orbital_angular_momentum` | $\vec r_{\mathrm{CM},I} \times (m \vec v_{\mathrm{CM},I})$ | Central force only, zero thrust/external forces |
| `spin_angular_momentum_inertial` | $\mathbf{R}_{BI} \mathbf{I}_{\mathrm{cm}} \vec\omega_B$ | `constant_inertia` AND torque-free about `F_CM` |
| `rotational_kinetic_energy` | $\frac{1}{2} \vec\omega_B^T \mathbf{I}_{\mathrm{cm}} \vec\omega_B$ | `constant_inertia` AND torque-free |
| `orbital_specific_energy` | $\frac{1}{2} v_{\mathrm{CM}}^2 - \mu / r_{\mathrm{CM}}$ | Static central 2-body gravity only |

Under `quasi_static_inertia` with active propellant drain, `spin_angular_momentum_inertial` and `rotational_kinetic_energy` are strictly `diagnostic_only`.

---

## 5. Vertical-Slice Implementation Plan

Do not implement all slices simultaneously. Verify each slice independently before advancing:

- **Phase 2A** — `cad/assembly/component_node.hpp`, `cad/assembly/spacecraft_assembly.hpp`: hierarchical component transforms, `fixed_centroid_lumped` & `axial_settled` tanks, live mass/CoM/inertia, thruster lever arms, structural datum reconstruction helper.
- **Phase 2B** — `physics/dynamics/rigid_body_state.hpp`, `physics/integrators/rigid_body_rk45.hpp`: `AugmentedState` (`13 + N_tanks`), quaternion kinematics, norm-drift metric, `constant_inertia` torque-free propagation.
- **Phase 2C** — `physics/propulsion/body_thruster.hpp`, `simulation/rigid_body_runner.hpp`: body-mounted thrusters, lever-arm torques, coupled translation + rotation, immutable `RigidBodySnapshot`.
- **Phase 2D** — Per-tank augmented integration, independent tank depletion splitting, and `quasi_static_inertia` mode with explicit approximation tagging.

Phase 1 `State7` and `SimulationRunner` remain completely untouched throughout Phases 2A–2D.

---

## 6. Tool-Verified Analytical & Regression Test Vectors

Reference values for Vectors A–C cross-verified in parallel with **Wolfram Cloud** (18-digit precision) and **Python 3.14** (`float64`).

### Vector A — Axisymmetric Torque-Free Precession (`constant_inertia`)

- `I = diag(200, 200, 100) kg·m²`, `ω_0 = (0.1, 0.0, 1.0) rad/s`, `q_0 = [1, 0, 0, 0]`, zero torque
- Precession parameter: `λ = ((I_z - I_t) / I_t) * ω_z = -0.5 rad/s`
- Exact `t = 10.0 s`: `ω_x = 0.028366218546323 rad/s`, `ω_y = 0.095892427466314 rad/s`, `ω_z = 1.0 rad/s`
- Invariants: `T_rot = 51.0 J`, `||L_I|| = 101.9803902718557 kg·m²/s`
- Pass criteria (`rtol = 1e-11`): `||ω(10) - ω_exact|| <= 1e-9 rad/s`, `|ΔT_rot / T_rot| <= 1e-10`, `||L_I(10) - L_I(0)|| / ||L_I(0)|| <= 1e-10`, max pre-normalization `| ||q|| - 1 | <= 1e-9`, and `q` vs `-q` double-cover attitude error checked.

### Vector B — Off-Axis Thruster Torque (`constant_inertia`)

- `I = diag(100, 200, 300) kg·m²`, `r_cm = (0, 0, 1) m`, `r_t = (0, 2, -3) m` -> lever arm `(0, 2, -4) m`
- `F_B = (100, 0, 0) N`, `ω_0 = 0`
- Exact `τ_B = (0, -400, -200) N·m`, `α_B(0) = (0, -2.0, -0.666666666666667) rad/s²`

### Vector C — `axial_settled` Cylinder Tank Shift

- Dry hull at `F_S` origin: `m_dry = 100 kg`, `I_dry = diag(50, 50, 40) kg·m²`
- Tank along `+z`, centered at origin: `m_full = 200 kg`, `R = 1 m`, `L = 4 m` (base `z = -2 m`)

| Fill `f` | `m_total (kg)` | `z_cm (m)` | `I_xx = I_yy (kg·m²)` | `I_zz (kg·m²)` |
| --- | --- | --- | --- | --- |
| `1.0` | `300.0` | `0.0` | `366.666666666667` | `140.0` |
| `0.5` | `200.0` | `-0.5` | `158.333333333333` | `90.0` |
| `0.0` | `100.0` | `0.0` | `50.0` | `40.0` |

### Vector D — Coupled 6-DOF Asymmetric Tumble + Free-Fall Orbit (`constant_inertia`)

- `I = diag(100, 200, 300) kg·m²`, `ω_0 = (0.3, 0.2, 0.5) rad/s` in Earth LEO circular orbit (`r = 6778137 m`), zero thrust.
- Verify simultaneous conservation of orbital `ε`, orbital `h`, spin `T_rot`, and inertial spin vector `L_I` (`<= 1e-9` relative over 1 orbit at `rtol = 1e-12`).

### Vector E — Two Independently Draining Asymmetric Tanks (`quasi_static_inertia`)

- Tank A at `(+2, 0, 0) m` (`100 kg` full), Tank B at `(-2, 0, 0) m` (`100 kg` full), symmetric dry hull at origin.
- Configuration 1: `(A=100, B=50)` -> `m_prop = 150 kg`, `x_cm > 0`.
- Configuration 2: `(A=50, B=100)` -> `m_prop = 150 kg`, `x_cm < 0` (exact mirror sign!).
- Verify draining only Tank A to depletion triggers independent flameout on Engine A while Tank B remains full and Engine B continues firing cleanly, and `RigidBodySnapshot` tags rotational conservation as `diagnostic_only`.

### Vector F — Structural Datum Reconstruction

- Verify `r_S,I = r_CM,I - R_BI r_cm,S` and `v_S,I = v_CM,I - R_BI (ω_B × r_cm,S)` under non-zero attitude `q_BI`, non-zero CoM offset, and non-zero angular velocity `ω_B`.

---

## 7. Phase 2 Definition of Done

1. Phase 1 `State7` API and all 8 existing `CTest` targets remain untouched and green.
2. `cad/assembly` evaluates both tank models and thruster lever arms with overflow/non-finite fail-closed checks.
3. Augmented `13 + N_tanks` state passes Vectors A–F, quaternion norm-drift checks, double-cover checks, and independent per-tank depletion.
4. `quasi_static_inertia` never tags rotational conservation metrics as `conserved_check`.
5. All CI jobs (`windows-msvc`, `linux-gcc`, `linux-clang`, `linux-sanitizers`, `docs-check`) pass.
