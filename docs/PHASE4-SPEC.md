# warpCAD Phase 4 Specification — Variable-Mass Rotational Control-Volume Dynamics, Actuators & Environmental Perturbations

- Status: Accepted & Implemented v0.1 (closed at commit `d11d479`; 5/5 remote CI checks passing, 20/20 `CTest` targets)
- Prerequisite: Phase 3 formally closed at commit `4148fe3` (5/5 remote CI checks passing, 16/16 `CTest` targets)
- Scope: headless C++20 open-system variable-mass rotational control-volume dynamics (jet damping & inertia-rate terms), reaction wheel assembly (RWA) angular-momentum exchange, PD quaternion-error attitude control, RCS thruster-group allocation, atmospheric drag, solar radiation pressure (SRP) with cylindrical shadow, and gravity-gradient torque. Zero GUI, Qt, Open CASCADE, or 3D rendering dependencies.
- Compatibility rule: Phase 1 (`State7`, `SimulationRunner`), Phase 2 (`SpacecraftAssembly`, `AugmentedState`, `RigidBodyRunner`), and Phase 3 (`SplitEpoch`, `IEphemerisProvider`, `multi_body_gravity.hpp`, `PrescribedMultiBodyRunner`, `ClosedNBodyRunner`) APIs and tests remain intact.
- Normative parent docs: [SPEC-v0.1.md](SPEC-v0.1.md), [PHYSICS-CONVENTIONS.md](PHYSICS-CONVENTIONS.md), [PHASE2-SPEC.md](PHASE2-SPEC.md), [PHASE3-SPEC.md](PHASE3-SPEC.md).

---

## 1. Phase 4 Scope & Explicit Non-Goals

Included:
- Open-system variable-mass rotational control-volume dynamics mode (`ControlVolumeVariableMass`) alongside Phase 2's `ConstantInertia` and `QuasiStaticInertia` modes.
- Explicit nozzle exit geometry (`exit_pos_in_s_m`, `exit_axis_in_s`, `exit_radius_m`) and finite-area uniform circular exit-plane tensor $\mathbf{J}_{\mathrm{nozzle},k}$ (reducing to explicitly labeled point-exit $\mathbf{J}_{\mathrm{point},k}$ when `exit_radius_m == 0`) separated from propellant tank inertia rate $\dot{\mathbf{I}}_{\mathrm{cm},B}$.
- Reaction wheel assembly (RWA) state augmentation (`h_w_i` wheel angular momentum along declared spin axes) with torque-rate and momentum-saturation clamps.
- Attitude control modes: open-loop torque, PD shortest-arc quaternion-error tracking (handling `q` / `-q` double cover), and torque saturation.
- RCS thruster-group wrench allocation (deterministic mapping from commanded body torque to active RCS mounts, clamped to `[0, 1]` throttle).
- Environmental perturbations with explicit regime-of-validity guards and separate conservation tagging:
  - Exponential atmospheric drag with co-rotating planet atmosphere and hard vacuum altitude cutoff.
  - Cannonball solar radiation pressure (SRP) using IAU 2015 `S_0 = 1361.0 W/m²` and cylindrical occultation check.
  - Gravity-gradient torque $\boldsymbol\tau_{gg,B}$.

Explicit non-goals for Phase 4:
- Liquid propellant sloshing, capillary/surface-tension meniscus dynamics, or internal tank swirl ($\mathbf{h}_{\mathrm{rel}} \ne 0$).
- Non-spherical Earth harmonics (`J_2`..`J_n`), NRLMSISE-00 / JB2008 solar-flux atmospheric models, penumbra SRP shading, magnetorquers, or flexible-body structural modes.
- GUI, 3D viewport, Open CASCADE B-Rep import, thermal balance, electrical power budgets, or scripting (Phase 5).

---

## 2. Open-System Variable-Mass Rotational Control-Volume Equation

### 2.1 Sign Convention & Normative Body-Frame Balance (`F_CM`)

Define both mass-rate symbols explicitly and keep them fixed across Phase 4:
- **Body propellant mass derivative:** $\dot m_k \le 0$ (`kg/s`, negative while burning).
- **Positive mass outflow rate:** $\dot m_{e,k} = -\dot m_k = \|\vec F_{k,B}\| / (I_{\mathrm{sp},k} g_0) \ge 0$ (`kg/s`, positive while burning).
- **Inertia-tensor rate $\dot{\mathbf{I}}_{\mathrm{cm},B}$:** time derivative of the inertia tensor about the **instantaneous CoM**, expressed strictly in **body coordinates `F_CM`** (`kg·m²/s`), **not** the inertial derivative (the $\vec\omega_B \times (\mathbf{I}_{\mathrm{cm},B}\vec\omega_B)$ term captures frame rotation).
- **Nozzle exit tensor $\mathbf{J}_{\mathrm{nozzle},k}$:** positive semidefinite second-moment tensor (`m²`, so $\dot m_{e,k}\mathbf{J}_{\mathrm{nozzle},k}$ has units `kg·m²/s`) about the **instantaneous CoM**, expressed in `F_CM`.

Apply angular-momentum balance (Reynolds Transport Theorem) to the open control volume $\Omega(t)$ enclosing the spacecraft instantaneously centered at $\vec r_{\mathrm{cm}}$ (`F_CM`), with stored body-fixed reaction-wheel momentum $\mathbf{H}_{w,B} = \sum_{w=1}^{N_w} h_w \hat a_{w,B}$:

$$\mathbf{I}_{\mathrm{cm},B}\dot{\vec\omega}_B + \vec\omega_B \times (\mathbf{I}_{\mathrm{cm},B}\vec\omega_B + \mathbf{H}_{w,B}) + \dot{\mathbf{I}}_{\mathrm{cm},B}\vec\omega_B + \sum_k \dot m_{e,k}\,\mathbf{J}_{\mathrm{nozzle},k}\,\vec\omega_B + \dot{\vec h}_{\mathrm{rel}} = \sum_k \vec\tau_{\mathrm{thrust},k} + \vec\tau_{\mathrm{rw},B} + \vec\tau_{\mathrm{ext},B}$$

### 2.2 Finite-Area Circular Nozzle-Exit Tensor $\mathbf{J}_{\mathrm{nozzle},k}$

General surface-integral definition over nozzle exit plane $\partial\Omega_{\mathrm{out},k}$ (with CoM-relative position $\vec r$):

$$\mathbf{J}_{\mathrm{nozzle},k} = \frac{1}{\dot m_{e,k}}\int_{\partial\Omega_{\mathrm{out},k}} \left[(\vec r\cdot\vec r)\mathbf{E}_3 - \vec r\vec r^T\right] (\rho\vec v_{\mathrm{rel}}\cdot\vec n)\,dA$$

Phase 4 implements the **uniform axisymmetric circular exit-plane model** with exit-plane center offset $\vec r_{e,k} = \vec r_{\mathrm{exit},k,S} - \vec r_{\mathrm{cm},S}$ (`m`), unit nozzle axis $\hat n_{k,B}$ (`1`), and exit radius $R_{N,k} \ge 0$ (`m`):

$$\mathbf{J}_{\mathrm{nozzle},k} = \underbrace{\left[(\vec r_{e,k}\cdot\vec r_{e,k})\mathbf{E}_3 - \vec r_{e,k}\vec r_{e,k}^T\right]}_{\mathbf{J}_{\mathrm{point},k}} + \underbrace{\frac{R_{N,k}^2}{4}\left(\mathbf{E}_3 + \hat n_{k,B}\hat n_{k,B}^T\right)}_{\mathbf{J}_{\mathrm{area},k}}$$

For a nozzle aligned with the first body axis ($\hat n_{k,B} = [1, 0, 0]^T$, $\vec r_{e,k} = [\ell, 0, 0]^T$):

$$\mathbf{J}_{\mathrm{nozzle},k} = \begin{bmatrix} R_{N,k}^2/2 & 0 & 0 \\ 0 & \ell^2 + R_{N,k}^2/4 & 0 \\ 0 & 0 & \ell^2 + R_{N,k}^2/4 \end{bmatrix}$$

- When `exit_radius_m > 0`, damping acts about **all three axes** (including roll/spin damping $\frac{1}{2}\dot m_e R_N^2\omega_x$).
- When `exit_radius_m == 0`, the model reduces to the explicitly labeled **point-exit approximation** $\mathbf{J}_{\mathrm{point},k}$ — it must **not** be presented as finite-area nozzle geometry.
- **Effective thrust torque:** moving $-\dot m_{e,k}(\vec r_{e,k}\times\vec v_{\mathrm{rel},k})$ to the RHS yields $\vec\tau_{\mathrm{thrust},k} = \vec r_{e,k}\times\vec F_{k,B}$, matching [PHYSICS-CONVENTIONS.md](PHYSICS-CONVENTIONS.md) Section 4 without double-counting thrust.

### 2.3 Normative ODE (`ControlVolumeVariableMass`, $\dot{\vec h}_{\mathrm{rel}} = \vec 0$)

Solving for $\dot{\vec\omega}_B$ under `quasi_steady_no_internal_swirl`:

$$\mathbf{I}_{\mathrm{cm},B}\dot{\vec\omega}_B = \sum_k \vec\tau_{\mathrm{thrust},k} + \vec\tau_{\mathrm{rw},B} + \vec\tau_{\mathrm{ext},B} - \vec\omega_B\times(\mathbf{I}_{\mathrm{cm},B}\vec\omega_B + \mathbf{H}_{w,B}) - \left(\dot{\mathbf{I}}_{\mathrm{cm},B} + \sum_k \dot m_{e,k}\,\mathbf{J}_{\mathrm{nozzle},k}\right)\vec\omega_B$$

Fidelity boundary (**must be surfaced in telemetry metadata and docs**):

| Category | Items |
| --- | --- |
| **Included** | Rigid Euler + RWA gyroscopic term $\vec\omega_B\times(\mathbf{I}_{\mathrm{cm},B}\vec\omega_B + \mathbf{H}_{w,B})$; analytical body-frame $\dot{\mathbf{I}}_{\mathrm{cm},B}\vec\omega_B$ about instantaneous CoM; uniform axisymmetric circular finite-area nozzle flux $\dot m_{e,k}\mathbf{J}_{\mathrm{nozzle},k}\vec\omega_B$ (or labeled point-exit when $R_N = 0$); effective thrust torque $\vec r_{e,k}\times\vec F_{k,B}$. |
| **Deliberately omitted** | Internal relative-flow angular momentum $\vec h_{\mathrm{rel}}$ and $\dot{\vec h}_{\mathrm{rel}}$ (internal swirl, asymmetric tank-drain internal Coriolis flow); liquid sloshing; non-uniform / turbulent exit velocity profiles; nozzle swirl vanes; boundary-layer/acoustic effects. |
| **Diagnostics only** | `spin_angular_momentum_inertial` and `rotational_kinetic_energy` during any burn (`DiagnosticOnly`; never claim closed conservation guarantees). |

Sign-consistency invariants:
- Paired removal ($\dot{\mathbf{I}}_{\mathrm{cm},B} = -\dot m_e \mathbf{J}_{\mathrm{nozzle}}$) with **zero net applied torque** ($\sum_k\vec\tau_{\mathrm{thrust},k} + \vec\tau_{\mathrm{rw},B} + \vec\tau_{\mathrm{ext},B} = \vec 0$) and zero/collinear gyroscopic coupling ($\vec\omega_B\times(\mathbf{I}_{\mathrm{cm},B}\vec\omega_B + \mathbf{H}_{w,B}) = \vec 0$) gives $\dot{\vec\omega}_B = \vec 0$ identically.
- Propellant sitting at the CoM ($\dot{\mathbf{I}}_{\mathrm{cm},B} = 0$) exhausting through a nozzle gives strictly dissipative jet damping $\mathbf{I}\dot{\vec\omega} = -\dot m_e\mathbf{J}_{\mathrm{nozzle}}\vec\omega$.
- Mass dumped straight through the CoM ($\mathbf{J}_{\mathrm{nozzle}} = 0$) gives $\mathbf{I}\dot{\vec\omega} + \dot{\mathbf{I}}\vec\omega = \vec 0$ ($\mathbf{I}\vec\omega = \text{const}$).

### 2.4 Analytical $\dot{\mathbf{I}}_{\mathrm{cm},B}$ & Numerical Transitions

- $\dot{\mathbf{I}}_{\mathrm{cm},B}$ must be computed **analytically** from per-tank $\dot m_i$, tank fill model (`fixed_centroid_lumped` or `axial_settled`), and instantaneous CoM velocity $\dot{\vec r}_{\mathrm{cm},S}$ (reusing Phase 2D's `evaluate_com_velocity_in_s()`), not via casual finite differences.
- `exit_pos_in_s_m`, `exit_axis_in_s`, and `exit_radius_m` are explicit fields on nozzle/thruster definitions (`exit_pos_in_s_m` defaults to `position_in_s`, `exit_axis_in_s` defaults to normalized `-direction_in_s` exhaust axis, `exit_radius_m` defaults to `0.0` explicitly marking point-exit mode).
- **Numerical transition guards:** invalid inertia (`validate_rigid_inertia()` failure: non-symmetric, non-positive-definite, triangle-inequality violation, or non-finite) aborts immediately with `SimStatus::NumericalError`; tank depletion splits smooth RK45 segments per Phase 2D; wheel momentum saturation clamps torque cleanly at boundaries without discarding momentum.

### 2.5 State Ownership & Extended State Vector

Do **not** mutate Phase 2's `AugmentedState` contract. Introduce a separate Phase 4 state struct (e.g., `ActuatedRigidBodyState`):

```text
y(t) = [ r_cm_i (3), v_cm_i (3), q_bi (4), omega_b (3),
         tank_masses_kg (N_tanks),
         wheel_momenta_n_m_s (N_wheels) ]
```

Dimension: `13 + N_tanks + N_wheels`. All fields IEEE-754 `double`, SI units, finite-checked at every RK45 trial stage (`tank_masses_kg >= 0`, `h_min_w <= h_w <= h_max_w`).

---

## 3. Reaction Wheels, Attitude Control & RCS Allocation

### 3.1 Reaction Wheel Assembly (RWA)

Each wheel $w$ has a unit spin axis $\hat a_{w,B}$ in `F_CM`, separate **motor torque limits** $[-\tau_{\max,w}, +\tau_{\max,w}]$ (`tau_max_w > 0`), **rotor angular-momentum limits** $[h_{\min,w}, h_{\max,w}]$ (symmetric $[-h_{\max,w}, +h_{\max,w}]$ by default; explicit asymmetric bounds only when required by the actuator model), and scalar angular momentum $h_w \in [h_{\min,w}, h_{\max,w}]$ relative to the spacecraft body (absorbed into rigid spacecraft inertia $\mathbf{I}_{\mathrm{sc}}$):

$$\mathbf{H}_{\mathrm{sys},B} = \mathbf{I}_{\mathrm{cm},B}\vec\omega_B + \sum_{w=1}^{N_w} h_w \hat a_{w,B}$$

With commanded motor torque $\tau_{w,\mathrm{cmd}}$ applied **by the wheel onto the spacecraft** (so reaction torque on wheel is $-\tau_{w,\mathrm{cmd}}$):

$$\dot h_w = -\tau_{w,\mathrm{eff}}, \qquad \vec\tau_{\mathrm{rw},B} = \sum_{w=1}^{N_w} \tau_{w,\mathrm{eff}}\,\hat a_{w,B}$$

Saturation rule (prevents momentum runaway beyond $[h_{\min,w}, h_{\max,w}]$):
- First clamp $\tau_{w,\mathrm{cmd}}$ to motor torque limit $[-\tau_{\max,w}, +\tau_{\max,w}]$.
- At upper momentum/speed limit ($h_w \ge h_{\max,w}$ and $\dot h_w > 0$, i.e. $\tau_{w,\mathrm{eff}} < 0$), clamp $\tau_{w,\mathrm{eff}} = 0$.
- At lower momentum/speed limit ($h_w \le h_{\min,w}$ and $\dot h_w < 0$, i.e. $\tau_{w,\mathrm{eff}} > 0$), clamp $\tau_{w,\mathrm{eff}} = 0$.
- Integration splits or enforces smooth saturation bounds; **never** silently discard excess momentum while leaving $\vec\tau_{\mathrm{rw},B}$ nonzero.
- In torque-free, constant-inertia mode with zero external torque and zero active engines, $\vec L_{\mathrm{sys},I} = \mathbf{R}_{BI}\mathbf{H}_{\mathrm{sys},B}$ is tagged `ConservedCheck`.
- **General RWA torque allocation (Phase 4D):** `allocate_reaction_wheel_torque()` solves $\min_{\ell_i \le \tau_i \le u_i} \frac{1}{2}\|A\tau - \tau_{\mathrm{cmd}}\|^2$ via a scale-normalized warm-started minimum-norm-step KKT-aware BVLS active-set solver (returning the unconstrained minimum-norm solution in Phase 1 when feasible, releasing KKT-violating bounds in Phase 2, and exposing `rwa_residual_torque_b_n_m` and `rwa_allocation_saturated` in snapshot telemetry).
- **Energy telemetry scope:** `ReactionWheelSpec` carries no rotor inertia parameter, so `rotational_kinetic_energy_j` ($\frac{1}{2}\vec\omega_B^T\mathbf{I}_{\mathrm{cm},B}\vec\omega_B$) and `total_mechanical_energy_j` report spacecraft bus energy only and exclude wheel rotor spin kinetic energy.

### 3.2 PD Quaternion-Error Attitude Controller

Given desired constant or target attitude $q_{\mathrm{des}}$ (scalar-first unit `q_BI`), compute shortest-arc error:

$$q_{\mathrm{err}} = q_{\mathrm{des}}^* \otimes q_{BI}$$

Canonical sign rule (deterministic double-cover handling, including the **180° boundary**):
- If $q_{\mathrm{err},w} < 0$, negate $q_{\mathrm{err}} \leftarrow -q_{\mathrm{err}}$ to guarantee rotation angle $\theta \le \pi$.
- If $q_{\mathrm{err},w} = 0$ (exact 180° rotation), negate $q_{\mathrm{err}} \leftarrow -q_{\mathrm{err}}$ when the first nonzero component among $(q_{\mathrm{err},x}, q_{\mathrm{err},y}, q_{\mathrm{err},z})$ is negative. This guarantees strictly identical torque for $q_{BI}$ and $-q_{BI}$ even at 180°.

Let $\vec e_q = [q_{\mathrm{err},x}, q_{\mathrm{err},y}, q_{\mathrm{err},z}]^T$ be the dimensionless vector part of shortest-arc unit $q_{\mathrm{err}}$ ($\|\vec e_q\| = \sin(\theta/2)$):

$$\vec\tau_{\mathrm{ctrl},B} = -K_p \vec e_q - K_d \vec\omega_B$$

where $K_p$ has units **`N·m`** (diagonal or scalar, finite, `>= 0`), $K_d$ has units **`N·m·s/rad`** (diagonal or scalar, finite, `>= 0`), and output torque is clamped per-axis or norm-bounded to $\tau_{\max}$. When tracking a time-varying desired rate $\vec\omega_{\mathrm{des}}$, substitute $\vec\omega_{\mathrm{err},B} = \vec\omega_B - \vec\omega_{\mathrm{des},B}$, where `DesiredRateFrame` explicitly transforms the supplied vector into `F_CM`:

$$\vec\omega_{\mathrm{des},B} = \begin{cases} \vec\omega_{\mathrm{des}}, & \text{BodyFcm} \\ \mathbf{R}_{BD}\vec\omega_{\mathrm{des},D}, & \text{DesiredBody } (\mathbf{R}_{BD} = \mathbf{R}_{BI}^T\mathbf{R}_{DI} \leftrightarrow q_{\mathrm{err}}^*) \\ \mathbf{R}_{BI}^T\vec\omega_{\mathrm{des},I}, & \text{Inertial} \end{cases}$$

For constant $q_{\mathrm{des}}$ ($\vec\omega_{\mathrm{des}} = \vec 0$), constant inertia, unsaturated scalar gains $K_p, K_d > 0$, and zero external disturbance, Lyapunov function $V = 2 K_p (1 - |q_{\mathrm{err},w}|) + \frac{1}{2}\vec\omega_B^T\mathbf{I}_{\mathrm{cm},B}\vec\omega_B$ satisfies $\dot V = -K_d \|\vec\omega_B\|^2 \le 0$ (even with nonzero body-fixed wheel momentum $\mathbf{H}_{w,B}$).

### 3.3 RCS Thruster Group Allocation

Given a set of RCS mounts (each with lever-arm torque vector $\vec u_k = (\vec r_{k,S} - \vec r_{\mathrm{cm},S}) \times (F_{\max,k}\hat d_{k,B})$) and commanded torque $\vec\tau_{\mathrm{cmd},B}$:
- Phase 4B v0.1 baseline: deterministic non-negative **axis-directional heuristic** using torque-squared weighting across aligned thrusters, clamping throttles to $[0, 1]$ and excluding empty tanks. Exact for orthogonal / axis-aligned thruster groups; cross-coupled multi-axis thrusters expose mismatch via `residual_torque_b_n_m` and `saturated = true` rather than solving an LP/pseudoinverse.
- All intermediate capacities (`cap_sq`), throttle demands, forces, torques, mass outflows, and per-tank outflow sums must remain finite (fail closed with `NumericalError`).
- Over-actuated optimal pseudoinverse / linear programming allocation is optional after the directional baseline passes verification.
- RCS torque consumes propellant and uses the exact `ControlVolumeVariableMass` momentum-flux path.

---

## 4. Environmental Perturbations & Regime-of-Validity Guards

All perturbations use SI units, execute purely in `F_I` (forces) or `F_CM` (torques), and **must** fail closed (`NumericalError` / `InvalidConfig`) on non-finite states or invalid parameters.

### 4.1 Atmospheric Drag (Exponential Model, General Barycentric `F_I`)

For a planet at inertial position $\vec R_{p,I}$, inertial velocity $\vec V_{p,I}$, and inertial spin vector $\vec\omega_{p,I}$:

$$\vec v_{\mathrm{atm},I} = \vec V_{p,I} + \vec\omega_{p,I} \times (\vec r_{\mathrm{sc},I} - \vec R_{p,I}), \qquad \vec v_{\mathrm{rel},I} = (\vec v_{\mathrm{sc},I} - \vec V_{p,I}) - \vec\omega_{p,I} \times (\vec r_{\mathrm{sc},I} - \vec R_{p,I})$$

$$\vec a_{\mathrm{drag},I} = -\frac{1}{2}\rho(h)\frac{C_d A}{m}\|\vec v_{\mathrm{rel},I}\|\vec v_{\mathrm{rel},I}$$

- Reduces to $\vec v_{\mathrm{rel},I} = \vec v_I - \vec\omega_p \times \vec r_I$ only in the special case where the planet is fixed at the inertial origin ($\vec R_{p,I} = \vec 0, \vec V_{p,I} = \vec 0$).
- Altitude $h = \|\vec r_{\mathrm{sc},I} - \vec R_{p,I}\| - R_{\mathrm{eq}}$.
- Exponential density: $\rho(h) = \rho_{\mathrm{ref}}\exp(-(h - h_{\mathrm{ref}}) / H)$ for $0 \le h \le h_{\max,\mathrm{cutoff}}$.
- **Strict vacuum cutoff:** if `enabled == false` (vacuum mode) or $h > h_{\max,\mathrm{cutoff}}$, $\vec a_{\mathrm{drag},I} = \vec 0$ identically (no faint exponential tail).
- If $h \le 0$ while drag is enabled, report `ImpactOrSingularity` with offending body ID.
- Optional drag torque about `F_CM`: $\vec\tau_{\mathrm{drag},B} = (\vec r_{\mathrm{cp},S} - \vec r_{\mathrm{cm},S}) \times \mathbf{R}_{IB}(m\vec a_{\mathrm{drag},I})$.
- Conservation: `linear_momentum`, `angular_momentum`, `orbital_specific_energy`, and `total_mechanical_energy` strictly `DiagnosticOnly` whenever drag is active.

### 4.2 Solar Radiation Pressure (Cannonball + Cylindrical Shadow)

- Reference solar irradiance at `1 AU` (`149597870700.0 m`): **`S_0 = 1361.0 W/m²`** (IAU 2015 Resolution B3).
- Exact speed of light: **`c = 299792458.0 m/s`**.
- Reference radiation pressure: **`P_0 = S_0 / c = 4.5398073356468496e-6 N/m²`**.
- Acceleration (with $\vec d = \vec r_{sc,I} - \vec r_{\odot,I}$):
  $$\vec a_{\mathrm{SRP},I} = \nu_{\mathrm{shadow}}\, P_0 \left(\frac{1\ \mathrm{AU}}{\|\vec d\|}\right)^2 C_r \frac{A}{m}\,\frac{\vec d}{\|\vec d\|}$$
  where $C_r \in [0, 2]$ ($1.0$ pure absorber, $2.0$ ideal specular reflector) and $\nu_{\mathrm{shadow}} \in \{0, 1\}$.
- **Cylindrical umbra check** against occulting body $b$ (center $\vec R_b$, radius $R_b$): let $\hat s = (\vec r_\odot - \vec R_b)/\|\vec r_\odot - \vec R_b\|$ and $\vec p = \vec r_{sc} - \vec R_b$. Spacecraft is in shadow ($\nu_{\mathrm{shadow}} = 0$) iff $\vec p \cdot \hat s < 0$ **and** $\|\vec p - (\vec p\cdot\hat s)\hat s\| < R_b$. (Penumbra transition intentionally deferred; documented explicitly.)
- Conservation: strictly `DiagnosticOnly` when shadow switching or non-radial force is active.

### 4.3 Gravity-Gradient Torque

$$\vec\tau_{gg,B} = \frac{3\mu}{\|\vec r_B\|^5}\,\vec r_B \times (\mathbf{I}_{\mathrm{cm}}\vec r_B)$$

where $\vec r_B = \mathbf{R}_{IB}(\vec r_{sc,I} - \vec R_{p,I})$.
- Overflow/underflow-safe scaling: compute $\hat r_B = \vec r_B / r$ and `mag = safe_scaled_mu_over_r2(3.0 * mu, 1.0, r)` divided by `r` via exponent-balanced `frexp`/`ldexp`, returning $\mathrm{mag}\,\hat r_B \times (\mathbf{I}_{\mathrm{cm}}\hat r_B)$ (avoids `r^5` overflow!).
- Exact invariants: zero torque for spherical inertia ($\mathbf{I} = I\mathbf{E}_3$) and when $\vec r_B$ aligns with any principal axis.
- Conservation: external torque makes `spin_angular_momentum_inertial` strictly `DiagnosticOnly`.

---

## 5. Conservation Telemetry Classification Matrix

| Scenario | `linear_momentum` | `spin_angular_momentum_i` | `rotational_kinetic_energy` | `orbital_specific_energy` | `total_mechanical_energy` |
| --- | --- | --- | --- | --- | --- |
| Torque-free `ConstantInertia` + RWA (zero ext torque) | `DiagnosticOnly` (if gravity) | `ConservedCheck` (system `I*w + h_w`) | `DiagnosticOnly` (motor work exchanges KE) | `ConservedCheck` (if static central) | `DiagnosticOnly` |
| `ControlVolumeVariableMass` with active burn | `DiagnosticOnly` | `DiagnosticOnly` | `DiagnosticOnly` | `DiagnosticOnly` | `DiagnosticOnly` |
| PD attitude controller (ideal external torque) | `DiagnosticOnly` | `DiagnosticOnly` | `DiagnosticOnly` | unchanged by torque | `DiagnosticOnly` |
| Atmospheric drag active | `DiagnosticOnly` | `DiagnosticOnly` | `DiagnosticOnly` | `DiagnosticOnly` | `DiagnosticOnly` |
| SRP with shadow switching | `DiagnosticOnly` | `DiagnosticOnly` | `DiagnosticOnly` | `DiagnosticOnly` | `DiagnosticOnly` |
| Gravity-gradient torque active | `DiagnosticOnly` | `DiagnosticOnly` | `DiagnosticOnly` | `DiagnosticOnly` | `DiagnosticOnly` |

---

## 6. Vertical-Slice Implementation Plan

```text
physics/
├── dynamics/
│   ├── control_volume_rotational.hpp  # Phase 4A: J_nozzle, I_dot*w, jet-damping ODE
│   └── actuated_rigid_body_state.hpp  # Phase 4B: 13 + N_tanks + N_wheels state
├── actuators/
│   ├── reaction_wheel.hpp             # Phase 4B: RWA momentum exchange & saturation
│   ├── pd_attitude_controller.hpp     # Phase 4B: shortest-arc quaternion PD controller
│   └── rcs_allocator.hpp              # Phase 4B: directional RCS thruster-group allocator
└── perturbations/
    ├── atmospheric_drag.hpp           # Phase 4C: exponential drag + vacuum cutoff
    ├── solar_radiation_pressure.hpp   # Phase 4C: cannonball SRP + cylindrical shadow
    └── gravity_gradient.hpp           # Phase 4C: overflow-safe tau_gg

simulation/
└── actuated_6dof_runner.hpp           # Phase 4D: coupled runner + telemetry + snapshots

tests/
├── analytical/
│   ├── test_jet_damping.cpp           # Phase 4A: Vector 4A
│   ├── test_actuators_6dof.cpp        # Phase 4B: Vectors 4B–4C + RCS
│   └── test_perturbations.cpp         # Phase 4C: Vectors 4D–4F
└── numerical/
    └── test_phase4_coupled.cpp        # Phase 4D: end-to-end convergence & saturation
```

---

## 7. Tool-Verified Analytical Test Vectors

All values cross-verified in parallel via **Wolfram Cloud** (17-digit working precision, including symbolic `DSolve`) and **Python 3.14** (`float64`), agreeing to `>= 15` significant digits.

### Vector 4A — Variable-Mass Rotational Jet Damping & Acceptance Matrix

1. **Point-exit paired mass-removal ODE:** dry inertia $I_d = 100\ \mathrm{kg\cdot m^2}$, initial propellant $m_0 = 50\ \mathrm{kg}$ at transverse radius $r_t = 1\ \mathrm{m}$, nozzle exit radius $r_e = 2\ \mathrm{m}$ ($R_N = 0$), constant outflow $\dot m_e = 0.5\ \mathrm{kg/s}$, initial spin $\omega_0 = 0.1\ \mathrm{rad/s}$, duration $t = 40\ \mathrm{s}$.
   - Closed-form solution: $\omega(t) = \omega_0 (I(t)/I_0)^{(r_e/r_t)^2 - 1} = 0.1\,((300 - t)/300)^3$ (Wolfram `DSolve`).
   - At $t = 40\ \mathrm{s}$: **`omega(40) = 0.06509629629629630 rad/s`** (Python RK4 cross-check `rel = 8.528e-16`).
   - Pure jet-damping limit ($r_t = 0$, $I_0 = 100$, $R_N = 0$): **`omega_pure(40) = 0.1 * exp(-0.8) = 0.04493289641172216 rad/s`**.
2. **Finite-area circular exit plane** ($\hat n_B = [1, 0, 0]^T$, $\ell = 2.0\ \mathrm{m}$, $R_N = 0.8\ \mathrm{m}$, $\dot m_e = 0.5\ \mathrm{kg/s}$, $t = 40\ \mathrm{s}$):
   - Wolfram exact area integrals: $J_{xx} = R_N^2/2 = 0.32\ \mathrm{m^2}$, $J_{yy} = J_{zz} = \ell^2 + R_N^2/4 = 4.16\ \mathrm{m^2}$.
   - Transverse damping ($I_{zz} = 100$, $\omega_0 = 0.1$): **`omega_z(40) = 0.04351780592663567 rad/s`**.
   - Axial spin damping ($I_{xx} = 20$, $\omega_0 = 0.5$): **`omega_x(40) = 0.3630745185368455 rad/s`**.
3. **Mandatory Phase 4A acceptance invariants:**
   - **Zero mass flow** ($\dot m_e = 0$): variable-mass terms vanish identically; recovers exact Phase 2 rigid-body Euler dynamics.
   - **Zero angular velocity** ($\vec\omega_B = \vec 0$): velocity-dependent variable-mass rotational terms vanish identically.
   - **Paired inertia removal & exit flux** ($\dot{\mathbf{I}}_{\mathrm{cm},B} = -\dot m_e\mathbf{J}_{\mathrm{nozzle}}$, zero net applied torque $\sum_k\vec\tau_{\mathrm{thrust},k} + \vec\tau_{\mathrm{rw},B} + \vec\tau_{\mathrm{ext},B} = \vec 0$, and zero/collinear gyroscopic term): $\dot{\vec\omega}_B = \vec 0$ identically.
   - **Constant $I$, constant $\dot m_e > 0$, single principal axis**: matches analytical exponential decay for both point-exit and finite-area nozzle radius.
4. **Independent inertial bus-spin angular-momentum balance residual** (independent of ODE solver):
   $$\vec R = \mathbf{R}_{BI}(T)\mathbf{I}_{\mathrm{cm},B}(T)\vec\omega_B(T) - \mathbf{R}_{BI}(0)\mathbf{I}_{\mathrm{cm},B}(0)\vec\omega_B(0) + \int_0^T \sum_k \dot m_{e,k}\,\mathbf{R}_{BI}(t)\mathbf{J}_{\mathrm{nozzle},k}(t)\vec\omega_B(t)\,dt - \int_0^T \mathbf{R}_{BI}(t)\left(\sum_k\vec\tau_{\mathrm{thrust},k} + \vec\tau_{\mathrm{rw},B} + \vec\tau_{\mathrm{ext},B}\right)dt$$
   (For a *total bus+wheel* residual, add $\mathbf{R}_{BI}(T)\mathbf{H}_{w,B}(T) - \mathbf{R}_{BI}(0)\mathbf{H}_{w,B}(0)$ and drop the internal $\vec\tau_{\mathrm{rw},B}$ term.)
   Pass criterion: $\|\vec R\| / \|\vec H(0)\| \le 10^{-11}$ (analytical reference residual `8.882e-16` in Python).

### Vector 4B — Reaction Wheel Exchange & Conservation

Parameters: $I_{\mathrm{sc},z} = 400\ \mathrm{kg\cdot m^2}$, constant motor torque on spacecraft $\tau_{\mathrm{rw},z} = +0.2\ \mathrm{N\cdot m}$ for $t = 10\ \mathrm{s}$, $h_w(0) = 0$, $\omega_z(0) = 0$.
- Exact result: **`omega_z(10) = 0.005 rad/s`**, **`h_w_z(10) = -2.0 N·m·s`**, **`L_sys_z = 0.0 N·m·s`** (`<= 1e-12` relative drift).
- **Non-collinear gyroscopic coupling:** $\mathbf{I}_{\mathrm{cm},B} = \mathrm{diag}(200, 300, 400)\ \mathrm{kg\cdot m^2}$, stored wheel momentum $\mathbf{H}_{w,B} = (0, 0, 5.0)\ \mathrm{N\cdot m\cdot s}$, initial spin $\vec\omega_B(0) = (0.1, 0, 0)\ \mathrm{rad/s}$, zero motor torque and zero external torque -> initial acceleration **`omega_dot_B(0) = (0, 0.001666666666666667, 0) rad/s²`** and conserved total inertial angular momentum $\vec L_{\mathrm{sys},I} = \mathbf{R}_{BI}(\mathbf{I}_{\mathrm{cm},B}\vec\omega_B + \mathbf{H}_{w,B})$ (`<= 1e-11` relative).
- Saturation check: once $h_w$ reaches $h_{\min,w}$ or $h_{\max,w}$, commands pushing further saturate cleanly with zero net torque and preserve `L_sys`.

### Vector 4C — PD Shortest-Arc Quaternion Attitude Tracking

- `q_bi` and `-q_bi` produce **identical** control torque $\vec\tau_{\mathrm{ctrl},B}$ (`<= 1e-15`), **including exact 180° rotation** ($q_{\mathrm{err},w} = 0$).
- With gains $K_p, K_d > 0$ (unsaturated, $\vec\omega_{\mathrm{des}} = \vec 0$, constant inertia, zero external torque), the Lyapunov energy $V = 2 K_p (1 - |q_{\mathrm{err},w}|) + \frac{1}{2}\vec\omega_B^T\mathbf{I}_{\mathrm{cm},B}\vec\omega_B$ decreases non-increasingly ($\dot V = -K_d \|\vec\omega_B\|^2 \le 0$) and attitude converges asymptotically to $q_{\mathrm{des}}$ without unwinding (`> pi` rotation forbidden).

### Vector 4D — Atmospheric Drag

Parameters: $\rho = 3.725\times 10^{-12}\ \mathrm{kg/m^3}$, $v_{\mathrm{rel}} = 7668.6\ \mathrm{m/s}$, $C_d = 2.2$, $A = 4.0\ \mathrm{m^2}$, $m = 500.0\ \mathrm{kg}$.
- Exact acceleration: **`a_drag = -1.927707422968800e-6 m/s²`** (opposing $\vec v_{\mathrm{rel}}$).
- **Translating/displaced planet check:** shifting both planet and spacecraft by $\vec R_{p,I} = (1.5\times 10^{11}, 0, 0)\ \mathrm{m}$ and $\vec V_{p,I} = (0, 29780.0, 0)\ \mathrm{m/s}$ produces identical $\vec a_{\mathrm{drag},I}$ (`<= 1e-10` relative difference vs planet-centered evaluation, accounting for `float64` cancellation in $\vec r_{\mathrm{sc},I} - \vec R_{p,I}$ at `1 AU`).
- Vacuum / above-cutoff limit: strictly **`0.0 m/s²`** identically.

### Vector 4E — Solar Radiation Pressure (Cannonball + Cylindrical Shadow)

Parameters: `1 AU` distance, $S_0 = 1361.0\ \mathrm{W/m^2}$, $c = 299792458.0\ \mathrm{m/s}$, $C_r = 1.4$, $A = 10.0\ \mathrm{m^2}$, $m = 500.0\ \mathrm{kg}$.
- Reference pressure: **`P_0 = 4.539807335646850e-6 N/m²`**.
- Unshadowed acceleration: **`a_SRP = 1.271146053981118e-7 m/s²`** (away from Sun).
- Inside Earth cylindrical umbra: strictly **`0.0 m/s²`** identically.

### Vector 4F — Gravity-Gradient Torque

Parameters: DE440 Earth $\mu = 3.98600435507\times 10^{14}\ \mathrm{m^3/s^2}$, $r = 7.0\times 10^6\ \mathrm{m}$, $\vec r_B = (r/\sqrt{2}, r/\sqrt{2}, 0)$, $\mathbf{I}_{\mathrm{cm}} = \mathrm{diag}(100, 250, 300)\ \mathrm{kg\cdot m^2}$.
- Exact torque: **`tau_gg = (0, 0, 2.614725888894315e-4) N·m`**.
- Spherical inertia or principal-axis alignment: strictly **`0.0 N·m`** identically.

---

## 8. Phase 4 Definition of Done

1. `[PASS]` Phase 1–3 APIs and all 16 pre-Phase-4 `CTest` targets remain intact and green (`20/20` total targets passing).
2. `[PASS]` Vertical slices 4A (`0fa79e4`), 4B (`1cfc714`), 4C (`4ec82c5`), and 4D (`d11d479`) pass locally and across `windows-msvc`, `linux-gcc`, `linux-clang`, `linux-sanitizers`, and `docs-check` CI ([CI run 53175599801](https://github.com/989tqT/warpcad/actions/runs/53175599801), [docs-check 53175599838](https://github.com/989tqT/warpcad/actions/runs/53175599838)).
3. `[PASS]` Vectors 4A–4F pass within documented tolerances; all non-conservative / variable-mass / gravity-gradient-active quantities are tagged `DiagnosticOnly` per §5.
4. `[PASS]` `quasi_steady_no_internal_swirl` assumption, `cylindrical_umbra` approximation, nozzle exit mode, and bus-only energy telemetry scope are documented in code and snapshot metadata.

Residual long-term hardening items (non-blocking):
- Nearly dependent / degenerate wheel-axis conditioning, extreme motor-bound ratios, KKT tolerance sensitivity near active-bound transitions, and wheel-permutation determinism regressions for `allocate_reaction_wheel_torque()`.
- Optional `ReactionWheelSpec` rotor inertia extension if rotor spin kinetic energy telemetry is later required.
- GUI telemetry strip charts and multi-run comparison remain deferred to the desktop UI phase.

---

## 9. References

- Thomson, W. T. (1966), *Equations of Motion for the Variable Mass Body*, AIAA Journal.
- Eke, F. O. & Mao, T.-C. (2002), *On the Dynamics of Variable Mass Systems*, Int. J. Mech. Eng. Education.
- IAU 2015 Resolution B3 (Nominal Solar Constant `S_0 = 1361 W/m²`).
- Vallado, D. A., *Fundamentals of Astrodynamics and Applications* (4th ed., atmospheric drag, SRP cylindrical shadow, gravity-gradient torque).
