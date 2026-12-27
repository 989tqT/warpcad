# warpCAD Physics & Coordinate Conventions

- Status: Draft v0.1 (normative addendum to [SPEC-v0.1.md](SPEC-v0.1.md))
- Scope: Phase 0–4 mathematical, frame, unit, time-scale, and propellant-accounting rules.

Any module implementing dynamics, mass properties, ephemeris, or frame transforms must follow these conventions verbatim.

---

## 1. Units & Coordinate Handedness

- Internal units are strictly SI: meter (`m`), kilogram (`kg`), second (`s`), radian (`rad`), newton (`N`), newton-meter (`N·m`), kilogram-meter-squared (`kg·m²`), kelvin (`K`), watt (`W`).
- Standard gravity constant for $I_{\mathrm{sp}}$ conversion: `g_0 = 9.80665 m/s²` (exact CODATA/CGPM definition).
- Every Cartesian frame is **right-handed** ($\hat x \times \hat y = \hat z$).
- Positive rotation obeys the right-hand rule around the specified axis.

---

## 2. Reference Frames

warpCAD distinguishes four explicit frames. Never conflate them.

| Frame ID | Origin | Orientation | Role |
| --- | --- | --- | --- |
| `F_I` (Global Inertial / Barycentric) | Central body center (Phase 1 2-body, assuming central body fixed in an inertial frame) or Solar System Barycenter (Phase 3+ N-body) | ICRF / J2000-aligned inertial axes | **Sole numerical integration frame** |
| `F_S` (Structural Body Frame) | Fixed CAD datum on spacecraft assembly | Fixed to spacecraft hull | CAD part placement, attachment ports, thruster mount positions |
| `F_CM` (Instantaneous CoM Frame) | Instantaneous center of mass $\vec r_{\mathrm{cm}}$ | Parallel to `F_S` | Rigid-body rotational integration and inertia tensor $\mathbf{I}_{\mathrm{cm}}$ |
| `F_L` (Local Analysis / Render Frame) | Selected celestial body or camera origin | Same as `F_I` (or explicitly specified rotating frame) | Telemetry readability, orbital elements, camera-relative `float32` rendering |

Rules:
- Offset vector between CAD and CoM frames: $\vec r_{\mathrm{cm}}$ is expressed in `F_S` (`m`). Any part or thruster position $\vec r_{p,S}$ transforms to CoM-relative lever arm as $\vec r_{p,\mathrm{cm}} = \vec r_{p,S} - \vec r_{\mathrm{cm}}$.
- **Sphere of Influence (SOI) does not switch the integration frame.** Crossing a patched-conic SOI boundary must never discontinuously rewrite state vectors or switch the active gravitational integration frame. Local body-centric frames (`F_L`) are strictly for analysis, orbital element display, and render origin rebasing.

---

## 3. Quaternion Convention

All attitude representations in physics and serialization use unit Hamilton quaternions:

- **Element order:** scalar-first **`q = [w, x, y, z]`**, where $w \in \mathbb{R}$ and $\vec v = [x, y, z]^T \in \mathbb{R}^3$.
- **Norm constraint:** $\|q\| = \sqrt{w^2 + x^2 + y^2 + z^2} = 1$.
  - On project load / boundary validation: reject if `| ||q|| - 1.0 | > 1e-9`.
  - After numerical integration steps: re-normalize when finite and record norm drift as a diagnostic metric; abort on non-finite (`NaN`/`Inf`) or near-zero (`< 1e-12`) norm.
- **Hamilton product** ($i^2 = j^2 = k^2 = ijk = -1$):
  $$q_1 \otimes q_2 = \begin{bmatrix} w_1 w_2 - \vec v_1 \cdot \vec v_2 \\ w_1 \vec v_2 + w_2 \vec v_1 + \vec v_1 \times \vec v_2 \end{bmatrix}$$
- **Transform direction:** `q_BI` maps a vector expressed in body frame (`F_S` / `F_CM`) to the inertial frame (`F_I`):
  $$\begin{bmatrix} 0 \\ \vec u_I \end{bmatrix} = q_{BI} \otimes \begin{bmatrix} 0 \\ \vec u_B \end{bmatrix} \otimes q_{BI}^*$$
  where $q^* = [w, -x, -y, -z]$. Inverse mapping (inertial to body) uses $q_{IB} = q_{BI}^*$.
- **Rotation matrix conversion:** $\mathbf{R}_{BI}$ satisfies $\vec u_I = \mathbf{R}_{BI} \vec u_B$ and agrees identically with the quaternion action above.
- **Kinematics** (with angular velocity $\vec\omega_B$ expressed in body frame `F_CM`):
  $$\dot q_{BI} = \frac{1}{2}\, q_{BI} \otimes \begin{bmatrix} 0 \\ \vec\omega_B \end{bmatrix}$$
- **Double cover:** $q$ and $-q$ represent identical physical attitude. Shortest-arc error comparisons must enforce $\operatorname{sign}(q_1 \cdot q_2)$ alignment.
- **Euler angles** (pitch, yaw, roll) are UI display derivatives only; never integrate Euler angles directly.

---

## 4. Variable-Mass Translational Dynamics (Control-Volume Convention)

To prevent double-counting exhaust momentum flux, warpCAD fixes the thrust-as-effective-force formulation for Phase 1–4:

$$m(t)\,\frac{d\vec v}{dt} = \vec F_{\mathrm{gravity}} + \vec F_{\mathrm{thrust}} + \vec F_{\mathrm{drag}} + \vec F_{\mathrm{SRP}} + \vec F_{\mathrm{external}}$$

$$\dot m_{\mathrm{propellant}} = -\sum_{k} \frac{\|\vec F_{\mathrm{thrust}, k}\|}{I_{\mathrm{sp}, k}\, g_0}$$

Conventions:
- $\vec F_{\mathrm{thrust}, k}$ already accounts for the net exhaust momentum rate $\dot m_k v_{e,k}$ (and pressure thrust term when modeled inside nominal thrust). Do **not** add an additional $\dot m \vec v_e$ or $\dot m \vec v$ term to the right-hand side of Newton's second law.
- When `propellant_mass <= 0.0` for all tanks supplying engine $k$, thrust drops to `0.0 N` and $\dot m_k = 0.0\ \text{kg/s}$.
- During a step where remaining propellant is less than $\dot m \Delta t$, integrate or clip burn duration cleanly so propellant never becomes negative.
- For constant thrust in gravity-free vacuum with zero external forces, the system must satisfy Tsiolkovsky's rocket equation: $\Delta v = I_{\mathrm{sp}} g_0 \ln(m_0 / m_f)$.

---

## 5. Rotational Dynamics & Mass-Property Updates

In `F_CM` (body axes centered at instantaneous CoM):

$$\mathbf{I}_{\mathrm{cm}} \dot{\vec\omega}_B + \vec\omega_B \times (\mathbf{I}_{\mathrm{cm}} \vec\omega_B) + \dot{\mathbf{I}}_{\mathrm{cm}} \vec\omega_B = \sum \vec\tau_B$$

- Thruster lever-arm torque: $\vec\tau_k = (\vec r_{k,S} - \vec r_{\mathrm{cm}}) \times \vec F_{k,B}$.
- Explicit Phase 4 caveat: writing $\dot{\mathbf{I}}_{\mathrm{cm}} \vec\omega_B$ alone does **not** account for the angular-momentum flux carried away by ejected propellant (jet damping / Coriolis control-volume terms). Phase 1–3 do not model variable-mass rotational coupling. Before claiming full variable-mass 6-DOF fidelity in Phase 4+, specify and independently verify the complete control-volume angular-momentum balance.
- Parallel-axis theorem (combining component $i$ with mass $m_i$, CoM $\vec r_i$ in `F_S`, rotation $\mathbf{R}_{iS}$ from component local frame to `F_S`, and local inertia $\mathbf{I}_i$):
  $$\vec r_{\mathrm{cm}} = \frac{\sum_i m_i \vec r_i}{\sum_i m_i}, \qquad \vec d_i = \vec r_i - \vec r_{\mathrm{cm}}$$
  $$\mathbf{I}_{\mathrm{cm}} = \sum_i \left( \mathbf{R}_{iS} \mathbf{I}_i \mathbf{R}_{iS}^T + m_i \left[ (\vec d_i \cdot \vec d_i)\mathbf{E}_3 - \vec d_i \vec d_i^T \right] \right)$$

---

## 6. Propellant Mass Distribution Model

Fuel depletion affects $m$, $\vec r_{\mathrm{cm}}$, and $\mathbf{I}_{\mathrm{cm}}$. To avoid unstated geometry guesses:

- **Phase 1 (point-mass 3-DOF):** propellant treated as scalar mass; CoM/inertia updates inactive and reported as `point_mass_mode`.
- **Phase 2–4 baseline tank models** (explicitly distinguish approximation from fluid physics):
  - `fixed_centroid_lumped` (default simple approximation): propellant mass scales linearly with fill fraction $f \in [0, 1]$, tank CoM stays fixed at geometric tank center, and tank inertia scales linearly with $f$. This is a lumped mass approximation — **not** a physical liquid-draining simulation.
  - `axial_settled` (Phase 2+): propellant settles from one end of a cylinder along its declared local axis (fill height $h = f L$), shifting tank CoM and axial/transverse inertia moments analytically.
  - `fluid_sloshing`: relative motion of liquid propellant. Explicitly **out of scope** for Level 1–2 and must not be implied by the UI.

---

## 7. Ephemeris & Time-Scale Contract

Realistic celestial-body ephemeris data must carry full provenance metadata in project and scenario records:

| Field | Required Values / Example |
| --- | --- |
| `source` | Dataset identifier (e.g., `JPL_DE440`, `analytical_kepler_test`) |
| `version` | Exact kernel/table version string |
| `epoch` | ISO-8601 timestamp or Julian Date |
| `time_scale` | Explicit enum: `UTC`, `TAI`, `TT`, or `TDB` |
| `reference_frame` | Explicit frame ID (e.g., `ICRF_J2000`, `Heliocentric_Ecliptic_J2000`) |
| `units` | Explicit (`m`, `m/s`) |

Rules:
- Never treat `UTC`, `TAI`, `TT`, and `TDB` as interchangeable inside ephemeris lookups.
- Custom Mode scenarios may use idealized simulation time `t [s]` from `t = 0` without claiming real-world epoch accuracy.

---

## 8. Conservation Telemetry Classification

Conservation status is tracked **independently per quantity** and decided by the active physical formulation — not merely by force-type label:

| Quantity | Conserved Check Conditions | Diagnostic-Only Examples |
| --- | --- | --- |
| `linear_momentum` | Zero net external force (closed/free system) | Central gravity (unless central body integrated too), thrust, drag, external pulses |
| `angular_momentum` | Zero net external torque about reference point (e.g., central force about origin, torque-free rigid body) | Non-central/off-axis thrust, drag torque, gravity-gradient torque, external torque |
| `orbital_specific_energy` | Static time-independent conservative central field only (no thrust, drag, or time-varying bodies) | Active thrust, atmospheric drag, non-conservative SRP, prescribed-ephemeris N-body |
| `total_mechanical_energy` | Fully integrated conservative system with potential-derived forces only (e.g., closed N-body, idealized conservative potential) | Atmospheric drag, chemical thrust, non-conservative SRP/eclipse switching, prescribed external motion |

Note: idealized SRP without eclipse switching can be modeled via a conservative potential in restricted cases; drag is strictly non-conservative. UI and exported CSV metadata must tag each of the four quantities separately.
