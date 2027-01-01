# warpCAD Phase 5 Specification — Lumped-Node Thermal Balance & Electrical Power Subsystem (EPS)

- Status: v0.6 — Phase 5A frozen & implemented (`751bf89`); Phase 5B v0.4 ready for freeze review; Phase 5C remains Draft v0.1
- Prerequisite: Phase 4 formally closed at commit `315a772` (`d11d479` implementation baseline; 5/5 remote CI checks passing, 20/20 `CTest` targets)
- Scope: headless C++20 lumped-node thermal network (Phase 5A), electrical power bus & battery subsystem (Phase 5B), and thin read-only coupled orchestrator consuming frozen Phase 4D snapshots (Phase 5C). Zero GUI, Qt, Open CASCADE, scripting, or FEA/CFD dependencies in Phase 5A–5C.
- Freeze rule: Phase 0–4 APIs and all 20 existing `CTest` targets remain frozen and unmodified. Fixes to Phase 0–4 require demonstrated defects or explicitly versioned extensions. Phase 5A freezes independently of 5B/5C.
- Normative parent docs: [SPEC-v0.1.md](SPEC-v0.1.md), [PHYSICS-CONVENTIONS.md](PHYSICS-CONVENTIONS.md), [PHASE4-SPEC.md](PHASE4-SPEC.md).

---

## 1. Architecture & Decoupling Contract

Phase 5 separates thermal and electrical physics from orbital/attitude dynamics so subsystems never mutate each other's internal state. The frozen Phase 4D `Actuated6DofSnapshot` provides `time_s`, `state` (position `r_cm_i`, attitude `q_bi`), and `srp_in_shadow` / `occulted_by_id`; it does **not** carry `r_sun_i_m`, `solar_flux_w_m2`, or `active_thruster_power_w`. External illumination and heat loads enter through separate immutable port structs:

```text
Actuated6DofSnapshot ───────┐
  (time_s, state,           │
   srp_in_shadow)           ▼
EnvironmentPortSample ────► SystemBudgetRunner (Phase 5C, thin read-only adapter)
  (time_s, sun dir/dist,    │   ├──► EpsRunner (Phase 5B) ──► EpsSnapshot
   nu_shadow, q_bi)         │   └──► ThermalRunner (Phase 5A) ──► ThermalSnapshot
HeatLoadPortSample[] ───────┘         ▲
                                      └── mapped battery-loss, load & external heat (W)
```

### 1.1 Shared Port Value Types & Time Behavior

All port structs are plain immutable SI value types defined independently of Phase 4 (`core/` or `physics/thermal/` / `physics/power/` — zero include of `simulation/actuated_6dof_runner.hpp`). `ThermalRunner` and `EpsRunner` must run standalone without an EPS runner or Phase 4 runner.

**`EnvironmentPortSample`** (for interval `[start_s, end_s)`):

| Field | Units / Type | Semantics |
| --- | --- | --- |
| `start_s`, `end_s` | `s` (`double`, `end_s > start_s`) | Half-open piecewise-constant validity interval |
| `sun_dir_i` | unit `Vec3` (`F_I`) | Spacecraft-to-Sun direction $\hat u_{\odot,I} = (\vec r_{\mathrm{sun},I} - \vec r_{\mathrm{sc},I}) / \|\vec r_{\mathrm{sun},I} - \vec r_{\mathrm{sc},I}\|$ (opposite to Phase 4C SRP $\vec d_\odot$) |
| `sun_distance_m` | `m` (`double`, `> 0`) | $\|\vec r_{\mathrm{sun},I} - \vec r_{\mathrm{sc},I}\|$; computes $S(d) = S_0 (1\ \mathrm{AU}/d)^2$ |
| `shadow_factor` | `double` (`{0.0, 1.0}`) | Strictly binary illumination factor $\nu_{\mathrm{shadow}}$ (`0.0` in `cylindrical_umbra`, `1.0` sunlit); fractional values rejected with `InvalidConfig` |
| `q_bi` | unit `Quat` (`F_CM -> F_I`) | Attitude for rotating body-fixed normals $\hat n_{s,I} = \mathbf{R}_{BI}\hat n_{s,B}$ |

*(Albedo and planetary IR irradiance geometry are intentionally deferred out of Phase 5A v0.1; supply any pre-integrated external environmental heat directly in watts via `HeatLoadPortSample`.)*

**`HeatLoadPortSample`** (mapped additive heat input):

| Field | Units / Type | Semantics |
| --- | --- | --- |
| `node_id` | `std::string` (non-empty, must exist) | Target thermal node ID; unknown ID fails with `InvalidConfig` |
| `source_id` | `std::string` (non-empty) | Origin label (e.g., `"eps_battery_loss"`, `"avionics_baseline"`) |
| `start_s`, `end_s` | `s` (`double`, `end_s > start_s`) | Half-open piecewise-constant validity interval |
| `power_w` | `W` (`double`, finite, `>= 0`) | Additive internal thermal dissipation applied to `node_id` |

Time & discontinuity behavior:
- Overlapping `HeatLoadPortSample` entries targeting the same `node_id` sum deterministically in sorted `(node_id, source_id, start_s, end_s, power_w)` order.
- Overlapping `EnvironmentPortSample` intervals targeting the same time are rejected with `InvalidConfig`; uncovered gaps default to explicit fail-closed `InvalidConfig` (never silently assume sunlight or zero flux).
- Shared neutral port headers (Phase 5B extraction):
  - `physics/environment/environment_port.hpp`: defines subsystem-independent `EnvironmentPortStatus` (`Ok`, `InvalidInput`, `NumericalError`), `EnvironmentPortSample`, `CompiledEnvironmentSample`, `evaluate_solar_flux_w_m2()`, and `validate_environment_samples()` (zero thermal dependency).
  - `physics/ports/heat_load_port.hpp`: defines `HeatLoadPortSample` (zero thermal dependency).
  - `physics/thermal/thermal_network.hpp` re-includes both neutral headers and maps `EnvironmentPortStatus` to `ThermalStatus` so Phase 5A public include paths remain intact.
  - `physics/power/eps_bus.hpp` includes only the neutral port headers — zero dependency on `physics/thermal/` or `simulation/actuated_6dof_runner.hpp`.
- No implicit linear interpolation in v0.1: `ThermalRunner` splits RK45 integration strictly at every `start_s` / `end_s` edge across schedules, and `EpsRunner` propagates analytically between schedule and saturation event edges (no RK45).
- **Sampling accuracy contract:** piecewise-constant input-sampling error is separate from RK45 integration error. The caller controls interval resolution; refining the environment schedule must yield a convergent thermal response. Phase 5A must not claim continuous attitude or environment fidelity from piecewise-constant sample intervals.
- Unidirectional coupling baseline (Phase 5A–5C): environment feeds EPS and thermal; EPS exports `HeatLoadPortSample` (`battery_loss_heat_w` and electrical load heat) to mapped thermal node IDs. Temperature-dependent battery/PV derating is deferred to a later bidirectional slice.

**`ThermalNodeSpec`** (effective lumped isothermal node parameters):

| Field | Units / Type | Validation Contract |
| --- | --- | --- |
| `id` | `std::string` | Non-empty, unique across network (duplicates → `InvalidConfig`) |
| `heat_capacity_j_k` | `J/K` (`double`) | Finite and strictly positive (`> 0`) |
| `initial_temperature_k` | `K` (`double`) | Finite and strictly positive (`> 0`) |
| `baseline_internal_power_w` | `W` (`double`) | Finite and non-negative (`>= 0`) |
| `space_emissivity` | `1` (`double`) | Finite, in `[0, 1]` (effective lumped value) |
| `space_radiating_area_m2` | `m²` (`double`) | Finite and non-negative (`>= 0`, effective lumped area) |
| `space_sink_temperature_k` | `K` (`double`) | Finite and non-negative (`>= 0`, default `3.0 K`; `0.0 K` allowed for analytical tests) |

**`ThermalConductiveLinkSpec` & `ThermalRadiativeLinkSpec`** (undirected links):

| Field | Units / Type | Validation Contract |
| --- | --- | --- |
| `node_a`, `node_b` | `std::string` | Non-empty, must exist in node list; no self-links (`node_a != node_b`); no duplicate undirected pairs (`{min, max}` unique) |
| `g_w_k` (conductive) | `W/K` (`double`) | Finite and non-negative (`>= 0`) |
| `k_rad_w_k4` (radiative) | `W/K⁴` (`double`) | Finite and non-negative (`>= 0`, explicit symmetric coefficient; no implied view-factor reciprocity) |

**`ThermalSurfaceSpec`** (attached to a thermal node for solar absorption):

| Field | Units / Type | Semantics |
| --- | --- | --- |
| `node_id` | `std::string` | Owning thermal node ID (must exist) |
| `area_m2` | `m²` (`double`, `>= 0`) | Absorbing solar area $A_s$ |
| `normal_b` | unit `Vec3` (`F_CM` / `F_S` parallel) | Outward surface normal $\hat n_{s,B}$ (normalized and validated nonzero) |
| `absorptivity_alpha` | `double` (`[0, 1]`) | Solar absorptivity $\alpha_s$ |

### 1.2 Explicit Non-Goals (Phase 5A–5C)

- Sandboxed user scripting (independent threat model, memory/CPU caps, and I/O isolation — separate spec).
- External FEA/CFD mesh or case export adapters (separate interoperability spec).
- Desktop UI, Open CASCADE B-Rep thermal meshes, 3D heatmaps, and view-factor raytracing.
- Multi-phase fluid loops, phase-change materials, pyro/heater bang-bang hysteresis inside the core ODE, battery electrochemistry / cell-level thermal runaway, and AC/switching power converter transients.

---

## 2. Phase 5A — Lumped-Node Thermal Balance

### 2.1 Constants & Units

All quantities are SI (`K`, `W`, `J`, `J/K`, `W/K`, `m²`, `s`):
- Stefan–Boltzmann constant (exact SI 2019 definition $\sigma = \frac{2\pi^5 k_B^4}{15 c^2 h^3}$, computed from exact `k_B = 1.380649e-23 J/K`, `h = 6.62607015e-34 J·s`, `c = 299792458 m/s`):
  `kStefanBoltzmannW_m2K4 = 5.6703744191844294e-8` (`W/(m²·K⁴)`).
- Nominal solar irradiance at `1 AU`: reuse `kSolarIrradiance1AuW_m2 = 1361.0` (`W/m²`) from `physics/perturbations/solar_radiation_pressure.hpp` (IAU 2015 Resolution B3).

### 2.2 State Vector & Governing ODE

For $N_{\mathrm{th}}$ isothermal nodes with temperatures $T_i > 0\ \mathrm{K}$ and constant heat capacities $C_i > 0\ \mathrm{J/K}$:

$$C_i \frac{dT_i}{dt} = Q_{\mathrm{in},i}(t) - Q_{\mathrm{space},i}(T_i) + \sum_{j \ne i} Q_{\mathrm{cond},ij}(T_i, T_j) + \sum_{j \ne i} Q_{\mathrm{rad},ij}(T_i, T_j)$$

Term definitions:
- **Solar-direction convention (shared by Phase 5A and 5B):**
  $$\hat u_{\odot,I} = \frac{\vec r_{\mathrm{sun},I} - \vec r_{\mathrm{sc},I}}{\|\vec r_{\mathrm{sun},I} - \vec r_{\mathrm{sc},I}\|}, \qquad \hat n_{s,I} = \mathbf{R}_{BI}\hat n_{s,B}$$
  Note that $\hat u_{\odot,I}$ points **from spacecraft toward the Sun**, which is the exact negative of Phase 4C SRP's away-from-Sun displacement $\vec d_\odot = \vec r_{\mathrm{sc},I} - \vec r_{\mathrm{sun},I}$.
- **Solar absorbed heat:** $Q_{\mathrm{sol},i} = \sum_{s \in \mathcal{S}_i} \nu_{\mathrm{shadow}} \cdot \alpha_s \cdot A_s \cdot S(d) \cdot \max(0, \hat n_{s,I} \cdot \hat u_{\odot,I})$, where $\alpha_s \in [0, 1]$, $A_s \ge 0$, $\nu_{\mathrm{shadow}} \in \{0, 1\}$ (`cylindrical_umbra` supplied by `EnvironmentPortSample`), and $S(d) = S_0 (1\ \mathrm{AU}/d)^2$.
- **Space rejection:** $Q_{\mathrm{space},i} = \varepsilon_i \sigma A_{r,i} (T_i^4 - T_{\mathrm{sink},i}^4)$, using effective lumped node properties `space_emissivity`, `space_radiating_area_m2`, and `space_sink_temperature_k` from `ThermalNodeSpec` (does not imply a detailed geometric radiation model).
- **Linear conductive link `(i, j)`:** $Q_{\mathrm{cond},ij} = G_{ij}(T_j - T_i)$ with explicit undirected conductance `g_w_k >= 0` (`W/K`). Antisymmetric: $Q_{\mathrm{cond},ij} + Q_{\mathrm{cond},ji} = 0$ identically.
- **Radiative link `(i, j)`:** $Q_{\mathrm{rad},ij} = K_{\mathrm{rad},ij}(T_j^4 - T_i^4)$ with a **single explicit, non-negative symmetric coefficient `k_rad_w_k4 >= 0` (`W/K⁴`)** per undirected link `(node_a, node_b)`. v0.1 intentionally does **not** derive `k_rad_w_k4` from geometry or assume view-factor reciprocity; callers supply the precomputed symmetric link coefficient directly. Antisymmetric: $Q_{\mathrm{rad},ij} + Q_{\mathrm{rad},ji} = 0$ identically.
- **Internal & pre-integrated external heat (`Q_int,i`):** sum of `baseline_internal_power_w` and mapped `HeatLoadPortSample` power (`>= 0 W`; covers avionics, payload, heaters, and any caller-integrated planetary albedo/IR heat).
- **Explicit external boundary input (`Q_in,i`):**
  $$Q_{\mathrm{in},i} = Q_{\mathrm{int},i} + Q_{\mathrm{sol},i}$$
  Excludes pairwise internal conductive and radiative links because they cancel identically inside the network sum.

### 2.3 Integrator, Failure Guards & Conservation Telemetry

- **Augmented state vector** (dimension `N_th + 1`):
  $$y_{\mathrm{th}}(t) = [T_0, \dots, T_{N_{\mathrm{th}}-1},\ E_{\mathrm{boundary}}]^T, \qquad \dot E_{\mathrm{boundary}} = \sum_{i=0}^{N_{\mathrm{th}}-1} \big(Q_{\mathrm{in},i} - Q_{\mathrm{space},i}\big)$$
  Integrating $E_{\mathrm{boundary}}$ inside the same RK45 step keeps the conservation residual strictly solver-consistent without post-hoc quadrature.
- Adaptive bounded Dormand–Prince RK45 (matching repository `max_rejected_per_step`, `max_total_steps`, `h_min_s`, `h_max_s` pattern) with event splitting at every `EnvironmentPortSample` / `HeatLoadPortSample` edge (`start_s`, `end_s`).
- **Positive-temperature validation (distinguished by failure class):**
  - Initial configuration `T_i(0) <= 0 K`, `C_i <= 0`, negative `g_w_k` / `k_rad_w_k4` / `A_r` / `A_s`, or `alpha`/`eps` outside `[0, 1]` -> `InvalidConfig`.
  - Oversized intermediate RK45 trial stage yielding `T_i <= 0 K` -> **reject the numerical trial step and shrink `h`** (counts toward `max_rejected_per_step`; does NOT immediately abort a physically valid cooling curve).
  - Repeated inability to find a valid positive-temperature step at `h_min_s` -> `StepSizeUnderflow` (or `MaxStepsExceeded` if total/reject budget is exhausted).
  - Non-finite inputs, `T^4` overflow (`!std::isfinite(t2) || !std::isfinite(t4)`), or non-finite derivatives -> `NumericalError`.
- **Stiffness handling (v0.1):** no arbitrary `G/C` or `K_rad * T³ / C` heuristic threshold is applied. Bounded RK45 step rejection handles stiff networks deterministically, terminating with `StepSizeUnderflow` or `MaxStepsExceeded` when configured step/rejection budgets prevent progress (implicit solver deferred to a future slice).
- **Conservation classification (`ThermalSnapshot`):**
  - Closed adiabatic network (`Q_in,i == 0` and `eps_i * A_r_i == 0` for all nodes): `total_thermal_energy_j = sum_i C_i * T_i` tagged `ConservedCheck` (internal conductive + radiative exchanges cancel pairwise).
  - Open network (any active source or space radiation): `total_thermal_energy_j` tagged `DiagnosticOnly`; cumulative boundary balance residual $R_{\mathrm{th}} = \sum_i C_i(T_i(t_1) - T_i(t_0)) - (E_{\mathrm{boundary}}(t_1) - E_{\mathrm{boundary}}(t_0))$ is exposed as telemetry (`energy_balance_residual_j`).

### 2.4 Planned Module Layout (Phase 5A)

```text
physics/thermal/
└── thermal_network.hpp          # constants, node/link structs, rhs, validation, energy residual
simulation/
└── thermal_runner.hpp           # bounded rk45, event splitting at flux/eclipse edges, snapshots
tests/analytical/
└── test_thermal_network.cpp     # Vectors 5A-1..5A-3 + error/stiffness/boundary guards
```

---

## 3. Phase 5B — Electrical Power Subsystem (EPS v0.4)

### 3.1 Complete Value-Type Contracts

All EPS types live in `physics/power/eps_bus.hpp` and reuse neutral headers `physics/environment/environment_port.hpp` and `physics/ports/heat_load_port.hpp` (zero dependency on `physics/thermal/` or `simulation/actuated_6dof_runner.hpp`).

**`SolarArraySpec`** (canonically sorted by unique `id` before accumulating `P_gen`):

| Field | Units / Type | Validation Contract |
| --- | --- | --- |
| `id` | `std::string` | Non-empty, unique across `arrays` (duplicates → `InvalidConfig`) |
| `area_m2` | `m²` (`double`) | Finite, `>= 0` |
| `eta_pv` | `1` (`double`) | Per-array conversion efficiency (finite, in `(0, 1]`; never ambiguously global) |
| `normal_b` | unit `Vec3` (`F_CM` / `F_S` parallel) | Finite nonzero outward normal (normalized on compile) |

**`PowerLoadSample`** (half-open `[start_s, end_s)` demand):

| Field | Units / Type | Validation Contract |
| --- | --- | --- |
| `load_id` | `std::string` | Non-empty |
| `start_s`, `end_s` | `s` (`double`) | Finite, `end_s > start_s` |
| `power_w` | `W` (`double`) | Finite, `>= 0` |

- Distinct `load_id` entries may overlap and sum additively.
- Overlapping intervals for the **same** `load_id` are rejected with `InvalidConfig` (no silent replacement or priority override).
- Active loads are sorted canonically by `(load_id, start_s, end_s, power_w)`.

**`BatterySpec`** (aggregate Coulomb-counting storage model):

| Field | Units / Type | Validation Contract |
| --- | --- | --- |
| `energy_capacity_j` | `J` (`double`) | Finite, strictly positive (`> 0`) |
| `initial_energy_j` | `J` (`double`) | Finite, satisfies `soc_min * E_cap <= initial_energy_j <= soc_max * E_cap` |
| `soc_min`, `soc_max` | `1` (`double`) | Finite, `0 <= soc_min <= soc_max <= 1` |
| `eta_charge`, `eta_discharge` | `1` (`double`) | Finite, in `(0, 1]` |
| `max_charge_power_w` | `W` (`double`) | Finite, `>= 0` (bus-side charge input cap) |
| `max_discharge_power_w` | `W` (`double`) | Finite, `>= 0` (bus-side discharge output cap) |

**`EpsConfig`**:

| Field | Type / Default | Semantics |
| --- | --- | --- |
| `arrays` | `std::vector<SolarArraySpec>` | May be empty (zero generation) |
| `battery` | `BatterySpec` | Aggregate battery state and limits |
| `environment_samples` | `std::vector<EnvironmentPortSample>` | Strictly binary `shadow_factor ∈ {0.0, 1.0}`; required at `t = 0` and over `[t_s, target_t_s)` when `!arrays.empty()` |
| `loads` | `std::vector<PowerLoadSample>` | May be empty (zero demand) |
| `battery_loss_node_id` | `std::string` (`""` = unmapped) | Optional thermal node target for `battery_loss_heat_w` export |
| `shunt_heat_node_id` | `std::string` (`""` = unmapped) | Optional thermal node target for `shunt_heat_w` export |
| `load_heat_fractions` | `std::map<std::string, std::pair<std::string, double>>` | Optional `load_id -> (node_id, fraction ∈ [0, 1])` export mapping |
| `max_events` | `std::size_t` (`100000`) | Hard upper bound on segment/event iterations (`> 0`) |
| `first_law_abs_tol_j` | `double` (`1e-9`) | Finite, `> 0` absolute energy-balance tolerance |
| `first_law_rel_tol` | `double` (`1e-12`) | Finite, `> 0` relative energy-balance tolerance |

### 3.2 Exact Bus Equations & Aggregate Load-Shedding Semantics

Single regulated DC bus using §2.2's spacecraft-to-Sun convention $\hat u_{\odot,I}$ and rotated panel normal $\hat n_{\mathrm{pv},k,I} = \mathbf{R}_{BI}\hat n_{\mathrm{pv},k,B}$:

$$P_{\mathrm{gen}}(t) = \nu_{\mathrm{shadow}} \sum_k \eta_{\mathrm{pv},k} A_{\mathrm{pv},k} S(d) \max(0, \hat n_{\mathrm{pv},k,I} \cdot \hat u_{\odot,I}), \qquad P_{\mathrm{load}}(t) = \sum_\ell P_\ell(t)$$

Operating modes (`E_min = soc_min * E_cap`, `E_max = soc_max * E_cap`):
- **Surplus ($P_{\mathrm{gen}} \ge P_{\mathrm{load}}$):**
  - $P_{\mathrm{chg,bus}} = \min(P_{\mathrm{gen}} - P_{\mathrm{load}}, P_{\mathrm{chg,max}})$ if $E_{\mathrm{bat}} < E_{\max}$, else `0.0`.
  - $P_{\mathrm{shunt}} = (P_{\mathrm{gen}} - P_{\mathrm{load}}) - P_{\mathrm{chg,bus}} \ge 0$.
  - $\dot E_{\mathrm{bat}} = \eta_{\mathrm{chg}} P_{\mathrm{chg,bus}} \ge 0$, $Q_{\mathrm{bat,loss}} = (1 - \eta_{\mathrm{chg}}) P_{\mathrm{chg,bus}} \ge 0$.
  - $P_{\mathrm{delivered}} = P_{\mathrm{load}}$, $P_{\mathrm{deficit}} = 0$, `load_shed_active = false`.
- **Deficit ($P_{\mathrm{gen}} < P_{\mathrm{load}}$):**
  - Required battery bus draw $P_{\mathrm{req}} = P_{\mathrm{load}} - P_{\mathrm{gen}} > 0$.
  - $P_{\mathrm{dis,bus}} = \min(P_{\mathrm{req}}, P_{\mathrm{dis,max}})$ if $E_{\mathrm{bat}} > E_{\min}$, else `0.0`.
  - $\dot E_{\mathrm{bat}} = -P_{\mathrm{dis,bus}} / \eta_{\mathrm{dis}} \le 0$, $Q_{\mathrm{bat,loss}} = (1/\eta_{\mathrm{dis}} - 1) P_{\mathrm{dis,bus}} \ge 0$.
  - $P_{\mathrm{delivered}} = P_{\mathrm{gen}} + P_{\mathrm{dis,bus}}$, $P_{\mathrm{deficit}} = P_{\mathrm{req}} - P_{\mathrm{dis,bus}} \ge 0$, $P_{\mathrm{shunt}} = 0$.
  - **Aggregate-only load shedding:** `load_shed_active = (P_deficit > 0.0)`. Phase 5B reports total unserved demand $P_{\mathrm{deficit}}$ and does **not** select or prioritize individual loads. Per-load priority shedding is deferred.

### 3.3 Exact Event-Driven Propagation with Double-Double Logical Time

Because inputs are piecewise-constant and the single battery-energy ODE has constant $\dot E_{\mathrm{bat}}$ within each operating mode, **`EpsRunner` does not use RK45**.

Internal logical time uses a normalized non-overlapping **double-double** pair `dd_t { double hi; double lo; }` (`|lo| <= 0.5 * ulp(hi)`, ~106-bit significand, relative precision $\varepsilon_{\mathrm{dd}} \approx 2^{-105} \approx 2.47\times 10^{-32}$). Unlike an arbitrary-precision expansion, double-double precision is finite and bounded; the solver explicitly **fails closed** rather than silently dropping sub-`dd` increments.

Normative double-double primitives (no pre-rounded three-operand `two_sum` calls):
- `two_sum(a, b)`: `s = a + b; bb = s - a; e = (a - (s - bb)) + (b - bb); return {s, e};`
- `quick_two_sum(a, b)` (`|a| >= |b|`): `s = a + b; e = b - (s - a); return {s, e};`
- `dd_add(a, b)`: `sh, sl = two_sum(a.hi, b.hi); th, tl = two_sum(a.lo, b.lo); sl += th; sh, sl = quick_two_sum(sh, sl); sl += tl; return quick_two_sum(sh, sl);`
- `dd_sub(a, b)`: `return dd_add(a, {-b.hi, -b.lo});`
- `dd_cmp(a, b)`: lexicographical comparison of normalized `(hi, lo)` pairs.

Error bound (replaces any claim of unbounded exactness):

$$\left|\sum_k \Delta t_k - (t_{\mathrm{logical,end}} - t_{\mathrm{logical,start}})\right| \le O(\varepsilon_{\mathrm{dd}})\cdot\max(1.0, |t_{\mathrm{logical,end}}|)$$

Algorithm (bounded by `max_events`):

1. Compute `dt_target_dd = dd_sub({target_t_s, 0.0}, t_dd)`. Stop when `dd_cmp(dt_target_dd, {0.0, 0.0}) <= 0`.
2. Find `dt_sched_dd = min(dt_target_dd, earliest positive dd_sub({edge, 0.0}, t_dd))` over all environment and load schedule boundaries (zero low-word cancellation loss).
3. Evaluate constant bus mode powers at logical time `t_dd` using current `E_bat` (solar arrays sorted canonically by `id`; active loads sorted by `(load_id, start_s, end_s, power_w)`).
4. Compute predicted saturation duration `dt_sat` (`double`, converting `dt_sched = dt_sched_dd.hi`):
   - Charging ($\dot E_{\mathrm{bat}} > 0$): `dt_sat = (E_max - E_bat) / (eta_chg * P_chg_bus)`.
   - Discharging ($\dot E_{\mathrm{bat}} < 0$): `dt_sat = (E_bat - E_min) / (P_dis_bus / eta_dis)`.
   - Idle / already saturated: `dt_sat = +inf`.
5. Select `hits_sat = (dt_sat > 0.0 && dd_cmp({dt_sat, 0.0}, dt_sched_dd) <= 0)` and `dt_dd = hits_sat ? dd_t{dt_sat, 0.0} : dt_sched_dd`. Set `dt = dt_dd.hi`.
6. **Fail-closed double-double progress guard:** compute `t_next_dd = dd_add(t_dd, dt_dd)`. If `dt <= 0.0` or `dd_cmp(t_next_dd, t_dd) <= 0` (e.g., `t = (1e8, 1e-9)` with `dt = 1e-26`), **do NOT credit any energy or alter `E_bat`** — fail closed with `SimStatus::StepSizeUnderflow` (`"event duration below double-double time resolution"`).
7. **Uniform exactly-once energy accounting** (identical code path for normal and sub-double-ULP segments; all six channels updated):
   - `E_gen += P_gen * dt`
   - `E_del += P_delivered * dt`
   - `E_shunt += P_shunt * dt`
   - `E_loss += Q_bat_loss * dt`
   - `E_def += P_deficit * dt`
   - If `hits_sat`, snap `E_bat` to exact `E_max` (charging) or `E_min` (discharging); else update `E_bat += dE_bat_dt * dt` (failing closed with `NumericalError` if out of bounds beyond `1e-12 * E_cap`).
8. **Thermal export handling (canonical `(node_id, source_id)` order, no zero-duration `[t, t)` intervals):**
   - Let `t_prev_hi = t_dd.hi`. Commit `t_dd = t_next_dd`.
   - If `t_dd.hi > t_prev_hi` (`dt_repr = t_dd.hi - t_prev_hi > 0`): record `last_repr_interval = [t_prev_hi, t_dd.hi)`. For each mapped heat channel in canonical `(node_id, source_id)` order, emit `power_w = (heat_w * dt + pending_heat_j[key]) / dt_repr` on `[t_prev_hi, t_dd.hi)` and zero `pending_heat_j[key]`.
   - If `t_dd.hi == t_prev_hi` (sub-double-ULP segment): accumulate `pending_heat_j[key] += heat_w * dt` without emitting `[t, t)`.
9. Repeat from step 1 until `dd_cmp(dd_sub({target_t_s, 0.0}, t_dd), {0.0, 0.0}) <= 0`.
10. **Terminal pending-heat finalization (prevents lost heat on terminal sub-ULP events):**
    - After exiting the loop, if any `pending_heat_j[key] > 0.0`:
      - If this call produced a representable interval `[last_start, last_end)` (`last_end > last_start`), merge `pending_heat_j[key]` into the final exported sample for `key` (or append a new sample on `[last_start, last_end)` if none existed for `key`) via `new_power_w = (old_power_w * dt_last + pending_j) / dt_last`, then zero `pending_heat_j[key]` (timing approximation documented: sub-ULP tail smeared over final representable interval to preserve total integrated thermal energy).
      - If the **entire** `run_until()` call stayed inside one sub-double-ULP window (zero representable interval existed in this call), retain `pending_export_heat_j` and set `has_unflushed_pending_heat = true` so Phase 5C carries it cleanly into the next call rather than dropping it or emitting `[t, t)`.

### 3.4 Complete `EpsSnapshot` & First-Law Accounting Contract

Cumulative First-Law residual:

$$R_{\mathrm{eps}} = E_{\mathrm{gen}} - \big(E_{\mathrm{del}} + (E_{\mathrm{bat}} - E_{\mathrm{bat},0}) + E_{\mathrm{shunt}} + E_{\mathrm{loss}}\big)$$

Tolerance: `tol = first_law_abs_tol_j + first_law_rel_tol * max({1.0, E_gen, E_del, |E_bat - E_0|, E_shunt, E_loss})`.

- **Fail-closed rule:** if any power/energy/residual is non-finite **or** `|R_eps| > tol`, fail closed with `SimStatus::NumericalError` and `derived_telemetry_valid = false`. `first_law_energy_balance_tag` is set to `ConservedCheck` **only** when `|R_eps| <= tol` and all snapshot fields are finite.
- `battery_stored_energy_tag` is `DiagnosticOnly` whenever generation, loads, or losses are active (and `ConservedCheck` only for completely idle zero-gen/zero-load coast).

`EpsSnapshot` fields:
- Status & timing: `status`, `time_s` (`t_dd.hi`), `time_lo_s` (`t_dd.lo`), `last_accepted_time_s`, `snapshot_boundary_mode` (`"right_continuous"` when an environment sample covers `[t_final, ...)`, or `"left_limit_end"` when `!arrays.empty()` and `t_final` is the exact closing endpoint of the final half-open environment interval — **both** environment and load schedules are evaluated using that same single side so instantaneous bus powers, losses, and exports are never mixed left/right), `derived_telemetry_valid`, `event_count`, `error`.
- Battery state: `battery_energy_j`, `battery_initial_energy_j`, `soc`, `at_soc_min`, `at_soc_max`.
- Instantaneous powers (`W`): `p_gen_w`, `p_load_w`, `p_delivered_w`, `p_chg_bus_w`, `p_dis_bus_w`, `p_shunt_w`, `p_deficit_w`, `battery_loss_heat_w`, `shunt_active`, `load_shed_active`.
- Cumulative energies (`J`): `energy_generated_j`, `energy_delivered_j`, `energy_shunted_j`, `battery_loss_energy_j`, `energy_deficit_j`, `first_law_energy_balance_j`.
- Tags: `first_law_energy_balance_tag`, `battery_stored_energy_tag`.
- Exported heat intervals (`std::vector<HeatLoadPortSample>`): `exported_heat_loads` — canonically sorted by `(node_id, source_id, start_s, end_s)`, containing **only newly generated intervals from the most recent `run_until()` / `step()` call** (never duplicates prior calls; callers accumulate history if needed).
- Sub-ULP pending heat export (`std::map<std::pair<std::string, std::string>, double>`): `pending_export_heat_j` (keyed by `(node_id, source_id)`) plus `has_unflushed_pending_heat` flag (true only when an entire call stayed within one sub-double-ULP window with no representable interval to merge into).
- Suppression flag: `per_load_heat_suppressed_by_load_shed`.

### 3.5 Thermal Export Mapping & PV-Loss Scope

- Standalone `EpsRunner` validates mapped `node_id` strings are non-empty (`InvalidConfig` if empty when mapping enabled); verifying those IDs exist inside a `ThermalNetwork` is **Phase 5C's (`SystemBudgetRunner`) responsibility**.
- When `battery_loss_node_id` is non-empty, segments emit `source_id = "eps_battery_loss"` using `Q_bat_loss` (buffered via `pending_export_heat_j` if sub-ULP).
- When `shunt_heat_node_id` is non-empty, segments emit `source_id = "eps_shunt_dump"` using `P_shunt` (buffered if sub-ULP).
- When `load_heat_fractions` maps a `load_id`, per-load heat `fraction * power_w` is exported **only** when `p_deficit_w == 0.0`; under aggregate-only load shedding (`p_deficit_w > 0.0`), per-load heat export is omitted and `per_load_heat_suppressed_by_load_shed = true` (prevents fabricating per-load allocation).
- **PV conversion losses explicitly deferred:** Phase 5B does **not** automatically convert `(1 - eta_pv)` solar irradiance into thermal `HeatLoadPortSample`, preventing double-counting against Phase 5A solar-absorbing surfaces.

### 3.6 Validation, Ordering & Numerical Failure Behavior

- Duplicate `SolarArraySpec::id`, empty IDs, `eta` outside `(0, 1]`, negative areas/powers, invalid SoC ordering, `initial_energy_j` outside `[E_min, E_max]`, overlapping same-`load_id` intervals, fractional `shadow_factor` (not `0.0` or `1.0`), overlapping/missing `EnvironmentPortSample` at `t = 0` or over `[t_s, target_t_s)` (when `!arrays.empty()`), invalid `load_heat_fractions` (`fraction` outside `[0, 1]` or empty `node_id`), or zero-duration `run_until(0.0)` with `!derived_telemetry_valid` → `InvalidConfig`.
- Non-finite inputs/intermediates/powers/energies/residuals → `NumericalError`.
- Exhausting `max_events` → `MaxStepsExceeded` with synced last-accepted snapshot (`derived_telemetry_valid` verified).
- Terminal failure status is sticky across subsequent `run_until()` / `step()` calls.

### 3.7 Planned Module Layout & Phase 5B Acceptance Criteria

```text
physics/environment/
└── environment_port.hpp         # neutral EnvironmentPortStatus, EnvironmentPortSample & validation
physics/ports/
└── heat_load_port.hpp           # neutral HeatLoadPortSample (zero thermal dependency)
physics/thermal/
└── thermal_network.hpp          # re-includes neutral port headers (Phase 5A API preserved)
physics/power/
└── eps_bus.hpp                  # SolarArraySpec, PowerLoadSample, BatterySpec, bus solver, First-Law residual
simulation/
├── thermal_runner.hpp           # Phase 5A RK45 thermal runner (frozen)
├── eps_runner.hpp               # exact compensated event-driven propagator, exports, snapshots
└── system_budget_runner.hpp     # Phase 5C thin read-only adapter (Actuated6DofSnapshot + Env -> 5B -> 5A)
tests/analytical/
└── test_eps_bus.cpp             # Vectors 5B-1..5B-2 + boundary/sub-ULP/export/failure suites
tests/numerical/
└── test_phase5_coupled.cpp      # Phase 5C orbit-eclipse -> EPS -> thermal node conservation
```

Mandatory Phase 5B acceptance tests (`test_eps_bus.cpp`, preserving all 21 existing `CTest` targets):
1. Vectors `5B-1` and `5B-2` (with independent high-precision cross-check).
2. Empty/full initial battery and exact `P_gen == P_load` steady state.
3. Charge and discharge power-limit caps (`P_chg_max`, `P_dis_max` active).
4. Battery resting at both `soc_min` and `soc_max` boundaries (shunt vs brownout).
5. Brownout with insufficient battery discharge power (`P_deficit > 0`, `load_shed_active = true`).
6. No-array (`arrays.empty()`) and no-load (`loads.empty()`) configurations.
7. Solar normal rotation and binary eclipse transitions (`shadow_factor ∈ {0, 1}`; reject `0.5`).
8. Overlapping distinct `load_id` aggregation, deterministic ordering, and same-`load_id` overlap rejection.
9. Invalid battery bounds, efficiencies, powers, solar geometry, missing `t = 0` env, and zero-duration completion guard.
10. Environment and load schedule boundary transitions (including transition exactly at `target_t_s`, asserting `snapshot_boundary_mode`) + `max_events` failure snapshot sync.
11. Sub-ULP charge saturation at large timestamp (e.g., `t = 1e8 s`): assert exact `time_hi + time_lo` progression, no double-counted elapsed time, and First-Law residual within tolerance.
12. Sub-ULP discharge saturation with nonzero `P_deficit`: assert `energy_deficit_j` credited accurately alongside all other channels.
13. Multiple consecutive sub-ULP saturation events preserving total logical elapsed time and energy conservation.
14. Energy-equivalent thermal export: verify sub-ULP heat enters `pending_export_heat_j`, never emits `[t, t)`, and flushes cleanly into the next representable interval with exact integrated energy.
15. Repeated `run_until()` calls emit only new intervals (zero duplicates across calls).
16. First-Law residual verified across multi-event charge → shunt → discharge → load-shed sequences.
17. Increment below double-double ULP (e.g., `t = (1e8, 1e-9)`, `dt = 1e-26`): fails closed with `StepSizeUnderflow` without silently crediting elapsed energy or leaving time frozen.
18. Schedule-edge subtraction with significant low-word cancellation (e.g., `t = (1e8, -1e-10)`, `edge = 1e8`): reaches exact target boundary without premature termination.
19. Terminal sub-ULP saturation at `target_t_s` with unchanged `t_dd.hi`: merges pending heat into the final representable interval (`pending_export_heat_j` cleared, `has_unflushed_pending_heat == false`, zero lost heat).
20. Simultaneous environment/load endpoint, environment-only endpoint, load-only endpoint, and succeeding-interval boundary: all instantaneous snapshot values obey one consistent `snapshot_boundary_mode`.

---

## 4. Tool-Verified Analytical Test Vectors

*Verification engines:* `PYTHON_EXEC: PASS` (Python 3.14, 50-digit `decimal.Decimal` exact + independent `float64` RK4 / composite Simpson quadrature cross-check). `WOLFRAM_MCP: UNAVAILABLE` in this session; independent high-precision or symbolic cross-check (tool-neutral: Wolfram, SymPy/mpmath, or equivalent) is retained in §6 before closing Phase 5A.

### Vector 5A-1 — Single-Node Radiative Equilibrium & Cooling Transient

Parameters: $C = 1000.0\ \mathrm{J/K}$, $A_r = 1.0\ \mathrm{m^2}$, $\varepsilon = 0.85$, $Q_{\mathrm{int}} = 150.0\ \mathrm{W}$, $\alpha = 0.30$, $A_s = 0.5\ \mathrm{m^2}$, $S_0 = 1361.0\ \mathrm{W/m^2}$ (normal incidence, sunlit).
- $\sigma = 5.67037441918442945397 \times 10^{-8}\ \mathrm{W/(m^2\cdot K^4)}$.
- $Q_{\mathrm{sol}} = 204.15\ \mathrm{W}$, $Q_{\mathrm{in}} = 354.15\ \mathrm{W}$.
- Steady-state equilibrium ($T_{\mathrm{sink}} = 0\ \mathrm{K}$): **`T_eq = 292.778476083168816 K`** (residual `0.0 W`).
- Steady-state equilibrium ($T_{\mathrm{sink}} = 3\ \mathrm{K}$): **`T_eq = 292.778476890046284 K`** (residual `-2.0e-47 W`).
- Pure cooling transient ($Q_{\mathrm{in}} = 0$, $T_{\mathrm{sink}} = 0$, $T(0) = 300.0\ \mathrm{K}$, $t = 3600.0\ \mathrm{s}$):
  $$T(t) = \left(T_0^{-3} + \frac{3\varepsilon\sigma A_r}{C}t\right)^{-1/3}$$
  **`T(3600) = 121.496829101587706 K`** (independent RK4 `dt = 1 s`: `121.496829101587835 K`, `rel = 1.110e-15`).

### Vector 5A-2 — Two-Node Conductive Network (Closed Energy Conservation)

Parameters: adiabatic space boundaries ($\varepsilon_1 = \varepsilon_2 = 0$, $Q_{\mathrm{in}} = 0$), $C_1 = 400.0\ \mathrm{J/K}$, $C_2 = 600.0\ \mathrm{J/K}$, $G_{12} = 2.0\ \mathrm{W/K}$, $T_1(0) = 350.0\ \mathrm{K}$, $T_2(0) = 250.0\ \mathrm{K}$.
- $T_{\mathrm{eq}} = 290.0\ \mathrm{K}$, $\tau = 120.0\ \mathrm{s}$.
- At $t = 120.0\ \mathrm{s}$: **`T_1(120) = 312.072766470286524 K`**, **`T_2(120) = 275.284822353142317 K`**, `dE = 0.0 J` (`ConservedCheck`, `E_total = 290000.0 J`).

### Vector 5A-3 — Two-Node Pure Radiative Exchange (Closed Energy Conservation)

Parameters: adiabatic space boundaries ($\varepsilon_1 = \varepsilon_2 = 0$, $Q_{\mathrm{in}} = 0$), $C_1 = 400.0\ \mathrm{J/K}$, $C_2 = 600.0\ \mathrm{J/K}$, explicit symmetric link $K_{\mathrm{rad},12} = 1.0 \times 10^{-7}\ \mathrm{W/K^4}$, $T_1(0) = 350.0\ \mathrm{K}$, $T_2(0) = 250.0\ \mathrm{K}$.
- Equilibrium asymptote: $T_{\mathrm{eq}} = 290.0\ \mathrm{K}$, total energy $E = 290000.0\ \mathrm{J}$ (`ConservedCheck`).
- Mid-transient at $t = 30.0\ \mathrm{s}$: **`T_1(30) = 306.291973734367161 K`**, **`T_2(30) = 279.138684177088692 K`**.
- Cross-check: RK4 `dt=0.1` vs `dt=0.01` `diff = 6.332e-11 K`; independent separable integral $t(T_1) = \int_{T_1(0)}^{T_1} \frac{C_1}{K_{\mathrm{rad}}(T_2(u)^4 - u^4)}\,du$ (`n=40000` Simpson) returns `29.999999999999307 s` (`err = 6.928e-13 s`); energy drift `dE = 5.821e-11 J` (`rel = 2.0e-16`); independent 50-digit check agrees to `3.43e-13 K` (`T_1 = 306.291973734366818 K`) and `9.62e-14 K` (`T_2 = 279.138684177088788 K`).

### Vector 5B-1 — EPS Charging, Discharging & First-Law Balance

Parameters: $A_{\mathrm{pv}} = 2.0\ \mathrm{m^2}$, $\eta_{\mathrm{pv}} = 0.28$, $S_0 = 1361.0\ \mathrm{W/m^2}$, $\theta = 30^\circ$ ($\cos\theta = \sqrt{3}/2$), $P_{\mathrm{load}} = 200.0\ \mathrm{W}$, $E_{\mathrm{cap}} = 720000.0\ \mathrm{J}$ (`200 Wh`), $E_{\mathrm{bat}}(0) = 360000.0\ \mathrm{J}$ (`SoC = 0.50`), $\mathrm{SoC} \in [0.20, 1.00]$, $\eta_{\mathrm{chg}} = 0.90$, $\eta_{\mathrm{dis}} = 0.92$, $P_{\mathrm{chg,max}} = P_{\mathrm{dis,max}} = 500.0\ \mathrm{W}$.
- Sunlit `t ∈ [0, 600)` s:
  - **`P_gen = 660.049921748347759 W`**, **`P_chg_bus = 460.049921748347759 W`**, **`Q_loss_sun = 46.004992174834776 W`**.
  - **`E_bat(600) = 608426.957744107790 J`** (`SoC = 0.845037441311261`), residual `R_sun = 0.0 J`.
- Eclipse `t ∈ [600, 1200]` s:
  - **`Q_loss_ecl = 17.391304347826087 W`**.
  - **`E_bat(1200) = 477992.175135412138 J`** (`SoC = 0.663878021021406`), residual `R_ecl = -2.0e-45 J`.

### Vector 5B-2 — Shunt & SoC-Floor Event-Split Times

Using Vector 5B-1 powers and $E_{\mathrm{cap}} = 720000.0\ \mathrm{J}$:
- Charging from `SoC = 0.95` to `SoC_max = 1.00`: **`t_to_full = 86.947085759706811 s`**, then `P_shunt = 460.049921748347759 W`, `dE_bat/dt = 0.0`.
- Discharging in eclipse from `SoC = 0.25` to `SoC_min = 0.20`: **`t_to_empty = 165.600000000000000 s`**, then `P_deficit = 200.0 W`, `dE_bat/dt = 0.0`, `load_shed_active = true`.

### Vector 5C — Coupled EPS Battery Loss → Adiabatic Thermal Node

Battery loss from Vector 5B-1 routed via `HeatLoadPortSample` into an adiabatic node ($C_{\mathrm{bat}} = 2000.0\ \mathrm{J/K}$, $T(0) = 290.0\ \mathrm{K}$):
- At `t = 600 s`: **`T_bat(600) = 303.801497652450433 K`**.
- At `t = 1200 s`: **`T_bat(1200) = 309.018888956798259 K`**, total thermal energy gain **`dE_th = 38037.777913596518 J`**, matching integrated `Q_bat_loss` identically.

---

## 5. Deferred Slices (Separate Specs Required)

| Slice | Reason Kept Separate |
| --- | --- |
| Sandboxed scripting | Introduces untrusted code execution, memory/CPU caps, and filesystem/network isolation requirements |
| FEA/CFD export adapters | Format interoperability and mesh/BC semantic mapping belong outside the physics kernel |
| Desktop UI / OCCT | Large GUI and CAD-kernel dependency boundary; scope after Phase 5A–5C interfaces stabilize |
| Bidirectional thermal ↔ EPS derating | Requires explicit convergence tolerances, iteration caps, and stability checks across coupled states |

---

## 6. Definition of Done

### Phase 5A (Independent Freeze & Acceptance Gate)
1. Zero modifications to frozen Phase 0–4 headers or tests; all 20 existing `CTest` targets remain green.
2. Standalone `physics/thermal/thermal_network.hpp`, `simulation/thermal_runner.hpp`, and `tests/analytical/test_thermal_network.cpp` pass locally and across all 5 remote CI gates (`windows-msvc`, `linux-gcc`, `linux-clang`, `linux-sanitizers`, `docs-check`) in a signed commit.
3. Vectors `5A-1`, `5A-2`, and `5A-3` pass within documented tolerances; conservation tags strictly distinguish `ConservedCheck` (closed adiabatic) vs `DiagnosticOnly` (open), and `energy_balance_residual_j` uses the augmented `E_boundary` state.
4. Failure classes are distinguished and fail closed: `T_i(0) <= 0` / duplicate node IDs / invalid or duplicate links / self-links -> `InvalidConfig`, trial-stage `T_i <= 0` -> reject trial & shrink `h`, `h <= h_min_s` -> `StepSizeUnderflow`, non-finite/`T⁴` overflow -> `NumericalError`.
5. Environment sample-refinement convergence test passes (refining piecewise-constant `EnvironmentPortSample` intervals reduces response error relative to a fine reference).
6. Independent high-precision or symbolic cross-check (tool-neutral: Wolfram, mpmath/SymPy, or equivalent) recorded before closing Phase 5A.

### Phase 5B & 5C (Subsequent Slices)
1. Land as separate signed commits passing all 5 remote CI gates without mutating Phase 0–4 or Phase 5A contracts.
2. Vectors `5B-1`, `5B-2`, and `5C` pass; EPS First-Law balance `R_eps` tagged `ConservedCheck`, `battery_stored_energy_j` tagged `DiagnosticOnly`.
3. Sub-ULP saturation snapping matches Phase 4D discipline without silent overcharge or negative battery energy.

---

## 7. Repository Gate Note

GitHub currently reports `main` as unprotected without required status checks. Before adding contributors or starting Phase 5 implementation, consider enabling branch protection requiring `ci` and `docs-check` on `main`.
