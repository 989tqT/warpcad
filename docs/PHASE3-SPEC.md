# warpCAD Phase 3 Specification — Solar-System Multi-Body Gravity & Ephemeris Provenance

- Status: Draft v0.1 (planning baseline)
- Prerequisite: Phase 2 (2A–2D) complete at commit `6ae82a9` (5/5 remote CI checks passing, 13/13 `CTest` targets)
- Scope: headless C++20 celestial-body catalog, time-scale conversions (`UTC` / `TAI` / `TT` / `TDB`), ephemeris provenance contract, multi-body gravitational acceleration (barycentric & Battin/Cowell relative forms), and per-body impact detection. Zero GUI, Qt, Open CASCADE, or 3D rendering dependencies.
- Compatibility rule: Phase 1 (`State7`, `SimulationRunner`) and Phase 2 (`SpacecraftAssembly`, `AugmentedState`, `integrate_torque_free_rigid_body`, `RigidBodyRunner`) APIs remain intact.
- Normative parent docs: [SPEC-v0.1.md](SPEC-v0.1.md), [PHYSICS-CONVENTIONS.md](PHYSICS-CONVENTIONS.md), [PHASE2-SPEC.md](PHASE2-SPEC.md).

---

## 1. Phase 3 Scope & Explicit Non-Goals

Included:
- Time-scale conversion module (`core/time/time_scales.hpp`): explicit typed epochs (`UTC`, `TAI`, `TT`, `TDB`) backed by a versioned leap-second table with explicit validity bounds.
- Ephemeris provider abstraction (`environment/ephemeris_provider.hpp`) carrying mandatory `EphemerisProvenance` metadata (source, version, checksum, epoch, time scale, frame, units).
- Celestial body catalog (`environment/celestial_body.hpp`): `Sun`, `Earth`, `Moon`, `Mars`, `Jupiter`, plus `Custom Body` — verified JPL DE440 `GM` (`m³/s²`) constants.
- Two explicit environment modes:
  - **Custom Mode**: user-defined static or Keplerian celestial bodies in `F_I` (no real-world epoch accuracy claimed).
  - **Prescribed Analytical / Table Ephemeris Mode**: deterministic offline epoch-based provider (`IEphemerisProvider`). Future binary SPICE/BSP kernels plug cleanly behind this interface without network downloads inside the solver.
- Multi-body gravitational acceleration (`physics/gravity/multi_body_gravity.hpp`):
  - Direct barycentric summation in `F_I`.
  - Cancellation-free Battin `f(q)` third-body perturbation form relative to a central body $c$ (prevents catastrophic cancellation when $r_{sc} \ll R_{cj}$).
  - Per-body singularity / surface impact detection reporting offending body ID.
- Conservation telemetry classification distinguishing **prescribed time-varying N-body**, **static multi-body**, and **closed mutual N-body**.

Explicit non-goals for Phase 3:
- Atmospheric drag, solar radiation pressure (SRP), magnetic torque, gravity-gradient torque, reaction wheels, and complete open-system variable-mass rotational control-volume dynamics (Phase 4).
- Bundling multi-gigabyte JPL SPK binary kernels in the repository or fetching ephemeris data over the network at runtime.
- SOI-triggered discontinuous integration-frame switches (explicitly forbidden per [PHYSICS-CONVENTIONS.md](PHYSICS-CONVENTIONS.md) Section 2).
- GUI, 3D viewport, or Open CASCADE integration.

---

## 2. Celestial Body Catalog & Verified Constants

SI units strictly (`m³/s²` for `mu = GM`, `m` for equatorial radius). Primary `GM` values sourced from NASA JPL **DE440** (Earth equatorial radius from WGS84/EGM):

| Body ID | `mu` (`m³/s²`) | Notes / Source |
| --- | --- | --- |
| `sun` | `1.327124400412794e20` | JPL DE440 heliocentric GM |
| `earth` | `3.986004418e14` | Matches Phase 1 `earth_j2000()` (`min_radius_m = 6378137.0 m`) |
| `moon` | `4.902800118e12` | JPL DE440 lunar GM |
| `mars` | `4.2828375816e13` | JPL DE440 Mars system GM (`4.282837362e13` Mars proper) |
| `jupiter` | `1.267127641e17` | JPL DE440 Jupiter system GM |
| `custom` | User-provided `>= 0` | Validated finite; `min_radius_m > 0` required when `mu > 0` |

Note: every body entry must carry its `source` tag and `version`; visual texture/radius scaling in future UI layers must never override `mu` or `min_radius_m`.

---

## 3. Time Scales & Conversion Contract

`UTC`, `TAI`, `TT`, and `TDB` are **never** interchangeable. Use strongly-typed epoch structs (`UtcEpoch`, `TaiEpoch`, `TtEpoch`, `TdbEpoch`, storing Julian Date or seconds from J2000.0 in `float64`):

1. **`UTC -> TAI`**: `TAI = UTC + ΔAT(UTC)`.
   - Leap-second table carries explicit `table_version` and `valid_through_utc` metadata.
   - Dates before `1972-01-01` or past `valid_through_utc` must return an explicit validation error (or explicit caller opt-in flag) rather than silently extrapolating future leap seconds.
   - Verified anchor: from `2017-01-01T00:00:00Z` through current table validity (`2026-01-01`), `ΔAT = 37 s`.
2. **`TAI -> TT`**: `TT = TAI + 32.184 s` (exact IAU definition).
3. **`TT -> TDB`** (Phase 3 low-order analytical approximation, Fairhead-Bretagnon/USNO):
   $$\mathrm{TDB} - \mathrm{TT} \approx 0.001658\,\sin(g) + 0.000014\,\sin(2g)\ \text{[s]}$$
   $$g = 357.53^\circ + 0.98560028^\circ \cdot (\mathrm{JD}_{\mathrm{TT}} - 2451545.0)$$
   - Accuracy limit: `~30 μs` relative to full relativistic ephemeris realizations. Must be explicitly documented as `analytical_low_order_tdb` — not sub-microsecond SOFA/ERFA precision.

---

## 4. Ephemeris Provenance Contract

Every `IEphemerisProvider` implementation must expose immutable provenance metadata:

```cpp
struct EphemerisProvenance {
    std::string source;           // e.g. "custom_static", "analytic_kepler_v1", "jpl_de440"
    std::string version;          // exact dataset/table version string
    std::string checksum_sha256;  // optional hex digest for external files (empty for analytic)
    std::string reference_frame;  // must match "F_I" (ICRF/J2000-aligned)
    TimeScale time_scale;         // UTC, TAI, TT, or TDB
    std::string units;            // strictly "m, m/s"
    bool is_real_world_epoch;     // false for Custom Mode idealized scenarios
};
```

Invariants:
- `query(body_id, epoch_tdb)` returns `{ok, position_i_m, velocity_i_m_s, error}` with finite values strictly in `F_I` and SI (`m`, `m/s`).
- Unknown `body_id`, out-of-coverage epoch, or mismatched reference frame fails closed immediately.
- External ephemeris files (future Phase 3+ SPICE/table loaders) must enforce path/symlink/size validation before parsing and record `checksum_sha256`.

---

## 5. Multi-Body Gravitational Equations & Numerical Stability

### 5.1 Direct Barycentric Summation (Global `F_I`)

Used when integrating in Solar System Barycentric / global inertial `F_I`:

$$\vec a_{\mathrm{grav}}(\vec r, t) = -\sum_{j=1}^{M} \mu_j \frac{\vec r - \vec R_j(t)}{\|\vec r - \vec R_j(t)\|^3}$$

### 5.2 Central-Body Relative Form with Battin `f(q)` (Cancellation-Free)

When integrating spacecraft state $\vec r_{sc}$ relative to a dominant primary body $c$ (e.g., Earth-orbiting LEO perturbed by Moon/Sun where $r_{sc} \ll R_{cj}$), direct subtraction loses digits. Use the exact Battin (1987) third-body identity:

$$\vec R_{cj} = \vec R_j - \vec R_c, \qquad q_j = \frac{\vec r_{sc}\cdot(\vec r_{sc} - 2\vec R_{cj})}{\vec R_{cj}\cdot\vec R_{cj}}, \qquad f(q_j) = q_j \frac{3 + 3q_j + q_j^2}{1 + (1 + q_j)^{3/2}}$$

$$\vec a_{\mathrm{rel}} = -\frac{\mu_c}{\|\vec r_{sc}\|^3}\vec r_{sc} - \sum_{j \ne c} \frac{\mu_j}{\|\vec R_{cj} - \vec r_{sc}\|^3}\left(\vec r_{sc} + f(q_j)\,\vec R_{cj}\right)$$

Note: this is algebraically identical to the Cowell indirect term $\frac{\vec R_{cj} - \vec r_{sc}}{\|\vec R_{cj} - \vec r_{sc}\|^3} - \frac{\vec R_{cj}}{\|\vec R_{cj}\|^3}$ while eliminating catastrophic cancellation.

### 5.3 Per-Body Impact / Singularity Guard

Check every active body $j$ with `mu_j > 0`:
- If $\|\vec r - \vec R_j(t)\| \le \mathrm{min\_radius}_j$, fail the evaluation returning `{ok = false, impact_body_id = body_j.id}`.
- Non-finite positions, velocities, or accelerations fail closed with `SimStatus::NumericalError`.

---

## 6. Conservation Telemetry Classification (Multi-Body)

| System Type | `linear_momentum` | `angular_momentum` | `total_mechanical_energy` |
| --- | --- | --- | --- |
| Static multi-body (fixed `R_j`) | `diagnostic_only` | `diagnostic_only` (unless symmetric) | `conserved_check` ($E = \frac{1}{2}v^2 - \sum \mu_j / r_j$) |
| Prescribed-ephemeris N-body (`R_j(t)` external) | `diagnostic_only` | `diagnostic_only` | `diagnostic_only` (time-dependent Hamiltonian) |
| Closed mutual N-body (all bodies integrated) | `conserved_check` | `conserved_check` | `conserved_check` |

Never tag prescribed-ephemeris N-body energy as `conserved_check`.

---

## 7. Vertical-Slice Implementation Plan

```text
core/
└── time/
    └── time_scales.hpp              # Phase 3A: UTC/TAI/TT/TDB + versioned leap-second table

environment/
├── celestial_body.hpp               # Phase 3A: DE440 presets + Custom Body validation
└── ephemeris_provider.hpp           # Phase 3A: EphemerisProvenance + IEphemerisProvider + Static/Kepler providers

physics/
└── gravity/
    └── multi_body_gravity.hpp       # Phase 3B: barycentric sum, Battin f(q) relative, per-body impact

simulation/
└── multibody_runner.hpp             # Phase 3C: prescribed-ephemeris + static + closed mutual N-body runner

tests/
├── unit/test_time_and_ephemeris.cpp
└── analytical/test_multibody_gravity.cpp
```

No empty stubs before implementation starts.

---

## 8. Tool-Verified Analytical Test Vectors

All values below cross-verified in parallel via **Wolfram Cloud** (18–30 digit precision) and **Python 3.14** (`float64`), agreeing to `>= 15` significant digits.

### Vector 3A — Static Two-Center Symmetry & Energy Conservation

- Two equal masses `mu = 1.0e14 m³/s²` fixed at `(-2e7, 0, 0) m` and `(+2e7, 0, 0) m`.
- Evaluate at `r = (0, 1e7, 0) m`:
  - `a_x = 0.0 m/s²`, `a_z = 0.0 m/s²`
  - `a_y = -0.1788854381999832 m/s²`
  - Potential `phi = -8944271.909999159 J/kg`
- Orbit check: launching in `y-z` symmetry plane keeps `|x| <= 1e-9 m` and conserves total specific energy `E = 0.5 v² + phi` (`|ΔE / E| <= 1e-9`).

### Vector 3B — Earth–Moon CR3BP Collinear `L1` Equilibrium

- Verified JPL DE440 constants: `mu_Earth = 3.986004418e14 m³/s²`, `mu_Moon = 4.902800118e12 m³/s²`, `D = 384400000.0 m`.
- Mass ratio: `μ* = 0.012150584205210`
- Dimensionless synodic coordinate: `ξ_L1 = 0.836915132682808`
- Distance from Earth: `326380861.571754 m`; from Moon: `58019138.428246 m`
- Synodic angular rate: `ω = 2.665314400080890e-6 rad/s`
- Pass criterion: net effective rotating-frame acceleration at `L1` satisfies `|a_eff| <= 1e-11 m/s²`.

### Vector 3C — Third-Body Lunar Tidal Perturbation (Battin `f(q)` vs Cowell)

- Earth at origin, Moon at `(384400000.0, 0, 0) m`, LEO spacecraft at `(6778137.0, 0, 0) m`, `mu_Moon = 4.902800118e12 m³/s²`.
- Verified tidal acceleration along `+x`: `a_tidal_x = 1.201824195767183e-6 m/s²`.
- Pass criterion: Battin `f(q)` matches Cowell reference within `<= 1e-14` relative error (observed `1.76e-16` in Python cross-check).

### Vector 3D — Time-Scale Conversion (`2026-01-01T00:00:00Z`, `ΔAT = 37 s`)

- `JD_UTC = 2461041.5`
- `JD_TT = 2461041.500800741` (`+69.184 s` offset)
- `d = JD_TT - 2451545.0 = 9496.500800741 days`
- `TDB - TT = -7.9894740481e-5 s`
- Pass criterion: matches within `1e-11 s` on `TDB - TT`; round-trip `UTC -> TAI -> TT -> TAI -> UTC` recovers exact input within `1e-9 s`.

### Vector 3E — Per-Body Impact Detection

- Spacecraft far from Earth aimed straight into Moon (`r_min_moon = 1737400.0 m`): aborts cleanly with `SimStatus::ImpactOrSingularity` and `impact_body_id == "moon"`.

### Vector 3F — Closed Mutual 2-Body System

- Mutual Earth–Moon integration from barycentric initial conditions verifies simultaneous conservation of total linear momentum `P`, total angular momentum `L`, and total mechanical energy `E` (`<= 1e-9` relative).

---

## 9. Phase 3 Definition of Done

1. Phase 1 and Phase 2 APIs and all 13 existing `CTest` targets remain intact and green.
2. Time-scale conversions reject out-of-range leap-second dates and preserve explicit enum types.
3. Ephemeris providers expose full `EphemerisProvenance` and fail closed on unknown bodies or out-of-bounds epochs.
4. Vectors 3A–3F pass locally and across `windows-msvc`, `linux-gcc`, `linux-clang`, `linux-sanitizers`, and `docs-check` CI.
5. Prescribed-ephemeris N-body energy is strictly tagged `diagnostic_only`.
