# warpCAD Phase 3 Specification — Solar-System Multi-Body Gravity & Ephemeris Provenance

- Status: Accepted & Implemented v0.2 (Phase 3A `6b341dd`, Phase 3B `e52bcbf`, Phase 3C `9ff605b`; 5/5 remote CI checks passing, 16/16 `CTest` targets)
- Prerequisite: Phase 2 (2A–2D) complete at commit `6ae82a9` (5/5 remote CI checks passing, 13/13 `CTest` targets)
- Scope: headless C++20 celestial-body catalog, precision-preserving split-epoch time-scale conversions (`UTC` / `TAI` / `TT` / `TDB`), ephemeris provenance contract, multi-body gravitational acceleration (barycentric & Battin `f(q)` relative forms), and per-body impact detection. Zero GUI, Qt, Open CASCADE, or 3D rendering dependencies.
- Compatibility rule: Phase 1 (`State7`, `earth_j2000()`, `SimulationRunner`) and Phase 2 (`SpacecraftAssembly`, `AugmentedState`, `integrate_torque_free_rigid_body`, `RigidBodyRunner`) APIs and constants remain intact.
- Normative parent docs: [SPEC-v0.1.md](SPEC-v0.1.md), [PHYSICS-CONVENTIONS.md](PHYSICS-CONVENTIONS.md), [PHASE2-SPEC.md](PHASE2-SPEC.md).

---

## 1. Phase 3 Scope & Explicit Non-Goals

Included:
- Time-scale conversion module (`core/time/time_scales.hpp`): strongly-typed **split-epoch** structs (`UtcEpoch`, `TaiEpoch`, `TtEpoch`, `TdbEpoch`) backed by a versioned leap-second table derived from **IERS Bulletin C72** with explicit `23:59:60` UTC leap-second support.
- Ephemeris provider abstraction (`environment/ephemeris_provider.hpp`) carrying mandatory `EphemerisProvenance` metadata (explicitly separating `native_time_scale` from the `TdbEpoch` query contract).
- Celestial body catalog (`environment/celestial_body.hpp`): `Sun`, `Earth` (DE440), `Moon`, `Mars` (system GM), `Jupiter` (system GM), plus `Custom Body`. Legacy Phase 1 `earth_j2000()` GM is preserved separately as a compatibility constant.
- Two explicit environment modes:
  - **Custom Mode**: user-defined static or Keplerian celestial bodies in `F_I` (no real-world epoch accuracy claimed).
  - **Prescribed Analytical / Table Ephemeris Mode**: deterministic offline epoch-based provider (`IEphemerisProvider`). Future binary SPICE/BSP kernels plug cleanly behind this interface without network downloads inside the solver.
- Multi-body gravitational acceleration (`physics/gravity/multi_body_gravity.hpp`):
  - Direct barycentric summation in `F_I`.
  - Cancellation-free Battin `f(q)` third-body perturbation form relative to a central body $c$ (with explicit `q` domain and collision guards).
  - Per-body singularity / surface impact detection reporting offending body ID.
- Separate interfaces for **prescribed ephemeris** (external `R_j(t)`) vs **closed mutual N-body** (coupled integration of bodies + spacecraft) in Phase 3C.

Explicit non-goals for Phase 3:
- Atmospheric drag, solar radiation pressure (SRP), magnetic torque, gravity-gradient torque, reaction wheels, and complete open-system variable-mass rotational control-volume dynamics (Phase 4).
- Bundling multi-gigabyte JPL SPK binary kernels or fetching ephemeris data over the network at runtime.
- SOI-triggered discontinuous integration-frame switches (explicitly forbidden per [PHYSICS-CONVENTIONS.md](PHYSICS-CONVENTIONS.md) Section 2).
- GUI, 3D viewport, or Open CASCADE integration.

---

## 2. Celestial Body Catalog & Verified Constants

SI units strictly (`m³/s²` for `mu = GM`, `m` for equatorial radius). Primary `GM` values follow **NASA JPL DE440** (`ssd.jpl.nasa.gov/astro_par.html`):

| Body ID | `mu` (`m³/s²`) | Provenance / Notes |
| --- | --- | --- |
| `sun` | `1.327124400412794e20` | JPL DE440 heliocentric GM |
| `earth` | `3.98600435507e14` | **JPL DE440 Earth GM** (`398600.435507 km³/s²`; WGS84 equatorial radius `6378137.0 m`) |
| `earth_legacy_p1` | `3.986004418e14` | Legacy Phase 1 compatibility constant (`earth_j2000()` preserved unchanged; **not** DE440) |
| `moon` | `4.902800118e12` | JPL DE440 lunar GM (`4902.800118 km³/s²`; mean radius `1737400.0 m`) |
| `mars` | `4.2828375816e13` | JPL DE440 **Mars system** GM (`42828.37362e9` Mars proper) |
| `jupiter` | `1.267127641e17` | JPL DE440 **Jupiter system** GM |
| `custom` | User-provided `>= 0` | Validated finite; `min_radius_m > 0` required when `mu > 0` |

Visual texture/radius scaling in future UI layers must never override `mu` or `min_radius_m`.

---

## 3. Split-Epoch Representation & Time-Scale Contract

### 3.1 Why Single `float64` Is Forbidden

A single `double` cannot meet sub-nanosecond round-trip requirements:
- Julian Date near `2,461,041.5` (2026) has ULP spacing **`40.23 μs`**.
- Seconds from J2000.0 near `8.2e8 s` has ULP spacing **`119 ns`**.

### 3.2 Required Split-Epoch Representation

Every typed epoch (`UtcEpoch`, `TaiEpoch`, `TtEpoch`, `TdbEpoch`) stores:

```cpp
struct SplitEpoch {
    std::int64_t jd_day_utc_or_scale; // integer Julian Day Number (day boundary at 00:00:00)
    double seconds_of_day;            // [0, 86400.0) normally; [0, 86401.0) on UTC leap-second day
};
```

- Precision: `ulp(86400.0) = 14.55 ps`, providing `~70×` margin for the `<= 1 ns` UTC round-trip test.
- Normalization rule: for uniform-length scales (`TAI`, `TT`, `TDB`), carry/borrow whole `86400.0` seconds cleanly into `day_index` so `0.0 <= seconds_of_day < 86400.0`.
- **`UTC` leap-second rule (`23:59:60`)**: on a positive leap-second day (e.g., `2016-12-31`), `seconds_of_day ∈ [86400.0, 86401.0)` is **valid and preserved distinctly** — it must never silently roll over to `00:00:00` of the next day or fail parsing. On non-leap-second days, `seconds_of_day >= 86400.0` is rejected as invalid calendar time.
- Difference / comparison arithmetic subtracts integer day deltas first before combining `seconds_of_day` deltas to preserve sub-nanosecond precision.
- Explicit conversion helper outputs `days_since_j2000_tt()` strictly as a secondary scalar for low-order trigonometric formulas (never as the canonical epoch storage).

### 3.3 Time-Scale Conversion Chain & Leap-Second Provenance

`UTC`, `TAI`, `TT`, and `TDB` are **never** interchangeable.

1. **`UTC -> TAI`**: `TAI = UTC + ΔAT(UTC)`.
   - Default leap-second table derived from **IERS Bulletin C72** (dated `2026-07-06`): confirms no leap second at end of December 2026, `UTC - TAI = -37 s` (`ΔAT = 37 s`) from `2017-01-01T00:00:00Z`.
   - `table_version = "IERS_Bulletin_C72"`, `valid_through_utc = "2027-06-28T23:59:59Z"` (per IERS Bulletin C July-announcement guidance).
   - Dates before `1972-01-01T00:00:00Z` or past `valid_through_utc` fail closed unless an explicit caller opt-in flag overrides validity bounds.
2. **`TAI -> TT`**: `TT = TAI + 32.184 s` (exact IAU definition).
3. **`TT -> TDB`** (NASA Astrodynamics Convention and Modeling Reference, Section 3.4, two-term mean-anomaly approximation):
   $$\mathrm{TDB} - \mathrm{TT} = 0.001658\,\sin(g) + 0.000014\,\sin(2g)\ \text{[s]}$$
   $$g = 357.53^\circ + 0.9856003^\circ \cdot (\mathrm{JD}_{\mathrm{TT}} - 2451545.0)$$
   - Frozen exact coefficient: **`0.9856003°`** per NASA NTRS 20220014814 Section 3.4 (replaces `0.98560028°`, which shifts 2026 offset by `5.58 ns`).
   - Distinction: this is the **two-term low-order mean-anomaly approximation**, *not* the full Fairhead–Bretagnon series (or USNO's 3-term formula).
   - **Test-precision semantics**: the `<= 10 ps` test checks **numerical fidelity to this exact frozen expression**, NOT physical relativistic accuracy of `TDB - TT` itself (which is limited to roughly tens of microseconds under the two-term approximation).

---

## 4. Ephemeris Provenance Contract

Every `IEphemerisProvider` implementation exposes immutable provenance metadata:

```cpp
struct EphemerisProvenance {
    std::string source;           // e.g. "custom_static", "analytic_kepler_v1", "jpl_de440"
    std::string version;          // exact dataset/table version string
    std::string checksum_sha256;  // optional hex digest for external files (empty for analytic)
    std::string reference_frame;  // must match "F_I" (ICRF/J2000-aligned)
    TimeScale native_time_scale;  // original dataset native time scale (NOT query scale)
    std::string units;            // strictly "m, m/s"
    bool is_real_world_epoch;     // false for Custom Mode idealized scenarios
};
```

Invariants:
- **Explicit query contract**: `IEphemerisProvider::query(body_id, TdbEpoch epoch_tdb)` **always** accepts `TdbEpoch`. `native_time_scale` documents the source dataset's original scale; providers whose native scale differs from `TDB` must perform documented conversion explicitly rather than assuming `UTC == TT == TDB`.
- Returns `{ok, position_i_m, velocity_i_m_s, error}` with finite values strictly in `F_I` and SI (`m`, `m/s`).
- Unknown `body_id`, out-of-coverage epoch, or mismatched reference frame fails closed immediately.
- External ephemeris files (future SPICE/table loaders) must enforce path/symlink/size validation before parsing and record `checksum_sha256`.

---

## 5. Multi-Body Gravitational Equations & Numerical Stability

### 5.1 Direct Barycentric Summation (Global `F_I`)

$$\vec a_{\mathrm{grav}}(\vec r, t) = -\sum_{j=1}^{M} \mu_j \frac{\vec r - \vec R_j(t)}{\|\vec r - \vec R_j(t)\|^3}$$

### 5.2 Central-Body Relative Form with Battin `f(q)` (Cancellation-Free)

$$\vec R_{cj} = \vec R_j - \vec R_c, \qquad q_j = \frac{\vec r_{sc}\cdot(\vec r_{sc} - 2\vec R_{cj})}{\vec R_{cj}\cdot\vec R_{cj}}, \qquad f(q_j) = q_j \frac{3 + 3q_j + q_j^2}{1 + (1 + q_j)^{3/2}}$$

$$\vec a_{\mathrm{rel}} = -\frac{\mu_c}{\|\vec r_{sc}\|^3}\vec r_{sc} - \sum_{j \ne c} \frac{\mu_j}{\|\vec R_{cj} - \vec r_{sc}\|^3}\left(\vec r_{sc} + f(q_j)\,\vec R_{cj}\right)$$

Numerical guards required in implementation:
- Require `1.0 + q_j > 0` (guaranteed whenever `r_sc != R_cj`, enforced explicitly before `std::pow(..., 1.5)`).
- Enforce `||R_cj - r_sc|| > min_radius_j` and `||r_sc|| > min_radius_c` before dividing.

### 5.3 Per-Body Impact / Singularity Guard

If $\|\vec r - \vec R_j(t)\| \le \mathrm{min\_radius}_j$ for any active body $j$ with `mu_j > 0`, abort cleanly returning `{ok = false, impact_body_id = body_j.id}`. Non-finite values abort with `SimStatus::NumericalError`.

---

## 6. Conservation Telemetry & Phase 3C Runner Separation

Prescribed-ephemeris propagation and closed mutual N-body integration require **separate interfaces and state ownership** (Phase 3C):
- **Prescribed-ephemeris runner**: owns spacecraft state only; queries `IEphemerisProvider::query(id, epoch_tdb)` read-only.
- **Closed mutual N-body runner**: owns and integrates `[r_j, v_j]` of **all** participating bodies + spacecraft simultaneously.

| System Type | `linear_momentum` | `angular_momentum` | `total_mechanical_energy` |
| --- | --- | --- | --- |
| Static multi-body (fixed `R_j`) | `diagnostic_only` | `diagnostic_only` (unless symmetric) | `conserved_check` ($E = \frac{1}{2}v^2 - \sum \mu_j / r_j$) |
| Prescribed-ephemeris N-body (`R_j(t)` external) | `diagnostic_only` | `diagnostic_only` | `diagnostic_only` (time-dependent Hamiltonian) |
| Closed mutual N-body (all bodies integrated) | `conserved_check` | `conserved_check` | `conserved_check` |

---

## 7. Vertical-Slice Implementation Plan

```text
core/
└── time/
    └── time_scales.hpp              # Phase 3A: SplitEpoch, UTC/TAI/TT/TDB, IERS C72 table, 23:59:60

environment/
├── celestial_body.hpp               # Phase 3A: JPL DE440 presets + earth_legacy_p1 + Custom Body
└── ephemeris_provider.hpp           # Phase 3A: EphemerisProvenance (native_time_scale) + IEphemerisProvider

physics/
└── gravity/
    └── multi_body_gravity.hpp       # Phase 3B: barycentric sum, Battin f(q) + guards, per-body impact

simulation/
├── prescribed_multibody_runner.hpp  # Phase 3C: external ephemeris / static bodies + spacecraft
└── closed_nbody_runner.hpp          # Phase 3C: mutually integrated bodies + spacecraft

tests/
├── unit/test_time_and_ephemeris.cpp      # Phase 3A
├── analytical/test_multibody_gravity.cpp # Phase 3B
└── analytical/test_multibody_runners.cpp # Phase 3C
```

Phase 3A scope is strictly limited to `core/time/time_scales.hpp`, `environment/celestial_body.hpp`, `environment/ephemeris_provider.hpp`, and `tests/unit/test_time_and_ephemeris.cpp`.

---

## 8. Tool-Verified Analytical Test Vectors

All values cross-verified in parallel via **Wolfram Cloud** (18–30 digit working precision) and **Python 3.14** (`float64`), agreeing to `>= 15` significant digits.

### Vector 3A — Static Two-Center Symmetry & Energy Conservation

- Two equal masses `mu = 1.0e14 m³/s²` fixed at `(-2e7, 0, 0) m` and `(+2e7, 0, 0) m`.
- At `r = (0, 1e7, 0) m`: `a_x = 0`, `a_z = 0`, `a_y = -0.1788854381999832 m/s²`, `phi = -8944271.909999159 J/kg`.

### Vector 3B — Earth–Moon CR3BP Collinear `L1` (Corrected DE440 Earth & Moon GMs)

- `mu_Earth = 3.98600435507e14 m³/s²` (DE440), `mu_Moon = 4.902800118e12 m³/s²` (DE440), `D = 384400000.0 m`.
- Mass ratio: `μ* = 0.012150584394710`
- Dimensionless synodic coordinate: `ξ_L1 = 0.836915131750372`
- Distance from Earth: `326380861.286169 m`; from Moon: `58019138.713831 m`
- Synodic angular rate: `ω = 2.665314379296889e-6 rad/s`
- Pass criterion: net effective rotating-frame acceleration at `L1` satisfies `|a_eff| <= 1e-11 m/s²`.

### Vector 3C — Third-Body Lunar Tidal Perturbation (Battin `f(q)` vs Cowell)

- Earth at origin, Moon at `(384400000.0, 0, 0) m`, LEO spacecraft at `(6778137.0, 0, 0) m`, `mu_Moon = 4.902800118e12 m³/s²`.
- Verified tidal acceleration along `+x`: `a_tidal_x = 1.201824195767183e-6 m/s²` (independent of Earth GM).
- Pass criterion: Battin `f(q)` matches Cowell reference within `<= 1e-14` relative error (observed `1.761e-16` in Python cross-check).

### Vector 3D — Split-Epoch Time-Scale Conversion (`2026-01-01T00:00:00Z`, IERS C72 `ΔAT = 37 s`)

- `JD_UTC` split: `day = 2461041` (noon-offset J2000 reference: `2026-01-01T00:00:00Z = JD 2461041.5`), `d_TT = 9496.500800740741 days` since J2000.0 (`JD 2451545.0`).
- Frozen NASA 2-term expression (`0.9856003°`): **`TDB - TT = -7.9889158143772e-5 s`**.
- Pass criteria:
  - `UTC -> TAI -> TT -> TAI -> UTC` round-trip error `<= 1e-9 s` (verified feasible with `SplitEpoch` sub-day ULP `14.55 ps`).
  - Expression fidelity error on `TDB - TT` offset `<= 1e-11 s` (`10 ps`, testing faithful implementation of the frozen NASA formula — not physical relativistic accuracy).
  - Leap-second instant `2016-12-31T23:59:60Z` parses cleanly, maps continuously to `TAI` (`ΔAT` jumps `36 -> 37` at `2017-01-01T00:00:00Z`), and round-trips distinctly without collapsing to `2017-01-01T00:00:00Z`.

### Vector 3E — Per-Body Impact Detection

- Spacecraft far from Earth aimed straight into Moon (`r_min_moon = 1737400.0 m`): aborts cleanly with `SimStatus::ImpactOrSingularity` and `impact_body_id == "moon"`.

### Vector 3F — Closed Mutual 2-Body System

- Mutual Earth–Moon integration from barycentric initial conditions verifies simultaneous conservation of total linear momentum `P`, total angular momentum `L`, and total mechanical energy `E` (`<= 1e-9` relative).

---

## 9. Phase 3 Definition of Done

1. Phase 1 and Phase 2 APIs and all 13 existing `CTest` targets remain intact and green.
2. `SplitEpoch` preserves sub-nanosecond round-trips and handles `23:59:60` UTC leap seconds without collapse.
3. Leap-second table carries IERS Bulletin C72 metadata and fails closed outside validity bounds.
4. Ephemeris providers expose `native_time_scale` + full provenance and fail closed on unknown bodies or out-of-bounds epochs.
5. Vectors 3A–3F pass locally and across `windows-msvc`, `linux-gcc`, `linux-clang`, `linux-sanitizers`, and `docs-check` CI.
6. Prescribed-ephemeris N-body energy is strictly tagged `diagnostic_only`.

All six items above are satisfied as of commit `9ff605b` (Phase 3A: `6b341dd`, Phase 3B: `e52bcbf`, Phase 3C: `9ff605b`; 16/16 `CTest` passing across `windows-msvc`, `linux-gcc`, `linux-clang`, `linux-sanitizers`, plus `docs-check`).

---

## 10. References

- NASA JPL Astrodynamic Parameters (DE440 GMs): https://ssd.jpl.nasa.gov/astro_par.html
- NASA Astrodynamics Convention and Modeling Reference, Section 3.4 (NTRS 20220014814): https://ntrs.nasa.gov/citations/20220014814
- IERS Bulletin C72 (`2026-07-06`): https://datacenter.iers.org/data/html/bulletinc-072.html
- IERS Bulletin C Validity Guidance: https://hpiers.obspm.fr/eoppc/bul/bulc/BULLETINC.GUIDE
