# Orbital Mechanics, Mission Design & Guidance (MATLAB)

A modular MATLAB library covering core astrodynamics, numerical orbit propagation with zonal harmonics, impulsive orbital transfer optimization, interplanetary Lambert targeting, launch vehicle staging, and tactical guidance laws. All solvers are implemented in base MATLAB with zero third-party toolbox dependencies and validated against analytical limits or JPL Horizons ephemerides.

---

## Repository Architecture

```text
orbital-mechanics-and-mission-design/
├── 01_orbital_maneuvers/                  # 11 standalone progressive astrodynamics & staging scripts
│   ├── ex01_time_and_topocentric_tracking.m
│   ├── ex02_state_vector_coe_conversion.m
│   ├── ex03_conic_orbits_analysis.m
│   ├── ex04_j2_secular_perturbations.m
│   ├── ex05_hohmann_vs_bielliptic.m
│   ├── ex06_plane_change_and_propellant_budget.m
│   ├── ex07_lambert_universal_variables.m
│   ├── ex08_orbital_phasing_rendezvous.m
│   ├── ex09_multistage_rocket_sizing.m
│   ├── ex10_stage_propellant_optimization.m
│   └── ex11_pure_pursuit_guidance.m
├── 02_mission_design_labs/                # 5 modular multi-file engineering studies
│   ├── lab01_zonal_harmonics_propagation/
│   ├── lab02_coplanar_transfer_optimization/
│   ├── lab03_noncoplanar_gto_optimization/
│   ├── lab04_interplanetary_porkchop_ceres/
│   └── lab05_proportional_navigation_guidance/
├── docs/                                  # Selected primary showcase figures (1 per lab)
├── .gitignore
└── README.md
```

---

## Featured Engineering Studies (`02_mission_design_labs/`)

### 1. High-Precision Orbit Propagation & Zonal Harmonics (`lab01_zonal_harmonics_propagation`)
Propagates the **LAGEOS-1** geodetic satellite in ECI using adaptive RK45 (`ode45`, `RelTol = AbsTol = 1e-13`) under unperturbed two-body (2BP), $J_2$, and $J_2 + J_3 + J_4$ gravity models, benchmarked against hourly **JPL Horizons** ephemerides.
* Including Earth oblateness ($J_2$) reduces 3D position drift by **>99.4%** over 20 days (from ~3,750 km down to ~21 km) and eliminates radial oscillation error.
* Residual error at LAGEOS-1 altitude (~5,900 km) is dominated by third-body luni-solar gravity, tesseral harmonics, and J2000-to-date frame precession.

![LAGEOS-1 Zonal Harmonics Validation](docs/lab01_zonal_harmonics_validation.png)

<details>
<summary>View secondary figure: 3D ECI Orbit & Nodal Precession</summary>

![LAGEOS-1 3D Orbit and Nodal Precession](02_mission_design_labs/lab01_zonal_harmonics_propagation/results/lab01_lageos1_3d_orbit.png)

</details>

---

### 2. Coplanar 1-, 2-, and 3-Impulse Transfer Optimization (`lab02_coplanar_transfer_optimization`)
Evaluates coplanar transfer strategies from a circular orbit ($r_1 = 14{,}500\text{ km}$) to an intersecting elliptical orbit ($6{,}828 \times 21{,}500\text{ km}$): single-impulse intersection burns, exterior/interior Hohmann transfers (`TH3`, `TH4`), and a parametric bi-elliptic family $E \rightarrow G(r_G) \rightarrow D$.
* Numerically verifies that exterior and interior Hohmann transfers emerge as cusps of the bi-elliptic curve at $r_G = r_{a2}$ and $r_G = r_1$.
* Solves for exact iso-$\Delta V$ ($r_{G1}, r_{G2}$) and iso-ToF ($r_{G3}, r_{G4}$) break-even radii via root-finding.

![Coplanar Transfer Delta-V and ToF Trade-Off](docs/lab02_delta_v_and_tof_tradeoff.png)

<details>
<summary>View secondary figure: 2D Orbital & Transfer Geometries</summary>

![Coplanar 2D Transfer Geometries](02_mission_design_labs/lab02_coplanar_transfer_optimization/results/lab02_transfer_geometries_2d.png)

</details>

---

### 3. Non-Coplanar Maneuvers & LEO-to-GEO Inclination Split (`lab03_noncoplanar_gto_optimization`)
Compares nodal plane-change costs on an inclined elliptical orbit (Node $P$ vs. Node $Q$) and optimizes a combined LEO ($410\text{ km}, i = 29.5^\circ$) $\rightarrow$ GTO $\rightarrow$ Equatorial GEO transfer.
* Quantifies $\Delta V$ savings from combining the inclination change with apogee circularization via the vector law of cosines rather than executing separate burns.
* Uses bounded optimization (`fminbnd`) to find the globally optimal inclination split ($\Delta i_1^* \approx 2.2^\circ$ at LEO perigee, $\Delta i_2^* \approx 27.3^\circ$ at GEO apogee).

![LEO-to-GEO Inclination Split Optimization](docs/lab03_gto_inclination_split.png)

<details>
<summary>View secondary figure: 3D Nodal Plane-Change & LEO-GTO-GEO Geometries</summary>

![3D Non-Coplanar Geometries](02_mission_design_labs/lab03_noncoplanar_gto_optimization/results/lab03_noncoplanar_3d_geometries.png)

</details>

---

### 4. Interplanetary Earth-to-Ceres Mission & Porkchop Analysis (`lab04_interplanetary_porkchop_ceres`)
Implements a safeguarded Newton–Bisection universal-variable Lambert solver (handling elliptic, parabolic, and hyperbolic branches) to map direct ballistic launch windows from Earth to dwarf planet Ceres.
* Generates an $80 \times 80$ Type I / Type II **Porkchop contour map**, identifies continuous optima via Nelder–Mead (`fminsearch`), sizes spacecraft arrival propellant via the Tsiolkovsky equation, and independently verifies trajectory closure with `ode45`.

![Earth-to-Ceres Porkchop Plot](docs/lab04_earth_ceres_porkchop.png)

<details>
<summary>View secondary figures: 3D Heliocentric Transfer & 1D Sensitivity Slices</summary>

![3D Heliocentric Earth-to-Ceres Transfer](02_mission_design_labs/lab04_interplanetary_porkchop_ceres/results/lab04_heliocentric_transfer_3d.png)

![Delta-V 1D Sensitivity Slices](02_mission_design_labs/lab04_interplanetary_porkchop_ceres/results/lab04_dv_sensitivity_slices.png)

</details>

---

### 5. Proportional Navigation Guidance Against an Evading Target (`lab05_proportional_navigation_guidance`)
Models a two-phase 2D intercept: constant-bearing collision course followed by a terminal Proportional Navigation (PN) endgame against a target executing a parabolic evasive climb at $r_1 = 1{,}000\text{ m}$.
* Sweeps the effective navigation ratio $N \in \{1, 2, 2.4, 3, 5\}$, refining peak lateral load factors with `fminbnd` to quantify the fundamental GNC trade-off between shorter intercept time and peak structural g-load (~21 g to ~79 g).

![Proportional Navigation Load Factor Trade-Off](docs/lab05_pn_load_factor_tradeoff.png)

<details>
<summary>View secondary figures: 2D Engagement Trajectories & Nominal State Evolution (N = 2.4)</summary>

![2D Engagement Trajectories Full and Endgame Zoom](02_mission_design_labs/lab05_proportional_navigation_guidance/results/lab05_engagement_trajectories.png)

![Nominal Phase 2 State Histories for N = 2.4](02_mission_design_labs/lab05_proportional_navigation_guidance/results/lab05_nominal_states_n24.png)

</details>

---

## Core Astrodynamics & Staging Scripts (`01_orbital_maneuvers/`)

| Script | Domain & Key Methods |
| :--- | :--- |
| `ex01_time_and_topocentric_tracking.m` | Julian Date, GST/LST, ECI $\rightarrow$ Heliocentric Ecliptic & SEZ Azimuth/Elevation (JWST at L2) |
| `ex02_state_vector_coe_conversion.m` | Bidirectional $(\vec{r}, \vec{v}) \leftrightarrow$ COE conversion, Kepler propagation, JPL Horizons & NORAD GEO validation |
| `ex03_conic_orbits_analysis.m` | Circular, elliptical, parabolic, and hyperbolic departure regimes ($C_3, v_\infty$, turn angle, visibility cap) |
| `ex04_j2_secular_perturbations.m` | First-order $J_2$ nodal regression ($\dot{\Omega}$) and apsidal rotation ($\dot{\omega}$) validated over 27 days |
| `ex05_hohmann_vs_bielliptic.m` | Cislunar & Earth SOI Hohmann vs. bi-elliptic $\Delta V$/ToF trade-off ($r_2/r_1 > 15.58$) |
| `ex06_plane_change_and_propellant_budget.m` | Pure RAAN shift vs. inclination change spherical trigonometry & Tsiolkovsky propellant feasibility |
| `ex07_lambert_universal_variables.m` | Prograde Earth transfer Lambert solver via universal variables and Stumpff functions $C(z), S(z)$ |
| `ex08_orbital_phasing_rendezvous.m` | Coplanar multi-revolution ISS phasing trade-off under strict $\Delta V$ budgets (70 m/s & 20 m/s) |
| `ex09_multistage_rocket_sizing.m` | SSTO structural $\Delta V$ ceiling, optimal 2-stage equal-$\Delta V$ sizing, and $N = 2\dots 5$ GLOW trade-off |
| `ex10_stage_propellant_optimization.m` | Fixed-propellant 2-stage split optimization (`fminbnd`) and 2-stage vs. 3-stage propellant savings |
| `ex11_pure_pursuit_guidance.m` | 2D Pure Pursuit `ode45` intercept with terminal event detection and lateral load factor profile |

---

## Requirements & Usage

* **Environment:** MATLAB R2020b or newer (base MATLAB only; no Symbolic Math or Optimization Toolbox required).
* **Execution:** Every script resolves its own local helper paths automatically and exports publication-grade figures into its local folder (`01_orbital_maneuvers/`) or `results/` subfolder (`02_mission_design_labs/lab0X_.../results/`).