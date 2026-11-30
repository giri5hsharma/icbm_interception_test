# 2D Keplerian ICBM Intercept Simulation (`icbm.m`)

A Monte Carlo MATLAB simulation modeling a 2D two-body (Keplerian) ballistic trajectory, Lambert-targeted initial velocity calculation, launch gating, and Proportional Navigation (PN) guidance for an interceptor against a scattered incoming target.

---

## Overview

`icbm.m` runs `40` Monte Carlo trials (`Nmc = 40`) in a 2D Earth-centered inertial (ECI)-like plane (`[x; y]` in kilometres). In each trial:
1. An incoming target (`ICBM`) starts at a randomized high-altitude position (`r0`) and is assigned a randomized time of flight (`Timpact`) to the defended launch/target point (`launch_ECI = [Re; 0]`).
2. A 2D universal-variable Lambert solver (`lambert2D`) computes the required initial velocity (`v0`).
3. The target propagates under central two-body gravity (`-mu * rT / norm(rT)^3`) using semi-implicit Euler integration (`dt = 1.0` s).
4. Once the target is above the re-entry threshold (`alt > h_reentry`) and within the interceptor's range gate (`Rrel < Rmax_I`), the interceptor launches at a constant speed (`vI_mag = 9.8` km/s) and steers using 2D Proportional Navigation (`Npn = 4`)[cite: 1].
5. Each trial records intercept success (`Rrel < hit_radius`), minimum separation across recorded history (`miss_all`), and trajectories shifted relative to `launch_ECI`[cite: 1].

---

## Key Parameters & Constants

| Parameter / Variable | Value | Units | Role in Simulation |
| :--- | :--- | :--- | :--- |
| `Re` | `6371` | `km` | Earth radius[cite: 1] |
| `mu` | `398600` | `km^3/s^2` | Earth gravitational parameter ($\mu$)[cite: 1] |
| `Nmc` | `40` | count | Number of Monte Carlo runs[cite: 1] |
| `dt` | `1.0` | `s` | Simulation time step[cite: 1] |
| `Tmax` | `4200` | `s` | Maximum simulation duration per trial[cite: 1] |
| `hit_radius` | `5` | `km` | Intercept success threshold on relative range `Rrel`[cite: 1] |
| `h_reentry` | `100` | `km` | Altitude threshold (`norm(rT) - Re`) used in launch gating[cite: 1] |
| `Rmax_I` | `4000` | `km` | Maximum relative range (`Rrel`) required to trigger launch[cite: 1] |
| `Npn` | `4` | — | Proportional Navigation gain[cite: 1] |
| `launch_ECI` | `[Re; 0]` | `km` | Interceptor origin and Lambert target coordinates[cite: 1] |
| `vI_mag` | `9.8` | `km/s` | Constant interceptor speed magnitude after launch[cite: 1] |

---

## Model & Algorithm Details

### 1. Target Initialization & Lambert Targeting
* **Initial Position:** `r0 = [Re + 7000 + 500*randn; 6000 + 500*randn]`[cite: 1].
* **Time of Flight:** `Timpact = 3600 + 300*randn` (seconds)[cite: 1].
* **Lambert Solver (`lambert2D`):** Computes transfer angle `dtheta` from `r1` to `r2 = launch_ECI`, evaluates Stumpff functions `S(z)` and `C(z)` via `stumpff(z)`, iterates Newton's method for `1000` steps on `z` to match `tof`, and solves for `v1` and `v2` via Lagrange `f` and `g` expressions[cite: 1].

### 2. Trajectory Propagation & Launch Gate
* **Target Dynamics:** At each step `t = 0:dt:Tmax`, `aT = -mu * rT / norm(rT)^3`, `vT = vT + aT*dt`, and `rT = rT + vT*dt`[cite: 1]. If `alt < 0`, the loop breaks before recording `rI_hist` for that final step[cite: 1].
* **Launch Condition:** `~launched && alt > h_reentry && Rrel < Rmax_I`[cite: 1]. Upon triggering, `launched = true` and `vI` is initialized along `r_rel/Rrel` with magnitude `vI_mag`[cite: 1].

### 3. Proportional Navigation (PN) Guidance
When `launched` is true:
* Line-of-sight rate: `lambda_dot = (r_rel(1)*v_rel(2) - r_rel(2)*v_rel(1)) / (Rrel^2)`[cite: 1].
* Closing speed: `Vc = -dot(r_rel, v_rel) / Rrel`[cite: 1].
* Lateral acceleration command: `a_lat = Npn * Vc * lambda_dot` applied along `n_hat = [-v_hat(2); v_hat(1)]`[cite: 1].
* Velocity `vI` is updated by `a_lat*n_hat*dt`, re-normalized to `vI_mag` (`vI = vI_mag * vI/norm(vI)`), and position advances by `rI = rI + vI*dt`[cite: 1].
* If `Rrel < hit_radius`, `success` increments by `1` and the time loop exits[cite: 1].

### 4. Metrics & Visualization
* **Outputs Printed:** `POI` (`success/Nmc`), `Mean miss distance` (km), and `Min miss distance` (km), computed over `1:L` where `L = min(size(rT_hist,2), size(rI_hist,2))`[cite: 1].
* **Plot:** Plots shifted trajectories (`rT_hist - launch_ECI` and `rI_hist - launch_ECI`), a dashed circle of radius `Rmax_I` centered at `(0, 0)`, a dotted horizontal line at `y = h_reentry`, and a marker at `(0, 0)`[cite: 1].

---

## Usage

1. Place `icbm.m` in your MATLAB working directory[cite: 1]. (Because `lambert2D` and `stumpff` are local functions at the bottom of `icbm.m`, no separate function files are required[cite: 1].)
2. Run the script in MATLAB:
   ```matlab
   icbm

## Contributors 
1. Girish Sharma
2. Arnav Vadhera ( R1zE)
3. Ayush Chaturvedi 
4. Divyanshu Ghosh
