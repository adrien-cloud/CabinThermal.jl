# Detailed How-To Guide

This step-by-step guide walks students through setting up `CabinThermal.jl` and building a complete cabin or vehicle thermal model from scratch.

---

## 1. Installation & Project Setup

### Install the package in a dedicated project folder
Create a folder for your project, start Julia in that folder, and activate a local environment:

```julia
using Pkg
Pkg.activate(".")
Pkg.add(url="https://github.com/adrien-cloud/CabinThermal.jl")
Pkg.add(["CoolProp", "Pluto", "PlutoUI", "Plots"])
```

### Launch Pluto and open the example notebook
```julia
using Pluto
Pluto.run()
```
Open [`examples/cabin_example.jl`](https://github.com/adrien-cloud/CabinThermal.jl/blob/main/examples/cabin_example.jl) in Pluto to explore a working interactive van model before building your own.

---

## 2. How to Model Your Cabin Geometry & Wall Layups

### Step 2.1 — Equivalent Box Dimensions
If you know the internal pressurized volume $V$, floor width $W$, and clearance height $H$, compute an equivalent rectangular length:

```julia
V = 340.0                 # [m³]
W = 4.00                  # [m]
H = 3.85                  # [m]
L = V / (W * H)           # [m] equivalent length
```

### Step 2.2 — Wall Conductive Thermal Resistance ($R''$)
For any multilayer wall of thicknesses $e_i$ [m] and thermal conductivities $k_i$ [W/(m·K)], sum the layer resistances:

$$R'' = \sum_i \frac{e_i}{k_i} \quad [\text{m}^2\cdot\text{K/W}]$$

**Typical material conductivities:**

| Material | $k$ [W/(m·K)] | Notes |
| :--- | :---: | :--- |
| Aluminum alloy | `150.0` | Aircraft skin / structural floor |
| Carbon steel | `50.0` | Automotive body panel |
| Glass wool / fiberglass insulation | `0.038` | Typical aircraft thermal blanket |
| Polyurethane / closed-cell foam | `0.030–0.040` | Automotive / vehicle insulation |
| Interior composite / plastic liner | `0.20–0.25` | Cabin trim panel |
| PMMA (acrylic) glazing | `0.19` | Aircraft portholes / canopies |
| Automotive glass | `1.0` | Windshields / side windows |
| Sealed 10 mm air gap | $R'' \approx 0.15\;\text{m}^2\cdot\text{K/W}$ | Add directly as resistance |

```julia
R_wall   = 0.002/150.0 + 0.050/0.038 + 0.003/0.25   # 2 mm Al + 50 mm glass wool + 3 mm liner
R_window = 0.008/0.19  + 0.15        + 0.008/0.19   # 8 mm PMMA + 10 mm air gap + 8 mm PMMA
```

### Step 2.3 — Define the Surface List
Every heat-transferring surface needs `(name, kind, A, P, Lc, R, tilt, az, F_sky, F_g, a_s, eps)`:

| Surface Type | `kind` | `tilt` [deg] | `F_sky` | `F_g` | `a_s` (solar abs.) |
| :--- | :--- | :---: | :---: | :---: | :---: |
| Horizontal roof | `:roof` | `0.0` | `1.0` | `0.0` | `0.60–0.85` (paint) |
| Vertical side wall | `:wall` | `90.0` | `0.5` | `0.5` | `0.60–0.85` (paint) |
| Horizontal floor / belly | `:floor` | `180.0` | `0.0` | `1.0` | `0.0` (shaded) |
| Sheltered unpressurized bulkhead | `:bulkhead` | `90.0` | `0.0` | `0.0` | `0.0` (internal) |
| Glazing / porthole | `:window` | `60–90` | `0.5–0.7` | `0.3–0.5` | `0.0` *(handled via SHGC)* |

> **Tip:** Remember to subtract window areas from the wall area they sit in (`A_wall = L*H - A_win`), and pass any adiabatic partition area (e.g., cockpit divider) as `A_adiabatic` to `solve_envelope`.

---

## 3. How to Build Operating Conditions (`cond`)

### Case A — Hot Ground / Parked Vehicle
1. Convert ambient temperature to **Kelvin**: `T_a = 40.0 + T0_K`.
2. Specify ambient humidity ratio in **kg/kg**: `x_a = 0.015` (15 g/kg).
3. Compute dew point in °C and clear-sky temperature in K:
   ```julia
   P_ext = 101325.0
   t_dp  = dew_point(T_a, P_ext, x_a) - T0_K
   T_sky = T_sky_martin_berdahl(T_a, t_dp)
   ```
4. Set `is_cruise = false`, `Ma = 0.0`, `T_T = T_star = T_ext_ref = T_a`, tarmac `T_g = (40 + 15) + T0_K`, light wind `u_ext = 2.0`, and midday solar (`DNI = 900.0`, `G_diff = 120.0`, `sun_el = 65.0`, `sun_az = 180.0`, `rho_g = 0.25`).

### Case B — High-Altitude Pressurized Flight (Worst-Case Heating)
1. Get ISA static pressure and add cabin differential pressure:
   ```julia
   P_ext = isa_pressure(z)
   P_cab = P_ext + dP
   ```
2. Compute true airspeed and aerodynamic recovery temperature:
   ```julia
   u_ext  = Ma * PropsSI("A", "T", T_a, "P", P_ext, "Air")
   T_T    = stagnation_temp(T_a, Ma)
   T_star = eckert_ref_temp(T_a, T_T)
   Pr_st  = PropsSI("PRANDTL", "T", T_star, "P", P_ext, "Air")
   T_aw   = adiabatic_wall_temp(T_a, T_T, Pr_st)
   T_bld  = bleed_temp(T_T, pi_c)
   ```
3. Set `is_cruise = true`, `T_ext_ref = T_aw`, `T_bleed = T_bld`, nighttime `DNI = 0.0`, `G_diff = 0.0`, cold high-altitude sky `T_sky = T_a - 56.0`, and Earth/cloud-top `T_g = 255.0`.

---

## 4. How to Set Occupants, Clothing & Ventilation Norms

Always pass occupant and ventilation parameters explicitly in your project notebook so every assumption is documented:

### Typical Occupant & Clothing Values

| Activity | $M$ [W/m²] | Clothing Ensemble | `Icl` [clo] | `fcl` [-] |
| :--- | :---: | :--- | :---: | :---: |
| Sleeping | `40` | Light summer (t-shirt, shorts) | `0.50` | `1.15` |
| Seated, quiet | `60` | Light indoor / office | `0.70` | `1.20` |
| Seated, relaxed / routine flight | `70` | Jacket / trousers + seat | `0.87` | `1.23` |
| Piloting / active controls | `105` | Heavy winter / flight suit | `1.20` | `1.30` |

### Typical Fresh-Air Ventilation Norms

| Standard | Application | `V_fresh_per_person` |
| :--- | :--- | :--- |
| FAR / JAR 25.831 | Commercial & transport aircraft | `282e-3 / 60` m³/s (`282 L/min`) |
| ASHRAE 62.1 | Office / passenger spaces | `510e-3 / 60` m³/s (`510 L/min`) |
| EN 13779 (IDA 2 / 3) | Buildings (medium / moderate) | `750e-3 / 60` / `483.3e-3 / 60` m³/s |

```julia
occ  = human_heat_release(cond.N, cond.T_cab - T0_K, env.t_o;
                          AD=1.8, M=70.0, Icl=0.87, fcl=1.23, h_comb=7.8)
mev  = m_evap_water(occ.P_lat, cond.T_cab)
vent = solve_ventilation(cond, env.Q_walls, Q_elec, occ, mev;
                         V_fresh_per_person=282e-3/60, m_fresh_per_person=0.25/60)
```

---

## 5. How to Run a Parametric Study

Because each case solves in milliseconds, you can sweep any parameter (e.g. number of passengers `N` or ambient temperature `T_a`) in a few lines:

```julia
using Plots

Ns   = 10:5:120
res  = [begin
            c    = make_cruise_condition(n)
            env  = solve_envelope(surfaces, A_adiabatic, c)
            occ  = human_heat_release(c.N, c.T_cab - T0_K, env.t_o)
            mev  = m_evap_water(occ.P_lat, c.T_cab)
            solve_ventilation(c, env.Q_walls, Q_elec, occ, mev)
        end for n in Ns]

plot(Ns, [r.T_sup for r in res], xlabel="Occupants N", ylabel="T_sup [°C]", label="Supply temp")
```

---

## 6. Sanity-Check Checklist for Your Report

Before trusting your numbers, verify these five physical checks:
1. **Wall temperature ordering:** Without sunlight, every surface must satisfy $T_{\text{ref}} < T_e < T_i < T_{\text{cab}}$ (heating) or $T_{\text{cab}} < T_i < T_e < T_{\text{ref}}$ (cooling). Under strong sun, $T_e$ can exceed $T_{\text{amb}}$ (sol-air effect).
2. **Sensible energy balance:** Verify `Q_sens_net + m_sup * (h_moist(T_sup_K, P_cab, x_sup) - h_moist(T_cab, P_cab, x_sup)) ≈ 0`.
3. **Water mass balance:** Verify `m_sup * (x_cab - x_sup) ≈ m_evap`.
4. **Air quality & humidity:** Check `CO2_ppm` against comfort limits (~1000–1200 ppm) and verify `0 ≤ phi_cab ≤ 100 %`.
5. **Sign of `Q_coil_tot`:** Negative in cooling mode, positive in heating mode.

---

## 7. Troubleshooting Common Errors

| Error | Most Likely Cause | Fix |
| :--- | :--- | :--- |
| `CoolProp: input ... outside range of validity` | Passed temperature in **°C** instead of **K**, or humidity `x` in **g/kg** instead of **kg/kg**, or pressure in **kPa** instead of **Pa** | Add `T0_K` to temperatures, divide `g/kg` by `1000`, multiply `kPa` by `1000` |
| `type NamedTuple has no field ...` | Missing field in `cond` or a surface tuple | Check the required-fields tables in the [User Guide](guide.md) |
| `Q_walls` has the wrong sign | Swapped `tilt` (`0` vs `180`) or forgot `T_ext_ref = T_aw` in cruise | Remember: positive `Q_in` = heat **entering** the cabin |
