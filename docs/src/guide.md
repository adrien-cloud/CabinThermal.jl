# User Guide

Every steady-state cabin calculation in `CabinThermal.jl` follows four steps:
1. Define the **enclosure surfaces** (`surfaces`)
2. Define the **operating condition** (`cond`)
3. Solve **envelope $\to$ occupants $\to$ ventilation $\to$ HVAC/ECS**
4. Inspect surface temperatures, airflows, humidity, and thermal power

---

## Required Input Fields

### Surface `NamedTuple`
Each element of `surfaces` must contain:

| Field | Type / Units | Meaning |
| :--- | :--- | :--- |
| `name` | `String` | Display label (e.g. `"Roof"`) |
| `kind` | `Symbol` | `:roof`, `:wall`, `:floor`, `:bulkhead`, or `:window` |
| `A`, `P`, `Lc` | m², m, m | Area, perimeter, and characteristic height/diameter |
| `R` | m²·K/W | Unit conductive thermal resistance $\sum e_i / k_i$ |
| `tilt` | deg | Tilt from horizontal (`0` roof, `90` vertical wall, `180` floor) |
| `az` | deg | Surface azimuth (`180` South, `0` North, `90` East) |
| `F_sky`, `F_g` | — | View factors to sky and ground (typically `1/0` roof, `0.5/0.5` wall, `0/1` floor) |
| `a_s`, `eps` | — | Exterior solar absorptance and long-wave IR emissivity |

### Operating Condition `NamedTuple` (`cond`)

| Field | Units | Meaning |
| :--- | :--- | :--- |
| `name` | `String` | Case name |
| `is_cruise` | `Bool` | `true` for high-altitude flight (bleed/pack/trim), `false` for ground cooling |
| `N` | `Int` | Number of occupants |
| `T_amb`, `P_ext`, `P_cab` | K, Pa, Pa | Ambient temperature, external static pressure, cabin pressure |
| `x_amb` | kg/kg | Ambient humidity ratio |
| `u_ext`, `Ma` | m/s, — | External airspeed and Mach number |
| `T_T`, `T_star`, `T_ext_ref` | K | Stagnation, Eckert reference, and convection-driving temperatures (`= T_amb` on ground) |
| `T_sky`, `T_g` | K | Effective sky and ground radiative temperatures |
| `DNI`, `G_diff` | W/m² | Direct normal and horizontal diffuse solar irradiance |
| `sun_el`, `sun_az`, `rho_g` | deg, deg, — | Solar elevation, solar azimuth, and ground albedo |
| `T_cab`, `T_sup_min`, `T_sup_max` | K | Cabin setpoint and allowable supply duct temperature bounds |
| `T_bleed`, `T_pack` | K | Bleed air temperature and cold pack outlet temperature |
| `X_mid`, `D_ext`, `eps_int` | m, m, — | Mid-cabin axial distance, outer body diameter, interior liner IR emissivity |

---

## Example 1: Parked Vehicle Cooling (Summer Sun)

```julia
using CabinThermal

R_panel = 0.001/50.0 + 0.030/0.040 + 0.003/0.20
R_glass = 0.005/1.0

surfaces = [
    (name="Roof",       kind=:roof,   A=6.0, P=10.0, Lc=1.6, R=R_panel, tilt=0.0,   az=180.0, F_sky=1.0, F_g=0.0, a_s=0.70, eps=0.90),
    (name="South Wall", kind=:wall,   A=3.5, P=9.0,  Lc=1.6, R=R_panel, tilt=90.0,  az=180.0, F_sky=0.5, F_g=0.5, a_s=0.70, eps=0.90),
    (name="North Wall", kind=:wall,   A=3.5, P=9.0,  Lc=1.6, R=R_panel, tilt=90.0,  az=0.0,   F_sky=0.5, F_g=0.5, a_s=0.70, eps=0.90),
    (name="Floor",      kind=:floor,  A=6.0, P=10.0, Lc=1.6, R=R_panel, tilt=180.0, az=180.0, F_sky=0.0, F_g=1.0, a_s=0.0,  eps=0.90),
    (name="Glazing",    kind=:window, A=2.0, P=6.0,  Lc=0.7, R=R_glass, tilt=90.0,  az=180.0, F_sky=0.5, F_g=0.5, a_s=0.0,  eps=0.90),
]

T_a   = 35.0 + T0_K
x_a   = 0.012
P_ext = 101325.0
T_sky = T_sky_martin_berdahl(T_a, dew_point(T_a, P_ext, x_a) - T0_K)

cond = (
    name="Summer Van", is_cruise=false, N=4,
    T_amb=T_a, P_ext=P_ext, P_cab=P_ext, x_amb=x_a,
    u_ext=2.0, Ma=0.0, T_T=T_a, T_star=T_a, T_ext_ref=T_a,
    T_sky=T_sky, T_g=50.0 + T0_K,
    DNI=850.0, G_diff=110.0, sun_el=65.0, sun_az=180.0, rho_g=0.25,
    T_cab=23.0 + T0_K, T_sup_min=10.0 + T0_K, T_sup_max=40.0 + T0_K,
    T_bleed=180.0 + T0_K, T_pack=4.0 + T0_K,
    X_mid=1.6, D_ext=1.8, eps_int=0.85,
)

env  = solve_envelope(surfaces, 0.0, cond)
occ  = human_heat_release(cond.N, cond.T_cab - T0_K, env.t_o; Icl=0.50, fcl=1.15)
mev  = m_evap_water(occ.P_lat, cond.T_cab)
vent = solve_ventilation(cond, env.Q_walls, 250.0, occ, mev)
ecs  = solve_ecs_loads(cond, vent)
```

---

## Example 2: High-Altitude Pressurized Aircraft Cruise

```julia
using CabinThermal, CoolProp

z, Ma  = 11278.0, 0.72
T_a    = -56.5 + T0_K
P_ext  = isa_pressure(z)
P_cab  = P_ext + 53700.0
u_ext  = Ma * PropsSI("A", "T", T_a, "P", P_ext, "Air")

T_T    = stagnation_temp(T_a, Ma)
T_star = eckert_ref_temp(T_a, T_T)
Pr_st  = PropsSI("PRANDTL", "T", T_star, "P", P_ext, "Air")
T_aw   = adiabatic_wall_temp(T_a, T_T, Pr_st)
T_bld  = bleed_temp(T_T, 7.0)
```

Pass `T_ext_ref = T_aw`, `T_bleed = T_bld`, `is_cruise = true`, and `DNI = 0.0` (nighttime worst-case heating) into `cond`, then run the exact same 4 steps (`solve_envelope` $\to$ `human_heat_release` $\to$ `solve_ventilation` $\to$ `solve_ecs_loads`).

---

## Interactive Pluto Notebook

A full interactive Pluto.jl notebook with live sliders is included at [`examples/cabin_example.jl`](https://github.com/adrien-cloud/CabinThermal.jl/blob/main/examples/cabin_example.jl).
