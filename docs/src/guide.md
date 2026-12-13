# User Guide

Every steady-state cabin calculation follows four clean steps:

## 1. Define Enclosure Surfaces

Each heat-transferring surface is described by a `NamedTuple`:

| Field | Units | Description |
| :--- | :--- | :--- |
| `name` | `String` | Display label |
| `kind` | `Symbol` | `:roof`, `:wall`, `:floor`, `:bulkhead`, or `:window` |
| `A`, `P`, `Lc` | m², m, m | Area, perimeter, and characteristic height/length |
| `R` | m²·K/W | Unit conductive resistance $\sum e_i / k_i$ |
| `tilt`, `az` | deg | Tilt from horizontal (`0` roof, `90` wall, `180` floor) and azimuth (`180` South, `0` North) |
| `F_sky`, `F_g` | — | View factors to sky and ground |
| `a_s`, `eps` | — | Exterior solar absorptance and IR emissivity |

## 2. Define the Operating Condition

Specify the ambient atmosphere, solar irradiance, cabin setpoint, and supply temperature bounds in a `NamedTuple` `cond`:
- For **parked / ground** cases, set `is_cruise = false`, `u_ext` (wind speed), `T_ext_ref = T_amb`, and compute `T_sky = T_sky_martin_berdahl(T_amb, t_dp)`.
- For **high-speed cruise** cases, set `is_cruise = true`, `P_ext = isa_pressure(z)`, `T_T = stagnation_temp(T_a, Ma)`, `T_star = eckert_ref_temp(T_a, T_T)`, and `T_ext_ref = adiabatic_wall_temp(T_a, T_T, Pr_star)`.

## 3. Chain the Four Solvers

```julia
env  = solve_envelope(surfaces, A_adiabatic, cond)
occ  = human_heat_release(cond.N, cond.T_cab - T0_K, env.t_o)
mev  = m_evap_water(occ.P_lat, cond.T_cab)
vent = solve_ventilation(cond, env.Q_walls, Q_elec, occ, mev)
ecs  = solve_ecs_loads(cond, vent)
```

## 4. Explore the Interactive Notebook

An interactive Pluto.jl example modeling a parked passenger van in summer sun is included in [`examples/cabin_example.jl`](https://github.com/adrien-cloud/CabinThermal.jl/blob/main/examples/cabin_example.jl).
