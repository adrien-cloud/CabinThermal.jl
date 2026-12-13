# CabinThermal.jl

[![CI](https://github.com/adrien-cloud/CabinThermal.jl/actions/workflows/CI.yml/badge.svg)](https://github.com/adrien-cloud/CabinThermal.jl/actions/workflows/CI.yml)
[![Docs](https://img.shields.io/badge/docs-dev-blue.svg)](https://adrien-cloud.github.io/CabinThermal.jl/dev/)
[![License: MIT](https://img.shields.io/badge/License-MIT-blue.svg)](LICENSE)

A lightweight, general-purpose Julia package for steady-state **cabin, vehicle, and enclosure thermal & HVAC modeling**, powered by [`CoolProp.jl`](https://github.com/CoolProp/CoolProp.jl).

---

## Overview

`CabinThermal.jl` provides clean, composable building blocks to compute the steady-state thermal and moisture balance of any enclosed space — aircraft cabins, passenger cars, armored vehicles, or conditioned rooms:

| Module | File | What it provides |
| :--- | :--- | :--- |
| **Psychrometrics & ISA** | `src/psychrometrics.jl` | `CoolProp` dry-air & moist-air helpers (`air_props`, `h_moist`, `W_sat`, `v_dry_air`, `rel_hum`, `dew_point`, `r_vap_water`), `mix_streams`, `isa_pressure`, plus `bisect` & `fixed_point`. |
| **Convection** | `src/convection.jl` | Churchill–Chu natural convection (vertical plate, horizontal cylinder), unstable/stable horizontal plates, Churchill–Bernstein cross-flow cylinder with Richardson mixed-convection blending, and high-speed turbulent flat-plate boundary layers. |
| **Radiation** | `src/radiation.jl` | Tilted-surface beam, sky-diffuse, and ground-reflected irradiance (`solar_gains`), angular glazing `shgc_beam`, and Martin–Berdahl clear-sky temperature (`T_sky_martin_berdahl`). |
| **Envelope Balance** | `src/envelope.jl` | Steady-state opaque wall (`solve_opaque_surface`), glazing (`solve_window_surface`), and full-enclosure (`solve_envelope`) solvers returning heat loads, skin/liner temperatures, $U$-values, mean radiant $T_r$, and operative temperature $t_o$. |
| **Human Comfort & IAQ** | `src/comfort.jl` | Fanger-style sensible/latent metabolic heat release (`human_heat_release`), evaporative moisture rate (`m_evap_water`), and steady-state $\text{CO}_2$ balance (`co2_ppm`). |
| **Ventilation & ECS** | `src/hvac.jl` | Compressible flow (`stagnation_temp`, `eckert_ref_temp`, `adiabatic_wall_temp`, `bleed_temp`), coupled fresh-air/recirculation sizing (`solve_ventilation`), ideal coil load & air-cycle pack/trim split (`solve_ecs_loads`). |

---

## Installation

```julia
using Pkg
Pkg.add(url="https://github.com/adrien-cloud/CabinThermal.jl")
```

For local development:
```julia
using Pkg
Pkg.develop(path="/path/to/CabinThermal.jl")
```

---

## Quick Start

```julia
using CabinThermal

# 1. Define surfaces of a simple enclosure (e.g. a parked van in summer sun)
R_wall = 0.001/50.0 + 0.030/0.040 + 0.003/0.20   # [m²·K/W]
R_win  = 0.005/1.0                                # [m²·K/W]

surfaces = [
    (name="Roof",       kind=:roof,   A=6.0, P=10.0, Lc=1.6, R=R_wall, tilt=0.0,   az=180.0, F_sky=1.0, F_g=0.0, a_s=0.70, eps=0.90),
    (name="South Wall", kind=:wall,   A=3.5, P=9.0,  Lc=1.6, R=R_wall, tilt=90.0,  az=180.0, F_sky=0.5, F_g=0.5, a_s=0.70, eps=0.90),
    (name="North Wall", kind=:wall,   A=3.5, P=9.0,  Lc=1.6, R=R_wall, tilt=90.0,  az=0.0,   F_sky=0.5, F_g=0.5, a_s=0.70, eps=0.90),
    (name="Floor",      kind=:floor,  A=6.0, P=10.0, Lc=1.6, R=R_wall, tilt=180.0, az=180.0, F_sky=0.0, F_g=1.0, a_s=0.0,  eps=0.90),
    (name="Glazing",    kind=:window, A=2.0, P=6.0,  Lc=0.7, R=R_win,  tilt=90.0,  az=180.0, F_sky=0.5, F_g=0.5, a_s=0.0,  eps=0.90),
]

# 2. Define operating condition (35 °C ambient, 12 g/kg humidity, midday sun, 4 passengers)
T_a   = 35.0 + T0_K
x_a   = 0.012
P_ext = 101325.0
T_sky = T_sky_martin_berdahl(T_a, dew_point(T_a, P_ext, x_a) - T0_K)

cond = (
    name="Summer Parked Van", is_cruise=false, N=4,
    T_amb=T_a, P_ext=P_ext, P_cab=P_ext, x_amb=x_a,
    u_ext=2.0, Ma=0.0, T_T=T_a, T_star=T_a, T_ext_ref=T_a,
    T_sky=T_sky, T_g=50.0 + T0_K,
    DNI=850.0, G_diff=110.0, sun_el=65.0, sun_az=180.0, rho_g=0.25,
    T_cab=23.0 + T0_K, T_sup_min=10.0 + T0_K, T_sup_max=40.0 + T0_K,
    T_bleed=180.0 + T0_K, T_pack=2.0 + T0_K,
    X_mid=2.0, D_ext=1.8, eps_int=0.85,
)

# 3. Solve envelope -> occupants -> ventilation -> HVAC
env  = solve_envelope(surfaces, 0.0, cond)
occ  = human_heat_release(cond.N, cond.T_cab - T0_K, env.t_o)
mev  = m_evap_water(occ.P_lat, cond.T_cab)
vent = solve_ventilation(cond, env.Q_walls, 200.0, occ, mev)
ecs  = solve_ecs_loads(cond, vent)

println("Envelope load: ", round(env.Q_walls, digits=1), " W")
println("Supply air:    ", round(vent.T_sup, digits=1), " °C at ", round(vent.m_sup, digits=3), " kg/s")
println("Total coil:    ", round(ecs.Q_coil_tot, digits=2), " kW")
```

---

## Interactive Example Notebook

See [`examples/cabin_example.jl`](examples/cabin_example.jl) for a complete, interactive **Pluto.jl** notebook modeling a parked utility vehicle cabin with live sliders for ambient temperature, solar irradiance, and passenger count.

---

## Documentation

- **[How-To Guide](docs/src/howto.md)** — step-by-step student tutorial (geometry, wall layups, operating conditions, clothing & ventilation norms, parametric sweeps, sanity checks, and troubleshooting).
- **[User Guide](docs/src/guide.md)**, **[Physics & Equations](docs/src/physics.md)**, and **[API Reference](docs/src/api.md)** — built with `Documenter.jl`.
- In Julia or Pluto, use `?function_name` (e.g., `?solve_envelope`, `?human_heat_release`) to inspect docstrings directly.

## Running Tests

```julia
using Pkg
Pkg.activate(".")
Pkg.test()
```

## License

MIT — see [LICENSE](LICENSE).
