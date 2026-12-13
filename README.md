# CabinThermal.jl

A lightweight, general-purpose Julia package for steady-state **cabin, vehicle, and enclosure thermal & HVAC modeling**, powered by `CoolProp.jl`.

## Features

- **Psychrometrics & Atmosphere (`psychrometrics.jl`)** — `CoolProp` wrappers for dry-air transport properties, moist-air enthalpy, saturation humidity ratio, specific volume, relative humidity, dew point, stream mixing, and ISA static pressure.
- **Convection Correlations (`convection.jl`)** — Churchill–Chu vertical plate and horizontal cylinder, unstable/stable horizontal plates, Churchill–Bernstein cross-flow cylinder with Richardson mixed-convection blending, and high-speed turbulent flat-plate boundary layers.
- **Solar & Long-Wave Radiation (`radiation.jl`)** — tilted-surface beam/diffuse/ground-reflected irradiance, angular glazing SHGC, and Martin–Berdahl clear-sky temperature.
- **Envelope Energy Balance (`envelope.jl`)** — steady-state opaque wall and glazing solvers using `bisect` and `fixed_point`, plus area-weighted mean radiant ($T_r$) and operative ($t_o$) temperatures.
- **Human Comfort & Air Quality (`comfort.jl`)** — Fanger-style sensible/latent metabolic heat release, evaporative moisture load, and steady-state $\text{CO}_2$ balance.
- **Ventilation & Air-Cycle ECS (`hvac.jl`)** — compressible stagnation/recovery/bleed air temperatures, coupled fresh-air/recirculation supply sizing, ideal coil load, and pack/trim-air split.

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

## Quick Example

```julia
using CabinThermal

# 1. Atmospheric & compressible flight conditions
P_ext  = isa_pressure(11278.0)
T_a    = -56.5 + T0_K
T_T    = stagnation_temp(T_a, 0.72)
T_star = eckert_ref_temp(T_a, T_T)

# 2. Occupant metabolic heat release (N = 100, t_cab = 21 C, t_o = 18 C)
occ = human_heat_release(100, 21.0, 18.0)
```

## License

MIT — see [LICENSE](LICENSE).
