# CabinThermal.jl

`CabinThermal.jl` is a lightweight Julia package for steady-state thermal, psychrometric, comfort, and HVAC/ECS modeling of enclosed cabins and vehicles.

## Installation

```julia
using Pkg
Pkg.add(url="https://github.com/adrien-cloud/CabinThermal.jl")
```

## Package Architecture

1. **Psychrometrics & ISA** — `CoolProp`-backed dry and humid air properties, stream mixing, ISA static pressure, plus lightweight `bisect` and `fixed_point` solvers.
2. **Convection & Radiation** — natural, forced, and mixed convection correlations, tilted-surface solar irradiance, glazing SHGC, and Martin–Berdahl clear-sky radiation.
3. **Envelope Balance** — steady-state opaque wall and glazing heat transfer, mean radiant temperature $T_r$, and operative temperature $t_o$.
4. **Human Comfort & HVAC/ECS** — Fanger sensible/latent occupant heat release, $\text{CO}_2$ balance, coupled fresh-air/recirculation supply sizing, ideal coil load, and air-cycle pack/trim split.

See the [User Guide](guide.md) for a step-by-step workflow, or browse the [API Reference](api.md).
