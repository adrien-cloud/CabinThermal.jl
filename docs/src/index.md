# CabinThermal.jl

`CabinThermal.jl` is a lightweight Julia package for steady-state thermal, psychrometric, comfort, and HVAC/ECS modeling of enclosed cabins and vehicles.

## Installation

```julia
using Pkg
Pkg.add(url="https://github.com/adrien-cloud/CabinThermal.jl")
```

## Where to Start

- **[How-To Guide](howto.md)** — step-by-step student tutorial: installation, wall resistance calculation, building ground/cruise conditions, clothing & ventilation tables, parametric sweeps, sanity checks, and troubleshooting.
- **[User Guide](guide.md)** — input field reference (`surface` and `cond`) and complete worked examples for both ground cooling and high-altitude cruise heating.
- **[Physics & Equations](physics.md)** — sign conventions, Kelvin vs. Celsius units cheat sheet, all heat-transfer and comfort formulas, and correlation validity ranges.
- **[API Reference](api.md)** — full documentation of every exported constant and function.
