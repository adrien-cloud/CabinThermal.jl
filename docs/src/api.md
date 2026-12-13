# API Reference

## Physical Constants
```@docs
SIGMA
G_ACCEL
GAMMA
T0_K
```

## Psychrometrics, ISA & Numerics
```@docs
bisect
fixed_point
air_props
h_moist
W_sat
v_dry_air
rel_hum
dew_point
r_vap_water
mix_streams
isa_pressure
```

## Convection Correlations
```@docs
Nu_vert_plate_nat
Nu_horiz_cyl_nat
Nu_horiz_plate_nat
Nu_cyl_forced
natural_conv
external_conv
internal_conv
```

## Solar & Long-Wave Radiation
```@docs
shgc_beam
solar_gains
T_sky_martin_berdahl
```

## Envelope Energy Balance
```@docs
inner_wall_temp
solve_opaque_surface
solve_window_surface
solve_envelope
```

## Human Comfort & Air Quality
```@docs
human_heat_release
co2_ppm
m_evap_water
```

## Compressible Flow, Ventilation & ECS
```@docs
stagnation_temp
eckert_ref_temp
adiabatic_wall_temp
bleed_temp
solve_ventilation
solve_ecs_loads
```
