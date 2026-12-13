module CabinThermal

using CoolProp

include("psychrometrics.jl")
include("convection.jl")
include("radiation.jl")
include("envelope.jl")
include("comfort.jl")
include("hvac.jl")

export SIGMA, G_ACCEL, GAMMA, T0_K
export bisect, fixed_point
export air_props, h_moist, W_sat, v_dry_air, rel_hum, dew_point, r_vap_water, mix_streams, isa_pressure
export Nu_vert_plate_nat, Nu_horiz_cyl_nat, Nu_horiz_plate_nat, Nu_cyl_forced
export natural_conv, external_conv, internal_conv
export shgc_beam, solar_gains, T_sky_martin_berdahl
export inner_wall_temp, solve_opaque_surface, solve_window_surface, solve_envelope
export human_heat_release, co2_ppm, m_evap_water
export stagnation_temp, eckert_ref_temp, adiabatic_wall_temp, bleed_temp
export solve_ventilation, solve_ecs_loads

end # module
