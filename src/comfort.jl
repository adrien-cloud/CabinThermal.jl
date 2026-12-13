# Human metabolic heat release & indoor air quality (CO2)

"""
    human_heat_release(N, t_cab_C, t_o_C; AD=1.8, M=70.0, Icl=0.87, fcl=1.23, h_comb=7.8)

Compute steady-state sensible and latent metabolic heat release for `N` occupants using
Fanger's human body energy balance (assuming zero mechanical work and zero heat storage):

```math
t_{\\text{sk}} = 35.7 - 0.0275\\,M, \\qquad
q_{\\text{sk}} = \\frac{t_{\\text{sk}} - t_o}{0.155\\,I_{\\text{cl}} + \\frac{1}{f_{\\text{cl}} h_{\\text{comb}}}}, \\qquad
q_r = 0.0014\\,M\\,(34 - t_{\\text{cab}})
```
```math
q_{\\text{sens}} = q_{\\text{sk}} + q_r, \\qquad q_{\\text{lat}} = M - q_{\\text{sens}}
```

# Arguments
- `N`: number of occupants
- `t_cab_C`: cabin air dry-bulb temperature [°C]
- `t_o_C`: cabin operative temperature [°C]

# Keyword Arguments
- `AD=1.8`: Dubois body surface area [m²]
- `M=70.0`: metabolic rate [W/m²] (`1 met = 58.1 W/m²`)
- `Icl=0.87`: clothing thermal insulation [clo] (`1 clo = 0.155 m²·K/W`)
- `fcl=1.23`: clothing surface area factor [-]
- `h_comb=7.8`: combined convective + radiative outer heat transfer coefficient [W/(m²·K)]

# Returns
`(q_sens, q_lat, P_sens, P_lat)` with fluxes in [W/m²] and total cabin powers in [W].

# Example
```julia
occ = human_heat_release(4, 23.0, 25.0; M=70.0, Icl=0.50, fcl=1.15)
```
"""
function human_heat_release(N, t_cab_C, t_o_C; AD=1.8, M=70.0, Icl=0.87, fcl=1.23, h_comb=7.8)
    t_sk   = 35.7 - 0.0275 * M
    q_sk   = (t_sk - t_o_C) / (0.155 * Icl + 1.0 / (fcl * h_comb))
    q_r    = 0.0014 * M * (34.0 - t_cab_C)
    q_sens = q_sk + q_r
    q_lat  = M - q_sens
    return (q_sens=q_sens, q_lat=q_lat, P_sens=N*AD*q_sens, P_lat=N*AD*q_lat)
end

"""
    co2_ppm(N, V_fresh; c_out=415.0, c_breath=40000.0, Q_breath=5.0)

Compute steady-state cabin CO₂ concentration [ppm]:

```math
c_{\\text{room}} = c_{\\text{out}} + c_{\\text{breath}} \\frac{N\\,\\dot{Q}_{\\text{breath}}}{\\dot{V}_{\\text{fresh}}}
```

# Arguments
- `N`: number of occupants
- `V_fresh`: total fresh-air volumetric flow rate [m³/s]

# Keyword Arguments
- `c_out=415.0`: outdoor ambient CO₂ concentration [ppm]
- `c_breath=40000.0`: exhaled CO₂ concentration [ppm]
- `Q_breath=5.0`: breathing rate per occupant [L/min]
"""
co2_ppm(N, V_fresh; c_out=415.0, c_breath=40000.0, Q_breath=5.0) =
    c_out + c_breath * (N * Q_breath) / (V_fresh * 60000.0)

"""
    m_evap_water(P_lat, T_cab_K)

Compute total water vapor evaporation mass flow rate `ṁ_evap = P_lat / r_vap(T_cab)` [kg/s]
corresponding to occupant latent heat release `P_lat` [W] at cabin temperature `T_cab_K` [K].
"""
m_evap_water(P_lat, T_cab_K) = P_lat / r_vap_water(T_cab_K)
