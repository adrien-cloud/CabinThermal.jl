# Human metabolic heat release & indoor air quality (CO2)

"""
    human_heat_release(N, t_cab_C, t_o_C; AD=1.8, M=70.0, Icl=0.87, fcl=1.23, h_comb=7.8)

Compute sensible and latent heat release for `N` occupants at cabin air temperature `t_cab_C` [°C]
and operative temperature `t_o_C` [°C] using Fanger's steady-state comfort balance.

Returns `(q_sens, q_lat, P_sens, P_lat)` with fluxes in [W/m²] and totals in [W].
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

Steady-state cabin CO₂ concentration [ppm] for `N` occupants and fresh airflow `V_fresh` [m³/s]
(`Q_breath` in L/min per occupant).
"""
co2_ppm(N, V_fresh; c_out=415.0, c_breath=40000.0, Q_breath=5.0) =
    c_out + c_breath * (N * Q_breath) / (V_fresh * 60000.0)

"""
    m_evap_water(P_lat, T_cab_K)

Evaporated moisture mass flow [kg/s] corresponding to latent heat release `P_lat` [W]
at cabin temperature `T_cab_K` [K].
"""
m_evap_water(P_lat, T_cab_K) = P_lat / r_vap_water(T_cab_K)
