# Compressible flow, cabin ventilation/recirculation & air-cycle ECS sizing

"""
    stagnation_temp(T_a, Ma)

Compute total (stagnation) air temperature [K] for static ambient temperature `T_a` [K]
and flight Mach number `Ma`:

```math
T_T = T_a \\left(1 + \\frac{\\gamma - 1}{2}\\,\\mathrm{Ma}^2\\right)
```
"""
stagnation_temp(T_a, Ma) = T_a * (1.0 + 0.5 * (GAMMA - 1.0) * Ma^2)

"""
    eckert_ref_temp(T_a, T_T)

Compute Eckert's reference temperature [K] for evaluating variable air properties inside
a compressible turbulent boundary layer:

```math
T^* = \\frac{T_a + T_T}{2} + 0.22\\,(T_T - T_a)
```
"""
eckert_ref_temp(T_a, T_T) = 0.5 * (T_a + T_T) + 0.22 * (T_T - T_a)

"""
    adiabatic_wall_temp(T_a, T_T, Pr_star)

Compute the adiabatic wall (recovery) temperature [K] for a turbulent boundary layer
with recovery factor `r = Pr(T*)^(1/3)`:

```math
T_{\\text{aw}} = T_a + \\mathrm{Pr}(T^*)^{1/3}\\,(T_T - T_a)
```
"""
adiabatic_wall_temp(T_a, T_T, Pr_star) = T_a + Pr_star^(1/3) * (T_T - T_a)

"""
    bleed_temp(T_T, pi_c)

Compute isentropic engine compressor bleed air temperature [K] from stagnation temperature
`T_T` [K] and compression ratio `pi_c`:

```math
T_{\\text{bleed}} = T_T\\,\\pi_c^{(\\gamma - 1)/\\gamma}
```
"""
bleed_temp(T_T, pi_c) = T_T * pi_c^((GAMMA - 1.0) / GAMMA)

"""
    solve_ventilation(cond, Q_walls, Q_elec, occ, m_evap;
                      V_fresh_per_person=282e-3/60, m_fresh_per_person=0.25/60)

Solve the coupled cabin sensible energy balance, fresh-air requirement, supply temperature
clamping (`[cond.T_sup_min, cond.T_sup_max]`), cabin air recirculation, and moisture mass balance.

If 100% fresh air can offset `Q_sens_net = Q_walls + Q_elec + occ.P_sens` within
`[T_sup_min, T_sup_max]`, the exact supply temperature is solved by [`bisect`](@ref) with zero
recirculation. Otherwise `T_sup` is clamped to the violated bound and recirculated mass flow
`m_rec` and cabin humidity `x_cab` are solved via [`fixed_point`](@ref).

# Arguments
- `cond`: operating condition `NamedTuple`
- `Q_walls`: total envelope heat transfer [W] (positive into cabin)
- `Q_elec`: internal electrical/equipment heat dissipation [W]
- `occ`: occupant `NamedTuple` from [`human_heat_release`](@ref)
- `m_evap`: evaporated moisture mass flow [kg/s] from [`m_evap_water`](@ref)

# Keyword Arguments
- `V_fresh_per_person=282e-3/60`: minimum fresh airflow per occupant [m³/s] (default: 282 L/min, FAR/JAR 25.831)
- `m_fresh_per_person=0.25/60`: minimum fresh dry-air mass flow per occupant [kg/s] (default: 0.25 kg/min)

# Returns
`(Q_sens_net, m_fresh, CO2_ppm, recirc, T_sup_K, T_sup, m_sup, m_rec, x_sup, x_cab, phi_cab, h_cab_J, h_sup_J)`.
"""
function solve_ventilation(cond, Q_walls, Q_elec, occ, m_evap;
                           V_fresh_per_person=282e-3 / 60.0,
                           m_fresh_per_person=0.25 / 60.0)
    Q_sens_net  = Q_walls + Q_elec + occ.P_sens
    V_fresh     = cond.N * V_fresh_per_person
    CO2         = co2_ppm(cond.N, V_fresh)
    h_cab_fresh = h_moist(cond.T_cab, cond.P_cab, cond.x_amb)

    function solve_given_xcab(x_cab_in)
        m_fresh = max(cond.N * m_fresh_per_person, V_fresh / v_dry_air(cond.T_cab, cond.P_cab, x_cab_in))
        f_T(T)  = m_fresh * (h_cab_fresh - h_moist(T, cond.P_cab, cond.x_amb)) - Q_sens_net

        if f_T(cond.T_sup_min) < 0.0
            recirc, T_sup = true, cond.T_sup_min
        elseif f_T(cond.T_sup_max) > 0.0
            recirc, T_sup = true, cond.T_sup_max
        else
            recirc = false
            T_sup  = bisect(f_T, cond.T_sup_min, cond.T_sup_max)
        end

        if !recirc
            m_sup, m_rec, x_sup = m_fresh, 0.0, cond.x_amb
            x_cab = x_sup + m_evap / m_sup
        else
            function next_xmix(xm)
                xs = min(max(xm, 0.0), W_sat(T_sup, cond.P_cab))
                ms = Q_sens_net / (h_moist(cond.T_cab, cond.P_cab, xs) - h_moist(T_sup, cond.P_cab, xs))
                mr = max(0.0, ms - m_fresh)
                xc = xs + m_evap / ms
                return (m_fresh * cond.x_amb + mr * xc) / ms
            end
            x_mix = fixed_point(next_xmix, cond.x_amb)
            x_sup = min(max(x_mix, 0.0), W_sat(T_sup, cond.P_cab))
            m_sup = Q_sens_net / (h_moist(cond.T_cab, cond.P_cab, x_sup) - h_moist(T_sup, cond.P_cab, x_sup))
            m_rec = max(0.0, m_sup - m_fresh)
            x_cab = x_sup + m_evap / m_sup
        end
        return (m_fresh=m_fresh, recirc=recirc, T_sup=T_sup, m_sup=m_sup, m_rec=m_rec, x_sup=x_sup, x_cab=x_cab)
    end

    x_cab_0 = cond.x_amb + m_evap / (cond.N * m_fresh_per_person)
    x_cab   = fixed_point(xc -> solve_given_xcab(xc).x_cab, x_cab_0)
    st      = solve_given_xcab(x_cab)

    return (Q_sens_net=Q_sens_net, m_fresh=st.m_fresh, CO2_ppm=CO2, recirc=st.recirc,
            T_sup_K=st.T_sup, T_sup=st.T_sup-T0_K, m_sup=st.m_sup, m_rec=st.m_rec,
            x_sup=st.x_sup, x_cab=st.x_cab, phi_cab=100*rel_hum(cond.T_cab, cond.P_cab, st.x_cab),
            h_cab_J=h_moist(cond.T_cab, cond.P_cab, st.x_cab),
            h_sup_J=h_moist(st.T_sup, cond.P_cab, st.x_sup))
end

"""
    solve_ecs_loads(cond, vent)

Compute the thermal conditioning power from two perspectives:
1. **Ideal air-handling coil (`Q_coil_tot` [kW]):** enthalpy difference between the mixed
   fresh + recirculated stream and the required supply state `(T_sup, x_sup)`.
2. **Air-cycle ECS (`m_pack`, `m_trim`, `Q_pack`, `Q_aux`):** splits airflow between cold
   pack outlet air (`cond.T_pack`), hot bleed trim air (`cond.T_bleed`), and auxiliary heating
   `Q_aux` when hot trim + recirculation alone cannot reach `T_sup`.

# Returns
`(Q_coil_tot, m_pack, m_trim, Q_pack, Q_aux)` with powers in [kW] and mass flows in [kg/s].
"""
function solve_ecs_loads(cond, vent)
    h_amb = h_moist(cond.T_amb, cond.P_cab, cond.x_amb)
    mix   = mix_streams(vent.m_fresh, cond.x_amb, h_amb, vent.m_rec, vent.x_cab, vent.h_cab_J)
    Q_coil_tot = vent.m_sup * (vent.h_sup_J - mix.h)

    x_pack  = min(cond.x_amb, W_sat(cond.T_pack, cond.P_cab))
    h_bleed = h_moist(cond.T_bleed, cond.P_cab, cond.x_amb)
    h_pack  = h_moist(cond.T_pack, cond.P_cab, x_pack)

    m_trim_raw = ((vent.m_sup * vent.h_sup_J - vent.m_rec * vent.h_cab_J) - vent.m_fresh * h_pack) / (h_bleed - h_pack)

    if m_trim_raw < 0.0
        m_pack = max(vent.m_fresh, vent.m_sup * (cond.T_cab - vent.T_sup_K) / (cond.T_cab - cond.T_pack))
        m_trim = 0.0
        Q_pack = m_pack * (h_pack - h_bleed)
        Q_aux  = 0.0
    elseif m_trim_raw > vent.m_fresh
        m_pack, m_trim = 0.0, vent.m_fresh
        Q_pack = 0.0
        Q_aux  = vent.m_sup * vent.h_sup_J - (vent.m_fresh * h_bleed + vent.m_rec * vent.h_cab_J)
    else
        m_trim = m_trim_raw
        m_pack = vent.m_fresh - m_trim
        Q_pack = m_pack * (h_pack - h_bleed)
        Q_aux  = 0.0
    end

    return (Q_coil_tot=Q_coil_tot/1e3, m_pack=m_pack, m_trim=m_trim, Q_pack=Q_pack/1e3, Q_aux=Q_aux/1e3)
end
