# Steady-state opaque wall, glazing & full-enclosure energy balances

"""
    inner_wall_temp(s, Te, cond)

Solve the inner surface temperature `Ti` [K] of surface `s` for a given outer surface
temperature `Te` [K] via fixed-point iteration on internal natural convection plus
linearized interior radiation.
"""
function inner_wall_temp(s, Te, cond)
    R_cond  = s.R / s.A
    h_rad_i = 4.0 * cond.eps_int * SIGMA * cond.T_cab^3
    function next_Ti(Ti)
        hi = internal_conv(s, Ti, cond.T_cab, cond.P_cab) + h_rad_i
        return (Te / R_cond + hi * s.A * cond.T_cab) / (1.0 / R_cond + hi * s.A)
    end
    return fixed_point(next_Ti, cond.T_cab + 0.1 * (Te - cond.T_cab))
end

"""
    solve_opaque_surface(s, cond)

Solve the steady-state energy balance `Q_ext(Te) = Q_cond(Te)` for opaque surface `s`
using bisection on `Te`. Returns `(name, A, Te, Ti, he, hi_eff, U, Q_in)` with
temperatures in °C and `Q_in` [W] positive into the enclosure.
"""
function solve_opaque_surface(s, cond)
    sol    = solar_gains(s, cond)
    R_cond = s.R / s.A
    T_ref  = s.kind == :bulkhead ? cond.T_amb : cond.T_ext_ref

    Q_ext(Te)  = s.a_s * sol.G_tot * s.A +
                 external_conv(s, Te, cond) * s.A * (T_ref - Te) +
                 s.eps * SIGMA * s.A * (s.F_sky*(cond.T_sky^4 - Te^4) + s.F_g*(cond.T_g^4 - Te^4))
    Q_cond(Te) = (Te - inner_wall_temp(s, Te, cond)) / R_cond

    Te = bisect(T -> Q_ext(T) - Q_cond(T), 120.0, 460.0)
    Ti = inner_wall_temp(s, Te, cond)
    he = external_conv(s, Te, cond)
    hi = internal_conv(s, Ti, cond.T_cab, cond.P_cab) + 4.0 * cond.eps_int * SIGMA * cond.T_cab^3
    U  = 1.0 / (1.0/he + s.R + 1.0/hi)

    return (name=s.name, A=s.A, Te=Te-T0_K, Ti=Ti-T0_K, he=he, hi_eff=hi, U=U, Q_in=Q_cond(Te))
end

"""
    solve_window_surface(s, cond; shgc_diff=0.75)

Solve the steady-state thermal conduction/convection and transmitted solar gain for glazing
surface `s` using the U-value + SHGC method. Returns `(name, A, Te, Ti, he, hi_eff, U, Q_in)`.
"""
function solve_window_surface(s, cond; shgc_diff=0.75)
    sol     = solar_gains(s, cond)
    h_rad_i = 4.0 * cond.eps_int * SIGMA * cond.T_cab^3

    function next_T((Te, Ti))
        he   = external_conv(s, Te, cond)
        hi   = internal_conv(s, Ti, cond.T_cab, cond.P_cab) + h_rad_i
        q_th = (cond.T_ext_ref - cond.T_cab) / (1.0/he + s.R + 1.0/hi)
        return (cond.T_ext_ref - q_th / he, cond.T_cab + q_th / hi)
    end

    T0     = 0.5 * (cond.T_ext_ref + cond.T_cab)
    Te, Ti = fixed_point(next_T, (T0, T0))
    he     = external_conv(s, Te, cond)
    hi     = internal_conv(s, Ti, cond.T_cab, cond.P_cab) + h_rad_i
    Uw     = 1.0 / (1.0/he + s.R + 1.0/hi)
    Q_in   = Uw * s.A * (cond.T_ext_ref - cond.T_cab) + s.A * (sol.shgc_b * sol.G_beam + shgc_diff * sol.G_diff)
    return (name=s.name, A=s.A, Te=Te-T0_K, Ti=Ti-T0_K, he=he, hi_eff=hi, U=Uw, Q_in=Q_in)
end

"""
    solve_envelope(surfaces, A_adiabatic, cond)

Solve all surfaces in `surfaces`, sum total envelope heat transfer `Q_walls` [W], and compute
the area-weighted mean radiant temperature `T_r` [°C] and operative temperature `t_o` [°C]
(including any adiabatic interior partition area `A_adiabatic` [m²] held at `cond.T_cab`).
"""
function solve_envelope(surfaces, A_adiabatic, cond)
    surfs   = [s.kind == :window ? solve_window_surface(s, cond) : solve_opaque_surface(s, cond) for s in surfaces]
    Q_walls = sum(x.Q_in for x in surfs)
    A_tot   = sum(x.A for x in surfs) + A_adiabatic
    T_r     = (sum(x.A * x.Ti for x in surfs) + A_adiabatic * (cond.T_cab - T0_K)) / A_tot
    t_o     = 0.5 * ((cond.T_cab - T0_K) + T_r)
    return (surfs=surfs, Q_walls=Q_walls, T_r=T_r, t_o=t_o)
end
