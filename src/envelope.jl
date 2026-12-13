# Steady-state opaque wall, glazing & full-enclosure energy balances

"""
    inner_wall_temp(s, Te, cond)

Solve the steady-state inner surface temperature `Ti` [K] of surface `s` for a given
outer surface temperature `Te` [K], balancing wall conduction against internal natural
convection plus linearized interior long-wave radiation (`h_rad_i = 4 ε_int σ T_cab³`):

```math
T_i = \\frac{T_e / R_{\\text{cond}} + h_{i,\\text{eff}} A\\,T_{\\text{cab}}}{1 / R_{\\text{cond}} + h_{i,\\text{eff}} A}
```

Uses [`fixed_point`](@ref) because `h_i` depends on `|Ti - T_cab|`.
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
via [`bisect`](@ref) on outer skin temperature `Te ∈ [120 K, 460 K]`:

```math
\\alpha_s G_{\\text{tot}} A + h_e A (T_{\\text{ref}} - T_e)
+ \\varepsilon\\sigma A\\bigl[F_{\\text{sky}}(T_{\\text{sky}}^4 - T_e^4) + F_g(T_g^4 - T_e^4)\\bigr]
= \\frac{T_e - T_i(T_e)}{R_{\\text{cond}}}
```

# Returns
`(name, A, Te, Ti, he, hi_eff, U, Q_in)` where `Te, Ti` are in [°C], `he, hi_eff, U` in [W/(m²·K)],
and `Q_in` [W] is positive into the cabin.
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

Solve the steady-state heat transfer through glazing surface `s` using the overall
U-value + SHGC method (iterating `(Te, Ti)` with [`fixed_point`](@ref)):

```math
U_w = \\left(\\frac{1}{h_e} + R_w'' + \\frac{1}{h_{i,\\text{eff}}}\\right)^{-1}, \\qquad
\\dot{Q}_{\\text{in}} = U_w A (T_{\\text{ref}} - T_{\\text{cab}}) + A\\,(\\mathrm{SHGC}_b G_{\\text{beam}} + \\mathrm{SHGC}_d G_{\\text{diff}})
```

# Keyword Arguments
- `shgc_diff=0.75`: diffuse-radiation Solar Heat Gain Coefficient.

# Returns
`(name, A, Te, Ti, he, hi_eff, U, Q_in)`.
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

Solve all surfaces in `surfaces` (dispatching `:window` to [`solve_window_surface`](@ref)
and all others to [`solve_opaque_surface`](@ref)) and compute enclosure totals.

# Arguments
- `surfaces`: vector of surface `NamedTuple`s.
- `A_adiabatic`: area [m²] of any adiabatic interior partition held at `cond.T_cab` (use `0.0` if none).
- `cond`: operating condition `NamedTuple`.

# Returns
`(surfs, Q_walls, T_r, t_o)`:
- `surfs`: vector of solved surface results
- `Q_walls`: total envelope heat rate [W] (positive into the cabin)
- `T_r`: area-weighted mean radiant temperature [°C]
- `t_o`: cabin operative temperature `0.5 * (t_cab + T_r)` [°C]
"""
function solve_envelope(surfaces, A_adiabatic, cond)
    surfs   = [s.kind == :window ? solve_window_surface(s, cond) : solve_opaque_surface(s, cond) for s in surfaces]
    Q_walls = sum(x.Q_in for x in surfs)
    A_tot   = sum(x.A for x in surfs) + A_adiabatic
    T_r     = (sum(x.A * x.Ti for x in surfs) + A_adiabatic * (cond.T_cab - T0_K)) / A_tot
    t_o     = 0.5 * ((cond.T_cab - T0_K) + T_r)
    return (surfs=surfs, Q_walls=Q_walls, T_r=T_r, t_o=t_o)
end
