# Natural, forced & mixed convection correlations (each returns h in W/(m^2*K))

"""
    Nu_vert_plate_nat(Ra, Pr)

Churchill–Chu average Nusselt number for natural convection on an isothermal vertical plate
(valid for `Ra <= 1e12`).
"""
Nu_vert_plate_nat(Ra, Pr) = Ra > 0 ? (0.825 + 0.387 * Ra^(1/6) / (1.0 + (0.492 / Pr)^(9/16))^(8/27))^2 : 0.0

"""
    Nu_horiz_cyl_nat(Ra, Pr)

Churchill–Chu average Nusselt number for natural convection on a horizontal cylinder
(valid for `Ra <= 1e12`).
"""
Nu_horiz_cyl_nat(Ra, Pr) = Ra > 0 ? (0.60 + 0.387 * Ra^(1/6) / (1.0 + (0.559 / Pr)^(9/16))^(8/27))^2 : 0.0

"""
    Nu_cyl_forced(Re, Pr)

Churchill–Bernstein average Nusselt number for forced cross-flow over a circular cylinder
(valid for `Re * Pr > 0.2`).
"""
Nu_cyl_forced(Re, Pr) =
    0.3 + (0.62 * Re^0.5 * Pr^(1/3) / (1.0 + (0.4 / Pr)^(2/3))^0.25) * (1.0 + (Re / 282000.0)^(5/8))^(4/5)

"""
    Nu_horiz_plate_nat(Ra, Pr, unstable)

Average Nusselt number for natural convection on a horizontal plate.
Set `unstable=true` for a heated upper surface or cooled lower surface, and `false` otherwise.
"""
function Nu_horiz_plate_nat(Ra, Pr, unstable)
    if !unstable
        return 0.58 * Ra^0.20
    elseif Ra <= 1e7
        return 0.560 * Ra^0.25 / (1.0 + (0.492 / Pr)^(9/16))^(4/9)
    else
        return 0.14 * Ra^(1/3) * ((1.0 + 0.0107 * Pr) / (1.0 + 0.01 * Pr))^(1/3)
    end
end

"""
    natural_conv(T_s, T_inf, P_Pa, mode; Lc=1.0, A=1.0, P=1.0, D=1.0, hot_top=true)

Compute natural convection heat transfer coefficient `h` [W/(m²·K)] between surface temperature
`T_s` [K] and ambient air `T_inf` [K] at pressure `P_Pa` [Pa].

`mode` may be `:vertical` (uses `Lc`), `:cylinder` (uses `D`), or `:horiz_plate` (uses `A/P` and `hot_top`).
"""
function natural_conv(T_s, T_inf, P_Pa, mode; Lc=1.0, A=1.0, P=1.0, D=1.0, hot_top=true)
    pr    = air_props(0.5 * (T_s + T_inf), P_Pa)
    L_eff = mode == :horiz_plate ? A / P : (mode == :cylinder ? D : Lc)
    Ra    = (G_ACCEL * pr.beta * abs(T_s - T_inf) * L_eff^3 / pr.nu^2) * pr.Pr

    if mode == :vertical
        Nu = Nu_vert_plate_nat(Ra, pr.Pr)
    elseif mode == :cylinder
        Nu = Nu_horiz_cyl_nat(Ra, pr.Pr)
    else
        unstable = (T_s > T_inf && hot_top) || (T_s < T_inf && !hot_top)
        Nu = Nu_horiz_plate_nat(Ra, pr.Pr, unstable)
    end
    return max(Nu * pr.k / L_eff, 0.15)
end

"""
    external_conv(s, T_e, cond)

Compute external convection coefficient `h` [W/(m²·K)] on surface `s` at outer temperature `T_e` [K].

- `:bulkhead` uses vertical natural convection against `cond.T_amb`.
- High-speed flow (`cond.u_ext > 5.0` m/s) uses the ASHRAE turbulent flat-plate correlation at `cond.X_mid`.
- Low-speed flow uses horizontal-plate natural convection for `:floor` and Churchill–Bernstein /
  Churchill–Chu mixed cylinder convection (blended via Richardson number `Ri = Gr/Re²`) for other surfaces.
"""
function external_conv(s, T_e, cond)
    if s.kind == :bulkhead
        return natural_conv(T_e, cond.T_amb, cond.P_ext, :vertical; Lc=s.Lc)

    elseif cond.u_ext > 5.0
        pr   = air_props(cond.T_star, cond.P_ext)
        Re_x = cond.u_ext * cond.X_mid / pr.nu
        return pr.rho * pr.cp * cond.u_ext * 0.185 * (log10(Re_x))^(-2.584) * pr.Pr^(-2/3)

    elseif s.kind == :floor
        return natural_conv(T_e, cond.T_ext_ref, cond.P_ext, :horiz_plate; A=s.A, P=s.P, hot_top=false)

    else
        pr   = air_props(0.5 * (T_e + cond.T_ext_ref), cond.P_ext)
        Re   = cond.u_ext * cond.D_ext / pr.nu
        Gr   = G_ACCEL * pr.beta * abs(T_e - cond.T_ext_ref) * cond.D_ext^3 / pr.nu^2
        Ri   = Gr / Re^2
        Nu_f = Nu_cyl_forced(Re, pr.Pr)
        Nu_n = Nu_horiz_cyl_nat(Gr * pr.Pr, pr.Pr)
        Nu   = Ri < 0.1 ? Nu_f : (Ri > 10.0 ? Nu_n : (Nu_f^3 + Nu_n^3)^(1/3))
        return Nu * pr.k / cond.D_ext
    end
end

"""
    internal_conv(s, T_i, T_cab, P_cab)

Compute internal natural convection coefficient `h` [W/(m²·K)] on surface `s` at inner temperature
`T_i` [K] facing cabin air at `(T_cab, P_cab)`.
"""
function internal_conv(s, T_i, T_cab, P_cab)
    if s.kind == :roof
        return natural_conv(T_i, T_cab, P_cab, :horiz_plate; A=s.A, P=s.P, hot_top=false)
    elseif s.kind == :floor
        return natural_conv(T_i, T_cab, P_cab, :horiz_plate; A=s.A, P=s.P, hot_top=true)
    else
        return natural_conv(T_i, T_cab, P_cab, :vertical; Lc=s.Lc)
    end
end
