# Natural, forced & mixed convection correlations (each returns h in W/(m^2*K))

"Churchill-Chu natural convection on a vertical plate."
Nu_vert_plate_nat(Ra, Pr) = Ra > 0 ? (0.825 + 0.387 * Ra^(1/6) / (1.0 + (0.492 / Pr)^(9/16))^(8/27))^2 : 0.0

"Churchill-Chu natural convection on a horizontal cylinder."
Nu_horiz_cyl_nat(Ra, Pr) = Ra > 0 ? (0.60 + 0.387 * Ra^(1/6) / (1.0 + (0.559 / Pr)^(9/16))^(8/27))^2 : 0.0

"Churchill-Bernstein forced convection on a cylinder in cross-flow."
Nu_cyl_forced(Re, Pr) =
    0.3 + (0.62 * Re^0.5 * Pr^(1/3) / (1.0 + (0.4 / Pr)^(2/3))^0.25) * (1.0 + (Re / 282000.0)^(5/8))^(4/5)

"Natural convection on a horizontal plate (unstable: hot up / cold down; stable: hot down / cold up)."
function Nu_horiz_plate_nat(Ra, Pr, unstable)
    if !unstable
        return 0.58 * Ra^0.20
    elseif Ra <= 1e7
        return 0.560 * Ra^0.25 / (1.0 + (0.492 / Pr)^(9/16))^(4/9)
    else
        return 0.14 * Ra^(1/3) * ((1.0 + 0.0107 * Pr) / (1.0 + 0.01 * Pr))^(1/3)
    end
end

"Natural convection heat transfer coefficient h [W/(m^2*K)]."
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

"External convection coefficient h [W/(m^2*K)] for an enclosure surface."
function external_conv(s, T_e, cond)
    if s.kind == :bulkhead
        return natural_conv(T_e, cond.T_amb, cond.P_ext, :vertical; Lc=s.Lc)

    elseif cond.u_ext > 5.0
        # High-speed turbulent flat-plate boundary layer (ASHRAE correlation)
        pr   = air_props(cond.T_star, cond.P_ext)
        Re_x = cond.u_ext * cond.X_mid / pr.nu
        return pr.rho * pr.cp * cond.u_ext * 0.185 * (log10(Re_x))^(-2.584) * pr.Pr^(-2/3)

    elseif s.kind == :floor
        return natural_conv(T_e, cond.T_ext_ref, cond.P_ext, :horiz_plate; A=s.A, P=s.P, hot_top=false)

    else
        # Low-speed cross-flow over cylindrical body (forced / mixed / natural via Ri)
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

"Internal natural convection coefficient h [W/(m^2*K)] inside an enclosure."
function internal_conv(s, T_i, T_cab, P_cab)
    if s.kind == :roof
        return natural_conv(T_i, T_cab, P_cab, :horiz_plate; A=s.A, P=s.P, hot_top=false)
    elseif s.kind == :floor
        return natural_conv(T_i, T_cab, P_cab, :horiz_plate; A=s.A, P=s.P, hot_top=true)
    else
        return natural_conv(T_i, T_cab, P_cab, :vertical; Lc=s.Lc)
    end
end
