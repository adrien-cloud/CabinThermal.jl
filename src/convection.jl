# Natural, forced & mixed convection correlations (each returns h in W/(m^2*K))

"""
    Nu_vert_plate_nat(Ra, Pr)

Churchill–Chu average Nusselt number for natural convection on an isothermal vertical plate
(valid for `10⁻¹ ≤ Ra ≤ 10¹²`):

```math
\\overline{\\mathrm{Nu}}_L = \\left[ 0.825 + \\frac{0.387\\,\\mathrm{Ra}^{1/6}}{\\left(1 + (0.492/\\mathrm{Pr})^{9/16}\\right)^{8/27}} \\right]^2
```
"""
Nu_vert_plate_nat(Ra, Pr) = Ra > 0 ? (0.825 + 0.387 * Ra^(1/6) / (1.0 + (0.492 / Pr)^(9/16))^(8/27))^2 : 0.0

"""
    Nu_horiz_cyl_nat(Ra, Pr)

Churchill–Chu average Nusselt number for natural convection on an isothermal horizontal cylinder
(valid for `Ra ≤ 10¹²`):

```math
\\overline{\\mathrm{Nu}}_D = \\left[ 0.60 + \\frac{0.387\\,\\mathrm{Ra}^{1/6}}{\\left(1 + (0.559/\\mathrm{Pr})^{9/16}\\right)^{8/27}} \\right]^2
```
"""
Nu_horiz_cyl_nat(Ra, Pr) = Ra > 0 ? (0.60 + 0.387 * Ra^(1/6) / (1.0 + (0.559 / Pr)^(9/16))^(8/27))^2 : 0.0

"""
    Nu_cyl_forced(Re, Pr)

Churchill–Bernstein average Nusselt number for forced cross-flow over a circular cylinder
(valid for `Re * Pr > 0.2`):

```math
\\overline{\\mathrm{Nu}}_D = 0.3 + \\frac{0.62\\,\\mathrm{Re}^{1/2}\\,\\mathrm{Pr}^{1/3}}{\\left[1 + (0.4/\\mathrm{Pr})^{2/3}\\right]^{1/4}} \\left[1 + \\left(\\frac{\\mathrm{Re}}{282000}\\right)^{5/8}\\right]^{4/5}
```
"""
Nu_cyl_forced(Re, Pr) =
    0.3 + (0.62 * Re^0.5 * Pr^(1/3) / (1.0 + (0.4 / Pr)^(2/3))^0.25) * (1.0 + (Re / 282000.0)^(5/8))^(4/5)

"""
    Nu_horiz_plate_nat(Ra, Pr, unstable)

Average Nusselt number for natural convection on a horizontal plate with characteristic length `L* = A / P`.

- `unstable = true` (hot surface facing up, or cold surface facing down):
  uses laminar correlation for `Ra ≤ 10⁷` and turbulent correlation for `Ra > 10⁷`.
- `unstable = false` (hot surface facing down, or cold surface facing up):
  uses `0.58 * Ra^0.20` (valid for `10⁶ ≤ Ra < 10¹¹`).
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

Compute natural convection heat transfer coefficient `h` [W/(m²·K)] between a surface at `T_s` [K]
and quiescent air at `(T_inf, P_Pa)`, evaluating air properties at the film temperature
`T_f = (T_s + T_inf) / 2`.

# Arguments
- `mode`: `:vertical` (uses height `Lc`), `:cylinder` (uses diameter `D`), or `:horiz_plate` (uses `A/P` and `hot_top`).
- `hot_top`: for `:horiz_plate`, `true` if the heat-transferring side faces upward (e.g. cabin floor),
  `false` if it faces downward (e.g. cabin ceiling or vehicle belly).

# Returns
Convection coefficient `h` [W/(m²·K)] (floored at `0.15` for numerical stability when `T_s ≈ T_inf`).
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

Compute external convection coefficient `h` [W/(m²·K)] on surface `s` at outer skin temperature `T_e` [K].

Regime selection:
1. `:bulkhead` (sheltered internal/tail-cone bulkhead): vertical natural convection against `cond.T_amb`.
2. High-speed flow (`cond.u_ext > 5.0` m/s): ASHRAE turbulent flat-plate correlation at `cond.X_mid`
   with properties at the Eckert reference temperature `cond.T_star`.
3. Low-speed `:floor` (vehicle belly): downward-facing horizontal-plate natural convection.
4. Low-speed external body (roof, walls, windows): cross-flow cylinder with Richardson number
   `Ri = Gr / Re²` selecting forced (`Ri < 0.1`), natural (`Ri > 10`), or mixed `(Nu_f³ + Nu_n³)^(1/3)`.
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

Compute internal natural convection coefficient `h` [W/(m²·K)] between inner surface `s`
at `T_i` [K] and cabin air at `(T_cab, P_cab)`:
- `:roof`: downward-facing horizontal plate (`hot_top = false`).
- `:floor`: upward-facing horizontal plate (`hot_top = true`).
- walls, windows, bulkheads: vertical plate with height `s.Lc`.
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
