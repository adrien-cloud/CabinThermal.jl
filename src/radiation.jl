# Solar irradiance, angular glazing SHGC & clear-sky long-wave radiation

"""
    shgc_beam(cos_th; ang=(0, 40, 50, 60, 70, 80, 90), val=(0.86, 0.84, 0.82, 0.78, 0.67, 0.42, 0.0))

Piecewise-linear interpolation of the direct-beam Solar Heat Gain Coefficient (SHGC)
as a function of incidence angle `θ = acosd(cos_th)`.

# Arguments
- `cos_th`: cosine of solar incidence angle (`≤ 0` returns `0.0`).
- `ang`: incidence angle breakpoints [deg].
- `val`: SHGC values at `ang` (default corresponds to clear double-pane PMMA/glass).
"""
function shgc_beam(cos_th; ang=(0.0, 40.0, 50.0, 60.0, 70.0, 80.0, 90.0),
                           val=(0.86, 0.84, 0.82, 0.78, 0.67, 0.42, 0.00))
    cos_th <= 0.0 && return 0.0
    th = rad2deg(acos(clamp(cos_th, 0.0, 1.0)))
    for i in 1:(length(ang) - 1)
        if th <= ang[i+1]
            return val[i] + (val[i+1] - val[i]) * (th - ang[i]) / (ang[i+1] - ang[i])
        end
    end
    return 0.0
end

"""
    solar_gains(s, cond)

Compute total incident shortwave solar irradiance on tilted surface `s` under condition `cond`:

```math
\\cos\\theta = \\max\\bigl(0,\\; \\sin a\\cos\\beta + \\cos a\\sin\\beta\\cos(\\gamma_s - \\gamma_p)\\bigr)
```
```math
G_{\\text{beam}} = \\mathrm{DNI}\\,\\cos\\theta, \\quad
G_{\\text{diff}} = G_d\\frac{1 + \\cos\\beta}{2} + \\rho_g\\,(\\mathrm{DNI}\\sin a + G_d)\\frac{1 - \\cos\\beta}{2}
```

# Returns
`(G_tot, G_beam, G_diff, shgc_b)` with irradiances in [W/m²].
"""
function solar_gains(s, cond)
    cond.DNI == 0.0 && return (G_tot=0.0, G_beam=0.0, G_diff=0.0, shgc_b=0.0)
    a, beta = deg2rad(cond.sun_el), deg2rad(s.tilt)
    cos_th  = max(0.0, sin(a)*cos(beta) + cos(a)*sin(beta)*cos(deg2rad(cond.sun_az - s.az)))
    G_beam  = cond.DNI * cos_th
    G_d     = cond.G_diff * (1.0 + cos(beta)) / 2.0 +
              cond.rho_g * (cond.DNI * sin(a) + cond.G_diff) * (1.0 - cos(beta)) / 2.0
    return (G_tot=G_beam + G_d, G_beam=G_beam, G_diff=G_d, shgc_b=shgc_beam(cos_th))
end

"""
    T_sky_martin_berdahl(T_a_K, t_dp_C)

Compute effective clear-sky radiative temperature [K] at sea level using the
Martin–Berdahl sky emissivity correlation:

```math
\\varepsilon_{\\text{sky}} = 0.711 + 0.56\\left(\\frac{t_{\\text{dp}}}{100}\\right) + 0.73\\left(\\frac{t_{\\text{dp}}}{100}\\right)^2,
\\qquad T_{\\text{sky}} = T_a\\,\\varepsilon_{\\text{sky}}^{1/4}
```

# Arguments
- `T_a_K`: ambient dry-bulb temperature [K]
- `t_dp_C`: ambient dew-point temperature [°C]
"""
function T_sky_martin_berdahl(T_a_K, t_dp_C)
    eps_sky = 0.711 + 0.56 * (t_dp_C / 100.0) + 0.73 * (t_dp_C / 100.0)^2
    return T_a_K * eps_sky^0.25
end
