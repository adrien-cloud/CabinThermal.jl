# Psychrometrics, ISA atmosphere & lightweight numerical helpers

const SIGMA   = 5.670374419e-8   # [W/(m^2*K^4)] Stefan-Boltzmann constant
const G_ACCEL = 9.80665          # [m/s^2] standard gravity
const GAMMA   = 1.4              # [-] specific heat ratio of dry air
const T0_K    = 273.15           # [K] 0 degC offset

"""
    bisect(f, a, b; n=60)

Find a root of `f(x) = 0` on the bracketing interval `[a, b]` using `n` bisection steps.
"""
function bisect(f, a, b; n=60)
    fa = f(a)
    for _ in 1:n
        m  = 0.5 * (a + b)
        fm = f(m)
        if fa * fm <= 0.0
            b = m
        else
            a, fa = m, fm
        end
    end
    return 0.5 * (a + b)
end

"""
    fixed_point(f, x0; tol=1e-7, maxiter=50)

Iterate `x = f(x)` from initial guess `x0` until `maximum(abs.(x_new .- x)) < tol`
or `maxiter` iterations are reached. Supports both scalars and tuples.
"""
function fixed_point(f, x0; tol=1e-7, maxiter=50)
    x = x0
    for _ in 1:maxiter
        x_new = f(x)
        maximum(abs.(x_new .- x)) < tol && return x_new
        x = x_new
    end
    return x
end

"""
    air_props(T_K, P_Pa)

Return a `NamedTuple` `(rho, cp, nu, k, Pr, beta)` of dry-air transport properties
at temperature `T_K` [K] and pressure `P_Pa` [Pa] via `CoolProp`.
"""
function air_props(T_K, P_Pa)
    rho = PropsSI("D", "T", T_K, "P", P_Pa, "Air")
    cp  = PropsSI("C", "T", T_K, "P", P_Pa, "Air")
    mu  = PropsSI("V", "T", T_K, "P", P_Pa, "Air")
    k   = PropsSI("L", "T", T_K, "P", P_Pa, "Air")
    Pr  = PropsSI("PRANDTL", "T", T_K, "P", P_Pa, "Air")
    return (rho=rho, cp=cp, nu=mu/rho, k=k, Pr=Pr, beta=1.0/T_K)
end

"""
    h_moist(T_K, P_Pa, x)

Specific enthalpy of moist air [J/kg dry air] at temperature `T_K` [K], pressure `P_Pa` [Pa],
and humidity ratio `x` [kg water / kg dry air].
"""
h_moist(T_K, P_Pa, x) = HAPropsSI("H", "T", T_K, "P", P_Pa, "W", x)

"""
    W_sat(T_K, P_Pa)

Saturation humidity ratio [kg water / kg dry air] at `T_K` [K] and `P_Pa` [Pa].
"""
W_sat(T_K, P_Pa) = HAPropsSI("W", "T", T_K, "P", P_Pa, "R", 1.0)

"""
    v_dry_air(T_K, P_Pa, x)

Specific volume of moist air per unit mass of dry air [m³/kg dry air].
"""
v_dry_air(T_K, P_Pa, x) = HAPropsSI("Vda", "T", T_K, "P", P_Pa, "W", x)

"""
    rel_hum(T_K, P_Pa, x)

Relative humidity in `[0, 1]` at `T_K` [K], `P_Pa` [Pa], and humidity ratio `x` [kg/kg].
"""
rel_hum(T_K, P_Pa, x) = clamp(HAPropsSI("R", "T", T_K, "P", P_Pa, "W", min(x, W_sat(T_K, P_Pa))), 0.0, 1.0)

"""
    dew_point(T_K, P_Pa, x)

Dew point temperature [K] of moist air at `T_K` [K], `P_Pa` [Pa], and humidity ratio `x` [kg/kg].
"""
dew_point(T_K, P_Pa, x) = HAPropsSI("D", "T", T_K, "P", P_Pa, "W", x)

"""
    r_vap_water(T_K)

Latent heat of vaporization of water [J/kg] at temperature `T_K` [K].
"""
r_vap_water(T_K) = PropsSI("H", "T", T_K, "Q", 1, "Water") - PropsSI("H", "T", T_K, "Q", 0, "Water")

"""
    mix_streams(m1, x1, h1, m2, x2, h2)

Adiabatic mixing of two moist-air streams with dry-air mass flows `m1, m2` [kg/s],
humidity ratios `x1, x2` [kg/kg], and enthalpies `h1, h2` [J/kg].
Returns `(m, x, h)`.
"""
function mix_streams(m1, x1, h1, m2, x2, h2)
    m3 = m1 + m2
    return (m=m3, x=(m1*x1 + m2*x2)/m3, h=(m1*h1 + m2*h2)/m3)
end

"""
    isa_pressure(z_m)

International Standard Atmosphere (ISA) static pressure [Pa] at geometric altitude `z_m` [m]
(troposphere up to 11 km, isothermal lower stratosphere above).
"""
function isa_pressure(z_m)
    if z_m <= 11000.0
        return 101325.0 * (1.0 - 0.0065 * z_m / 288.15)^5.255877
    else
        P11 = 101325.0 * (216.65 / 288.15)^5.255877
        return P11 * exp(-G_ACCEL * (z_m - 11000.0) / (287.058 * 216.65))
    end
end
