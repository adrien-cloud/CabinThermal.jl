# Psychrometrics, ISA atmosphere & lightweight numerical helpers

"Stefan–Boltzmann constant `σ = 5.670374419e-8` [W/(m²·K⁴)]."
const SIGMA   = 5.670374419e-8

"Standard gravitational acceleration `g = 9.80665` [m/s²]."
const G_ACCEL = 9.80665

"Specific heat ratio of dry air `γ = c_p / c_v = 1.4` [-]."
const GAMMA   = 1.4

"Celsius-to-Kelvin offset `273.15` [K] (`T_K = t_C + T0_K`)."
const T0_K    = 273.15

"""
    bisect(f, a, b; n=60)

Find a root of the scalar equation `f(x) = 0` on the bracketing interval `[a, b]`
using `n` iterations of the bisection method (requires `f(a)` and `f(b)` to have opposite signs).

# Arguments
- `f`: univariate function `x -> Float64`.
- `a`, `b`: lower and upper bracket bounds.
- `n=60`: number of halving iterations (precision ≈ `|b - a| / 2^n`).

# Example
```julia
bisect(x -> x^2 - 2.0, 0.0, 2.0)  # ≈ 1.41421356237
```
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

Solve the fixed-point equation `x = f(x)` starting from initial guess `x0` until
`maximum(abs.(x_new .- x)) < tol` or `maxiter` iterations are reached.
Works seamlessly for both scalar values and tuples of numbers.

# Arguments
- `f`: update map `x -> x_new`.
- `x0`: initial guess (`Real` or `Tuple`).
- `tol=1e-7`: absolute convergence tolerance.
- `maxiter=50`: maximum number of iterations.

# Example
```julia
fixed_point(cos, 0.5)  # ≈ 0.73908513
```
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

Query dry-air thermophysical and transport properties at temperature `T_K` [K]
and static pressure `P_Pa` [Pa] via `CoolProp.PropsSI`.

# Returns
A `NamedTuple` with fields:
- `rho`: density [kg/m³]
- `cp`: isobaric specific heat capacity [J/(kg·K)]
- `nu`: kinematic viscosity `μ / ρ` [m²/s]
- `k`: thermal conductivity [W/(m·K)]
- `Pr`: Prandtl number [-]
- `beta`: ideal-gas thermal expansion coefficient `1 / T_K` [1/K]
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

Compute specific enthalpy of moist air [J/kg dry air] via `CoolProp.HAPropsSI`.

# Arguments
- `T_K`: dry-bulb temperature [K]
- `P_Pa`: total pressure [Pa]
- `x`: humidity ratio [kg water / kg dry air]
"""
h_moist(T_K, P_Pa, x) = HAPropsSI("H", "T", T_K, "P", P_Pa, "W", x)

"""
    W_sat(T_K, P_Pa)

Compute saturation humidity ratio [kg water / kg dry air] at dry-bulb temperature `T_K` [K]
and total pressure `P_Pa` [Pa] (relative humidity = 100%).
"""
W_sat(T_K, P_Pa) = HAPropsSI("W", "T", T_K, "P", P_Pa, "R", 1.0)

"""
    v_dry_air(T_K, P_Pa, x)

Compute specific volume of moist air per kilogram of dry air [m³/kg dry air]
at `(T_K, P_Pa, x)`. Used to convert volumetric airflow `V̇` [m³/s] to dry-air mass flow `ṁ_da = V̇ / v_da`.
"""
v_dry_air(T_K, P_Pa, x) = HAPropsSI("Vda", "T", T_K, "P", P_Pa, "W", x)

"""
    rel_hum(T_K, P_Pa, x)

Compute relative humidity `φ ∈ [0, 1]` at `(T_K, P_Pa, x)`, clamping `x` at saturation
to avoid out-of-range errors in `CoolProp`.
"""
rel_hum(T_K, P_Pa, x) = clamp(HAPropsSI("R", "T", T_K, "P", P_Pa, "W", min(x, W_sat(T_K, P_Pa))), 0.0, 1.0)

"""
    dew_point(T_K, P_Pa, x)

Compute the dew-point temperature [K] of moist air at `(T_K, P_Pa, x)`.
"""
dew_point(T_K, P_Pa, x) = HAPropsSI("D", "T", T_K, "P", P_Pa, "W", x)

"""
    r_vap_water(T_K)

Compute the latent heat of vaporization of pure water `h_g(T) - h_f(T)` [J/kg]
at temperature `T_K` [K] via `CoolProp.PropsSI`.
"""
r_vap_water(T_K) = PropsSI("H", "T", T_K, "Q", 1, "Water") - PropsSI("H", "T", T_K, "Q", 0, "Water")

"""
    mix_streams(m1, x1, h1, m2, x2, h2)

Adiabatic mixing of two moist-air streams conserving dry air, water vapor, and enthalpy:

```math
\\dot{m}_3 = \\dot{m}_1 + \\dot{m}_2, \\quad
x_3 = \\frac{\\dot{m}_1 x_1 + \\dot{m}_2 x_2}{\\dot{m}_3}, \\quad
h_3 = \\frac{\\dot{m}_1 h_1 + \\dot{m}_2 h_2}{\\dot{m}_3}
```

# Returns
`(m, x, h)` for the mixed stream.
"""
function mix_streams(m1, x1, h1, m2, x2, h2)
    m3 = m1 + m2
    return (m=m3, x=(m1*x1 + m2*x2)/m3, h=(m1*h1 + m2*h2)/m3)
end

"""
    isa_pressure(z_m)

Compute International Standard Atmosphere (ISA) static pressure [Pa] at geometric altitude `z_m` [m].

- Troposphere (`z_m <= 11_000 m`): polytropic lapse rate `-6.5 K/km` from sea-level `(101_325 Pa, 288.15 K)`.
- Lower stratosphere (`z_m > 11_000 m`): isothermal layer at `216.65 K`.
"""
function isa_pressure(z_m)
    if z_m <= 11000.0
        return 101325.0 * (1.0 - 0.0065 * z_m / 288.15)^5.255877
    else
        P11 = 101325.0 * (216.65 / 288.15)^5.255877
        return P11 * exp(-G_ACCEL * (z_m - 11000.0) / (287.058 * 216.65))
    end
end
