# Physics, Sign Conventions & Units

This page summarizes the sign conventions, unit rules, and physical equations implemented in `CabinThermal.jl`.

---

## Sign Conventions & Units Cheat Sheet

> **Most common student pitfalls:**
> 1. **Kelvin vs. Celsius:** All `CoolProp` functions, radiation ($T^4$), and `cond` fields use **Kelvin** (`t_C + T0_K`). Only `human_heat_release(N, t_cab_C, t_o_C)` and `T_sky_martin_berdahl(T_a_K, t_dp_C)` take temperatures in **°C** (explicitly suffixed `_C`).
> 2. **Humidity ratio `x`:** Always in **kg water / kg dry air** (e.g. `0.012`, *not* `12` g/kg).
> 3. **Pressure `P`:** Always in **Pascals [Pa]** (e.g. `101325.0`, *not* kPa or bar).

| Quantity | Positive (`> 0`) | Negative (`< 0`) | Units |
| :--- | :--- | :--- | :--- |
| `Q_in`, `Q_walls` | Heat **entering** the cabin | Heat **leaving** the cabin | W |
| `Q_sens_net` | Net cabin **heat gain** (cooling needed) | Net cabin **heat loss** (heating needed) | W |
| `Q_coil_tot`, `Q_pack` | **Heating** delivered to supply air | **Cooling** removed from supply air | kW |
| `Q_aux` | Auxiliary **heating** required | Always `≥ 0` | kW |

---

## 1. Psychrometrics & ISA Atmosphere

All dry-air (`rho`, `cp`, `nu`, `k`, `Pr`) and moist-air (`h`, `W_sat`, `v_da`, `RH`, `T_dp`) properties are computed via `CoolProp` (`PropsSI` / `HAPropsSI`).

**Adiabatic stream mixing** (`mix_streams`):
```math
\dot{m}_3 = \dot{m}_1 + \dot{m}_2, \qquad
x_3 = \frac{\dot{m}_1 x_1 + \dot{m}_2 x_2}{\dot{m}_3}, \qquad
h_3 = \frac{\dot{m}_1 h_1 + \dot{m}_2 h_2}{\dot{m}_3}
```

**ISA static pressure** (`isa_pressure`):
- Troposphere ($z \le 11\,000\,\text{m}$): $P(z) = 101\,325 \left(1 - \frac{0.0065\,z}{288.15}\right)^{5.255877}$
- Lower stratosphere ($z > 11\,000\,\text{m}$): $P(z) = P_{11}\exp\!\left(-\frac{g(z - 11\,000)}{287.058 \times 216.65}\right)$

---

## 2. Convection Correlations

Air properties are evaluated at the film temperature $T_f = \frac{1}{2}(T_s + T_\infty)$ (or Eckert's $T^*$ for high-speed compressible flow).

| Geometry / Regime | Function | Validity |
| :--- | :--- | :--- |
| Vertical plate (natural, Churchill–Chu) | `Nu_vert_plate_nat(Ra, Pr)` | $10^{-1} \le \mathrm{Ra} \le 10^{12}$ |
| Horizontal cylinder (natural, Churchill–Chu) | `Nu_horiz_cyl_nat(Ra, Pr)` | $\mathrm{Ra} \le 10^{12}$ |
| Horizontal plate, unstable (hot up / cold down) | `Nu_horiz_plate_nat(Ra, Pr, true)` | $1 < \mathrm{Ra} < 10^7$ (lam), $\mathrm{Ra} \ge 10^7$ (turb), $L^* = A/P$ |
| Horizontal plate, stable (hot down / cold up) | `Nu_horiz_plate_nat(Ra, Pr, false)` | $10^6 \le \mathrm{Ra} < 10^{11}$ |
| Cylinder in cross-flow (Churchill–Bernstein) | `Nu_cyl_forced(Re, Pr)` | $\mathrm{Re}\,\mathrm{Pr} > 0.2$ |
| Mixed convection (parked external body) | `external_conv` | $\mathrm{Ri} = \mathrm{Gr}/\mathrm{Re}^2$: `< 0.1` forced, `0.1–10` mixed $(\mathrm{Nu}_f^3 + \mathrm{Nu}_n^3)^{1/3}$, `> 10` natural |
| High-speed turbulent flat plate (`u_ext > 5 m/s`) | `external_conv` | $10^7 \le \mathrm{Re}_x \le 10^9$ (ASHRAE correlation) |

---

## 3. Solar & Long-Wave Radiation

**Solar incidence on a tilted surface** (`solar_gains`):
```math
\cos\theta = \max\bigl(0,\; \sin a \cos\beta + \cos a \sin\beta \cos(\gamma_s - \gamma_p)\bigr)
```
```math
G_{\text{beam}} = \mathrm{DNI}\cos\theta, \qquad
G_{\text{diff}} = G_d\frac{1 + \cos\beta}{2} + \rho_g(\mathrm{DNI}\sin a + G_d)\frac{1 - \cos\beta}{2}
```

**Martin–Berdahl clear-sky temperature** (`T_sky_martin_berdahl`):
```math
\varepsilon_{\text{sky}} = 0.711 + 0.56\left(\frac{t_{\text{dp}}}{100}\right) + 0.73\left(\frac{t_{\text{dp}}}{100}\right)^2, \qquad
T_{\text{sky}} = T_a\,\varepsilon_{\text{sky}}^{1/4}
```

---

## 4. Surface Energy Balances

**Opaque surface** (`solve_opaque_surface`):
```math
\alpha_s G_{\text{tot}} A + h_e A(T_{\text{ref}} - T_e)
+ \varepsilon\sigma A\bigl[F_{\text{sky}}(T_{\text{sky}}^4 - T_e^4) + F_g(T_g^4 - T_e^4)\bigr]
= \frac{T_e - T_i}{R_{\text{cond}}}
```
where $T_i(T_e)$ satisfies the inner surface balance with $h_{i,\text{eff}} = h_{i,\text{conv}} + 4\varepsilon_{\text{int}}\sigma T_{\text{cab}}^3$.

**Glazing / window surface** (`solve_window_surface`):
```math
U_w = \left(\frac{1}{h_e} + R_w'' + \frac{1}{h_{i,\text{eff}}}\right)^{-1}, \qquad
\dot{Q}_{\text{in}} = U_w A(T_{\text{ref}} - T_{\text{cab}}) + A(\mathrm{SHGC}_b G_{\text{beam}} + \mathrm{SHGC}_d G_{\text{diff}})
```

**Mean radiant & operative temperatures** (`solve_envelope`):
```math
T_r = \frac{\sum_j A_j T_{i,j} + A_{\text{adiabatic}} T_{\text{cab}}}{\sum_j A_j + A_{\text{adiabatic}}}, \qquad
t_o = \frac{T_{\text{cab}} + T_r}{2}
```

---

## 5. Occupants, Ventilation & ECS

**Fanger steady-state human heat release** (`human_heat_release`):
```math
t_{\text{sk}} = 35.7 - 0.0275\,M, \qquad
q_{\text{sk}} = \frac{t_{\text{sk}} - t_o}{0.155\,I_{\text{cl}} + \frac{1}{f_{\text{cl}} h_{\text{comb}}}}, \qquad
q_r = 0.0014\,M(34 - t_{\text{cab}})
```
```math
q_{\text{sens}} = q_{\text{sk}} + q_r, \qquad
q_{\text{lat}} = M - q_{\text{sens}}, \qquad
\dot{m}_{\text{evap}} = \frac{N A_D q_{\text{lat}}}{r_{\text{vap}}(T_{\text{cab}})}
```

**Compressible flight & bleed air** (`stagnation_temp`, `eckert_ref_temp`, `adiabatic_wall_temp`, `bleed_temp`):
```math
T_T = T_a\left(1 + \frac{\gamma - 1}{2}\mathrm{Ma}^2\right), \quad
T^* = \frac{T_a + T_T}{2} + 0.22(T_T - T_a), \quad
T_{\text{aw}} = T_a + \mathrm{Pr}(T^*)^{1/3}(T_T - T_a), \quad
T_{\text{bleed}} = T_T\,\pi_c^{(\gamma-1)/\gamma}
```
