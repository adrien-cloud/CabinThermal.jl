### A Pluto.jl notebook ###
# v0.20.21

using Markdown
using InteractiveUtils

# This Pluto notebook uses @bind for interactivity. When running this notebook outside of Pluto, the following 'mock version' of @bind gives bound variables a default value (instead of an error).
macro bind(def, element)
    #! format: off
    return quote
        local iv = try Base.loaded_modules[Base.PkgId(Base.UUID("6e696c72-6542-2067-7265-42206c756150"), "AbstractPlutoDingetjes")].Bonds.initial_value catch; b -> missing; end
        local el = $(esc(element))
        global $(esc(def)) = Core.applicable(Base.get, el) ? Base.get(el) : iv(el)
        el
    end
    #! format: on
end

# ╔═╡ 33333333-3333-4333-8333-000000000001
begin
    pushfirst!(LOAD_PATH, joinpath(@__DIR__, ".."))
    using CabinThermal
    using Printf
    using PlutoUI
    using HypertextLiteral
    using Plots

    PlutoUI.TableOfContents(title="CabinThermal.jl — Example")
end

# ╔═╡ 33333333-3333-4333-8333-000000000002
@htl("""
<div style="text-align:center; font-family:'Segoe UI', sans-serif; padding: 20px 0;">
    <div style="background:#4ba9df; color:white; padding:28px 36px; border-radius:4px; box-shadow:0 8px 18px rgba(0,0,0,0.12); margin-bottom:14px;">
        <h1 style="margin:0; font-size:2.1em; font-weight:500;">CabinThermal.jl — Interactive Example</h1>
        <h2 style="margin:8px 0 0 0; font-size:1.2em; font-weight:300;">Steady-State Thermal &amp; HVAC Balance of a Parked Passenger Van</h2>
    </div>
</div>
""")

# ╔═╡ 33333333-3333-4333-8333-000000000003
md"""
# 1. Cabin Geometry & Wall Layups

We model a generic passenger van cabin ($L = 3.2\,\text{m}$, $W = 1.9\,\text{m}$, $H = 1.6\,\text{m}$) with insulated steel panels and automotive glazing.
"""

# ╔═╡ 33333333-3333-4333-8333-000000000004
begin
    L_VAN = 3.20   # [m] cabin length
    W_VAN = 1.90   # [m] cabin width
    H_VAN = 1.60   # [m] cabin height
    D_VAN = 1.80   # [m] equivalent external diameter for cross-flow convection

    # Unit conductive thermal resistances [m^2*K/W]
    R_PANEL = 0.001/50.0 + 0.030/0.040 + 0.003/0.20   # 1mm steel + 30mm foam + 3mm trim
    R_GLASS = 0.005/1.0                                # 5mm automotive glass

    A_WIN_SOUTH = 1.20   # [m^2] south-facing side windows
    A_WIN_NORTH = 1.20   # [m^2] north-facing side windows
    A_WIN_FRONT = 1.10   # [m^2] windshield
    Q_ELEC_VAN  = 250.0  # [W] dashboard electronics & fans

    VAN_SURFACES = [
        (name="1. Roof",              kind=:roof,   A=L_VAN*W_VAN,                P=2*(L_VAN+W_VAN), Lc=H_VAN, R=R_PANEL, tilt=0.0,   az=180.0, F_sky=1.0, F_g=0.0, a_s=0.70, eps=0.90),
        (name="2. South Side Panel",  kind=:wall,   A=L_VAN*H_VAN - A_WIN_SOUTH,  P=2*(L_VAN+H_VAN), Lc=H_VAN, R=R_PANEL, tilt=90.0,  az=180.0, F_sky=0.5, F_g=0.5, a_s=0.70, eps=0.90),
        (name="3. North Side Panel",  kind=:wall,   A=L_VAN*H_VAN - A_WIN_NORTH,  P=2*(L_VAN+H_VAN), Lc=H_VAN, R=R_PANEL, tilt=90.0,  az=0.0,   F_sky=0.5, F_g=0.5, a_s=0.70, eps=0.90),
        (name="4. Floor",             kind=:floor,  A=L_VAN*W_VAN,                P=2*(L_VAN+W_VAN), Lc=H_VAN, R=R_PANEL, tilt=180.0, az=180.0, F_sky=0.0, F_g=1.0, a_s=0.0,  eps=0.90),
        (name="5. Windshield",        kind=:window, A=A_WIN_FRONT,                P=4.4,             Lc=0.8,   R=R_GLASS, tilt=60.0,  az=180.0, F_sky=0.7, F_g=0.3, a_s=0.0,  eps=0.90),
        (name="6. South Windows",     kind=:window, A=A_WIN_SOUTH,                P=5.0,             Lc=0.6,   R=R_GLASS, tilt=90.0,  az=180.0, F_sky=0.5, F_g=0.5, a_s=0.0,  eps=0.90),
        (name="7. North Windows",     kind=:window, A=A_WIN_NORTH,                P=5.0,             Lc=0.6,   R=R_GLASS, tilt=90.0,  az=0.0,   F_sky=0.5, F_g=0.5, a_s=0.0,  eps=0.90),
    ]
    A_REAR_BULKHEAD = W_VAN * H_VAN   # [m^2] adiabatic rear partition
end

# ╔═╡ 33333333-3333-4333-8333-000000000005
md"""
# 2. Interactive Operating Condition

Adjust the sliders below to explore how weather and occupancy drive the cabin cooling load:

* **Ambient temperature ($T_a$, °C):** $(@bind T_amb_C Slider(20:1:45; default=35, show_value=true))
* **Direct solar irradiance ($\text{DNI}$, W/m²):** $(@bind dni_val Slider(0:50:1000; default=850, show_value=true))
* **Passengers ($N$):** $(@bind n_pax Slider(1:1:9; default=4, show_value=true))
* **Cabin setpoint ($T_{\text{cab}}$, °C):** $(@bind T_cab_C Slider(18:1:26; default=23, show_value=true))
"""

# ╔═╡ 33333333-3333-4333-8333-000000000006
begin
    T_a   = T_amb_C + T0_K
    x_a   = 0.012                                 # [kg/kg] 12 g/kg ambient humidity
    P_ext = 101325.0                              # [Pa] sea level
    t_dp  = dew_point(T_a, P_ext, x_a) - T0_K
    T_sky = T_sky_martin_berdahl(T_a, t_dp)

    van_cond = (
        name="Parked Van", is_cruise=false, N=n_pax,
        T_amb=T_a, P_ext=P_ext, P_cab=P_ext, x_amb=x_a,
        u_ext=2.0, Ma=0.0, T_T=T_a, T_star=T_a, T_ext_ref=T_a,
        T_sky=T_sky, T_g=(T_amb_C + 15.0) + T0_K,
        DNI=Float64(dni_val), G_diff=dni_val > 0 ? 110.0 : 0.0,
        sun_el=65.0, sun_az=180.0, rho_g=0.25,
        T_cab=T_cab_C + T0_K, T_sup_min=10.0 + T0_K, T_sup_max=40.0 + T0_K,
        T_bleed=180.0 + T0_K, T_pack=4.0 + T0_K,
        X_mid=1.6, D_ext=D_VAN, eps_int=0.85,
    )
end

# ╔═╡ 33333333-3333-4333-8333-000000000007
md"""
# 3. Four-Step Cabin Balance (`CabinThermal.jl`)
"""

# ╔═╡ 33333333-3333-4333-8333-000000000008
begin
    env  = solve_envelope(VAN_SURFACES, A_REAR_BULKHEAD, van_cond)
    occ  = human_heat_release(van_cond.N, van_cond.T_cab - T0_K, env.t_o)
    mev  = m_evap_water(occ.P_lat, van_cond.T_cab)
    vent = solve_ventilation(van_cond, env.Q_walls, Q_ELEC_VAN, occ, mev)
    ecs  = solve_ecs_loads(van_cond, vent)
end

# ╔═╡ 33333333-3333-4333-8333-000000000009
md"""
# 4. Results

| Metric | Value |
| :--- | :---: |
| **Envelope heat gain** $Q_{\text{walls}}$ | $(@sprintf("%+.1f W", env.Q_walls)) |
| **Mean radiant / Operative temp** $T_r$ / $t_o$ | $(@sprintf("%.1f °C / %.1f °C", env.T_r, env.t_o)) |
| **Occupants sensible / latent** ($N = $(van_cond.N)$) | $(@sprintf("+%.1f W / +%.1f W", occ.P_sens, occ.P_lat)) |
| **Net sensible load** $Q_{\text{sens,net}}$ | $(@sprintf("%+.1f W", vent.Q_sens_net)) |
| **Supply air** $T_{\text{sup}}$ / $\dot{m}_{\text{sup}}$ | $(@sprintf("%.1f °C / %.3f kg/s", vent.T_sup, vent.m_sup)) |
| **Recirculation** | $(@sprintf("%.1f%%", 100 * vent.m_rec / vent.m_sup)) |
| **Cabin RH** $\phi_{\text{cab}}$ | $(@sprintf("%.1f%%", vent.phi_cab)) |
| **Total HVAC coil load** $Q_{\text{coil}}$ | $(@sprintf("%+.2f kW", ecs.Q_coil_tot)) |
"""

# ╔═╡ 33333333-3333-4333-8333-000000000010
let
    names = [s.name for s in env.surfs]
    q_w   = [s.Q_in for s in env.surfs]
    bar(names, q_w, xrotation=20, legend=false, color=:coral,
        ylabel="Heat Gain into Cabin [W]", title="Surface-by-Surface Heat Transfer",
        size=(820, 360))
end

# ╔═╡ 33333333-3333-4333-8333-000000000011
let
    header = "| Surface | Area [m²] | Tₑ [°C] | Tᵢ [°C] | hₑ | hᵢ,eff | U | Qᵢₙ [W] |\n| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: |\n"
    rows = join([
        @sprintf("| %s | %.2f | %.1f | %.1f | %.2f | %.2f | %.3f | %+.1f |",
                 s.name, s.A, s.Te, s.Ti, s.he, s.hi_eff, s.U, s.Q_in)
        for s in env.surfs
    ], "\n")
    Markdown.parse(header * rows)
end

# ╔═╡ Cell order:
# ╟─33333333-3333-4333-8333-000000000002
# ╟─33333333-3333-4333-8333-000000000001
# ╟─33333333-3333-4333-8333-000000000003
# ╠═33333333-3333-4333-8333-000000000004
# ╟─33333333-3333-4333-8333-000000000005
# ╠═33333333-3333-4333-8333-000000000006
# ╟─33333333-3333-4333-8333-000000000007
# ╠═33333333-3333-4333-8333-000000000008
# ╟─33333333-3333-4333-8333-000000000009
# ╟─33333333-3333-4333-8333-000000000010
# ╟─33333333-3333-4333-8333-000000000011
