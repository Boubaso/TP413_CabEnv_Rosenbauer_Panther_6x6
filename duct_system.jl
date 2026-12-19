using Printf

const T_sup = 10.0 + 273.15
const p_atm = 101325.0
const ρ = p_atm / (287.055 * T_sup)
const μ = 1.716e-5 * (T_sup / 273.15)^1.5 * (273.15 + 110.4) / (T_sup + 110.4)
const ν = μ / ρ

const Q_tot = 13.8 / 60

const ε = 0.046e-3
const v_trunk  = 5.0
const v_branch = 4.0
const D_STANDARD = [50, 63, 75, 80, 90, 100, 110, 125, 140, 160, 180, 200, 250] ./ 1000

const C = Dict(
    "entry"  => 0.5,
    "elbow"  => 0.22,
    "bend30" => 0.10,
    "tee"    => 0.6,
    "grille" => 0.2,
    "exit"   => 1.0,
)

const AHU = [("fresh/recirc intake + mixing box", 15.0),
             ("cabin air filter (half loaded)",   80.0),
             ("evaporator (wet coil)",            90.0),
             ("heater core",                      30.0),
             ("housing, blend and mode doors",    20.0)]
const η_fan = 0.40

const share = Dict("defrost" => 0.10, "face" => 0.20, "rear" => 0.20)

velocity(Q, D) = 4Q / (π * D^2)
p_dyn(Q, D)    = ρ * velocity(Q, D)^2 / 2
Reynolds(Q, D) = velocity(Q, D) * D / ν
friction_factor(Re, D) = 0.25 / log10(ε / (3.7D) + 5.74 / Re^0.9)^2
D_equivalent(w, h) = 1.3 * (w * h)^0.625 / (w + h)^0.25

choose_D(Q, v_max) = first(d for d in D_STANDARD if velocity(Q, d) <= v_max)

struct Section
    name::String
    Q::Float64
    L::Float64
    fittings::Vector{String}
    v_max::Float64
end

function solve(s::Section)
    D  = choose_D(s.Q, s.v_max)
    Re = Reynolds(s.Q, D)
    f  = friction_factor(Re, D)
    Cs = sum(C[k] for k in s.fittings)
    dp_fric  = f * s.L / D * p_dyn(s.Q, D)
    dp_local = Cs * p_dyn(s.Q, D)
    return (; s.name, s.Q, s.L, D, v = velocity(s.Q, D), Re, f, Cs, dp_fric, dp_local,
              dp = dp_fric + dp_local)
end

sections = [
    Section("D  defrost trunk",          2share["defrost"] * Q_tot, 0.4,           ["entry"],                     v_trunk),
    Section("DL defrost branch (each)",   share["defrost"] * Q_tot, 0.6,           ["tee", "elbow", "grille", "exit"], v_branch),
    Section("F  dash trunk",             2share["face"]    * Q_tot, 0.3,           ["entry"],                     v_trunk),
    Section("FL dash branch (each)",      share["face"]    * Q_tot, 0.9,           ["tee", "elbow", "grille", "exit"], v_branch),
    Section("R  rear trunk (to roof, along roof)", 2share["rear"] * Q_tot, 0.8 + 1.0 + 1.4, ["entry", "elbow", "bend30"], v_trunk),
    Section("RL rear branch (each)",      share["rear"]    * Q_tot, 1.0,           ["tee", "elbow", "grille", "exit"], v_branch),
]
r = Dict(s.name[1:2] => solve(s) for s in sections)

println("Air at 10 °C: ρ = ", round(ρ, digits = 4), " kg/m³, ν = ", round(ν, sigdigits = 4), " m²/s")
println("Design flow: ", round(Q_tot, digits = 4), " m³/s = ", round(60Q_tot, digits = 1), " m³/min\n")
@printf("%-38s %7s %6s %6s %6s %7s %7s %5s %8s %8s %8s\n",
        "section", "Q[l/s]", "L[m]", "D[mm]", "v[m/s]", "Re", "f", "ΣC", "Δp_f[Pa]", "Δp_C[Pa]", "Δp[Pa]")
for s in sections
    x = solve(s)
    @printf("%-38s %7.1f %6.2f %6.0f %6.2f %7.0f %7.4f %5.2f %8.2f %8.2f %8.2f\n",
            x.name, 1000x.Q, x.L, 1000x.D, x.v, x.Re, x.f, x.Cs, x.dp_fric, x.dp_local, x.dp)
end

paths = [("defrost outlets", r["D "].dp + r["DL"].dp, r["D "]),
         ("dash outlets",    r["F "].dp + r["FL"].dp, r["F "]),
         ("rear outlets",    r["R "].dp + r["RL"].dp, r["R "])]
dp_crit = maximum(p[2] for p in paths)
println("\nPressure drop distribution box -> outlet:")
for (name, dp, trunk) in paths
    extra = dp_crit - dp
    C_damper = extra / p_dyn(trunk.Q, trunk.D)
    @printf("  %-16s %6.1f Pa   balancing damper: +%5.1f Pa (C = %.2f in the trunk)\n",
            name, dp, extra, C_damper)
end

dp_AHU = sum(last.(AHU))
dp_fan = dp_crit + dp_AHU
P_air  = Q_tot * dp_fan
P_el   = P_air / η_fan
println("\nAir-handling unit:")
for (name, dp) in AHU
    @printf("  %-34s %5.0f Pa\n", name, dp)
end
@printf("\nFan total pressure rise: %.0f Pa (ducts %.0f Pa + AHU %.0f Pa)\n", dp_fan, dp_crit, dp_AHU)
@printf("Air power %.0f W, electrical power at η = %.2f: %.0f W\n", P_air, η_fan, P_el)

Q_heat = 3.8 / 60
@printf("\nHeating case (%.1f m³/min, fan at low speed): ducts ~ %.1f Pa (Δp ~ Q²)\n",
        60Q_heat, dp_crit * (Q_heat / Q_tot)^2)

@printf("Rectangular 220 x 100 mm has D_e = %.0f mm (same pressure drop as round 160 mm)\n",
        1000D_equivalent(0.22, 0.10))
