#=
panther_6x6_refined.jl
======================
TP413 project - Rosenbauer Panther 6x6, REFINED cab geometry.

Same physics, wall constructions, occupants and design cases as `panther_6x6.jl`.
Only the geometry differs: it was measured on a side-view drawing of the Panther 6x6
(G. Cotte), scaled with the overall length of the base specification (11 836 mm,
10.96 mm per pixel; the overall height of 3 606 mm gives the same scale within 1 %).
Expected accuracy of the measured lengths: about 5-10 %.

Differences with the simple prism of panther_6x6.jl:
  - the windshield leans back 27 deg; below it an opaque lower front panel leans the
    other way (44 deg from vertical, facing down)
  - "full glass side walls": a corner window in front of the door, a large door window
    and a rear side window per side
  - sand-coloured paint (solar absorptance 0.50) and a black lower front panel (0.90)
  - the front wheel arch cuts out the lower rear corner of the cab (0.74 m high)
  - the roof rises towards the rear in two planes (26.6 deg, then 6.5 deg), so the cab
    is higher at the back
The drawing is a side view only: the width (3.0 m) and the roof window (0.95 m2) are
kept from the simple model.

Run:  julia --project=. panther_6x6_refined.jl
=#

include("cabin_model.jl")

# ==========================================================================================
# 1. THE CABIN: geometry (measured on the side-view drawing)
# ==========================================================================================

W_cab = 3.0     # width [m] (not visible on a side view: kept from the simple model)

# front of the cab, two planes over the full width
L_ws_upper    = 1.31    # windshield, length along the glass [m]
rake_ws_upper = 27.0    # [°] from the vertical, leaning back (faces up and forward)
L_ws_lower    = 0.87    # opaque lower front panel (lights, grille) [m]
rake_ws_lower = 44.0    # [°] from the vertical, leaning forward (faces down and forward)

L_floor = 0.876         # floor length [m], from the lower front panel to the front wheel arch

# front wheel arch: cuts out the lower rear corner of the cab (crew area sits above it)
H_arch_front  = 0.296   # vertical front face of the arch, facing the wheel [m]
# sloped part of the arch, two straight planes (faces down and backwards)
L_arch_slope1 = 0.311   # lower, steeper plane, length along the slope [m]
tilt_arch1    = 129.3   # [°] rises 50.7 deg towards the rear
L_arch_slope2 = 0.358   # upper, flatter plane, length along the slope [m]
tilt_arch2    = 145.8   # [°] rises 34.2 deg towards the rear
L_arch_top    = 0.951   # flat top of the arch = raised floor under the rear crew area [m]
H_arch        = 0.738   # height of the arch top above the floor [m]
L_roof_front    = 0.99  # front roof plane, length along its slope [m]
tilt_roof_front = 26.6  # [°] rises towards the rear
L_roof_rear     = 1.454 # rear roof plane (carries the roof window) [m]
tilt_roof_rear  = 6.5   # [°]
H_cab   = 2.40          # height of the cab at the rear, floor to roof [m]
H_rear  = H_cab - H_arch # rear wall, from the top of the wheel arch to the roof [m]

A_side_face   = 4.69    # side profile of the cab [m²] (traced outline, wheel arch cut out)
A_side_corner = 0.34    # corner window in front of the door, per side [m²]; photos of the
                        # vehicle show it runs up to just below the roof edge
                        # (the rest of the side profile in front of the door, 0.20 m²,
                        #  is window frame and pillar: counted as opaque side wall)
A_side_door   = 1.89    # door window per side [m²] (stops in front of the wheel arch)
A_side_rear   = 0.94    # rear side window per side [m²]
A_roof_window = 0.95    # [m²] (not visible on a side view: kept from the simple model)

# the windshield is glass over its full width and length: no frames are deducted
A_ws_upper = L_ws_upper * W_cab
A_ws_lower = L_ws_lower * W_cab
A_side_opaque = A_side_face - A_side_corner - A_side_door - A_side_rear
V_cab = A_side_face * W_cab                 # volume of the prism [m³]
L_side = A_side_face / H_cab                # rectangle with the same height and area [m]
@assert A_side_opaque > 0 "more glass than side wall: check the geometry"

heading = 180.0         # compass direction the nose points to (180° = south = towards the sun at noon)

# ==========================================================================================
# 2. THE CABIN: wall constructions
# ==========================================================================================

# Paint as on the Belgian Defence vehicles (photos): sand-coloured body, black front.
# Typical textbook values, not measured on the vehicle.
paint_α = 0.50      # solar absorptance of the sand-coloured paint (red/yellow would be ~0.65)
black_α = 0.90      # solar absorptance of the black lower front panel
paint_ε = 0.90      # infrared emissivity of paint                             
glass_ε = 0.84      # infrared emissivity of uncoated glass

cab_wall = Wall(name = "aluminium + insulation + lining",
                layers = [Layer("aluminium sheet",   0.003, 160.0),
                          Layer("insulation foam",   0.025, 0.040),
                          Layer("interior lining",   0.003, 0.20)],
                α_sol = paint_α, ε_ir = paint_ε)

# same build-up, black finish: lower front panel under the windshield
cab_wall_black = Wall(name = "aluminium + insulation + lining, black",
                      layers = [Layer("aluminium sheet",   0.003, 160.0),
                                Layer("insulation foam",   0.025, 0.040),
                                Layer("interior lining",   0.003, 0.20)],
                      α_sol = black_α, ε_ir = paint_ε)

cab_floor = Wall(name = "aluminium + insulation + rubber mat",
                 layers = [Layer("aluminium sheet",  0.004, 160.0),
                           Layer("insulation foam",  0.025, 0.040),
                           Layer("rubber floor mat", 0.005, 0.16)],
                 α_sol = paint_α, ε_ir = paint_ε)

# Glass: sunlight is partly transmitted (τ), partly absorbed (α), the rest is reflected.
windshield_glass = Wall(name = "laminated glass + solar film",
                        layers = [Layer("glass", 0.004, 1.0), Layer("PVB foil", 0.00076, 0.20),
                                  Layer("glass", 0.004, 1.0)],
                        τ_sol = 0.35,          
                        α_sol = 0.40,          # (so 25 % is reflected)
                        ε_ir = glass_ε)

tinted_glass = Wall(name = "tinted tempered glass",
                    layers = [Layer("glass", 0.005, 1.0)],
                    τ_sol = 0.50, α_sol = 0.43,   # typical grey-tinted glass
                    ε_ir = glass_ε)

# ==========================================================================================
# 3. THE CABIN: list of heat-transfer surfaces
# ==========================================================================================
# tilt = angle between the outward normal and the vertical (0 = faces up, 90 = vertical,
# 180 = faces down). A pane leaning back by r from the vertical has tilt 90 - r,
# a pane leaning forward (facing down) has tilt 90 + r.
# face = (length in the driving direction, other side). Every INCLINED surface must also get
# L_slope = its length along the slope: natural convection on a sloped plate uses it, and
# by default it would be the second number of `face` (here the width, 3.0 m).

roof_front_face = (L_roof_front, W_cab)
roof_rear_face  = (L_roof_rear, W_cab)
floor_face      = (L_floor, W_cab)
side_face       = (L_side, H_cab)
ws_upper_face   = (L_ws_upper, W_cab)
ws_lower_face   = (L_ws_lower, W_cab)
rear_face       = (H_rear, W_cab)

surfaces = [
    Surface(name = "Roof front",       wall = cab_wall,     A = L_roof_front * W_cab,
            tilt = tilt_roof_front, azimuth = heading, face = roof_front_face, L_slope = L_roof_front),
    Surface(name = "Roof rear",        wall = cab_wall,     A = L_roof_rear * W_cab - A_roof_window,
            tilt = tilt_roof_rear, azimuth = heading, face = roof_rear_face, L_slope = L_roof_rear),
    Surface(name = "Roof window",      wall = tinted_glass, A = A_roof_window,
            tilt = tilt_roof_rear, azimuth = heading, face = roof_rear_face, L_slope = L_roof_rear),
    Surface(name = "Floor",            wall = cab_floor,    A = L_floor * W_cab,
            tilt = 180.0, face = floor_face, sheltered = true),
    # wheel arch: same build-up as the floor; sheltered from sun and sky, air flows through it
    Surface(name = "Wheel arch front", wall = cab_floor,    A = H_arch_front * W_cab,
            tilt = 90.0, azimuth = heading + 180, face = (H_arch_front, W_cab),
            L_slope = H_arch_front, sheltered = true),
    Surface(name = "Wheel arch slope 1", wall = cab_floor,  A = L_arch_slope1 * W_cab,
            tilt = tilt_arch1, azimuth = heading + 180, face = (L_arch_slope1, W_cab),
            L_slope = L_arch_slope1, sheltered = true),
    Surface(name = "Wheel arch slope 2", wall = cab_floor,  A = L_arch_slope2 * W_cab,
            tilt = tilt_arch2, azimuth = heading + 180, face = (L_arch_slope2, W_cab),
            L_slope = L_arch_slope2, sheltered = true),
    Surface(name = "Wheel arch top",   wall = cab_floor,    A = L_arch_top * W_cab,
            tilt = 180.0, face = (L_arch_top, W_cab), sheltered = true),
    Surface(name = "Windshield", wall = windshield_glass, A = A_ws_upper,
            tilt = 90.0 - rake_ws_upper, azimuth = heading, face = ws_upper_face,
            L_slope = L_ws_upper),
    Surface(name = "Lower front panel", wall = cab_wall_black, A = A_ws_lower,
            tilt = 90.0 + rake_ws_lower, azimuth = heading, face = ws_lower_face,
            L_slope = L_ws_lower),
    Surface(name = "Left side",        wall = cab_wall,     A = A_side_opaque,
            tilt = 90.0, azimuth = heading - 90, face = side_face),
    Surface(name = "Left corner window", wall = tinted_glass, A = A_side_corner,
            tilt = 90.0, azimuth = heading - 90, face = side_face),
    Surface(name = "Left door window", wall = tinted_glass, A = A_side_door,
            tilt = 90.0, azimuth = heading - 90, face = side_face),
    Surface(name = "Left rear window", wall = tinted_glass, A = A_side_rear,
            tilt = 90.0, azimuth = heading - 90, face = side_face),
    Surface(name = "Right side",       wall = cab_wall,     A = A_side_opaque,
            tilt = 90.0, azimuth = heading + 90, face = side_face),
    Surface(name = "Right corner window", wall = tinted_glass, A = A_side_corner,
            tilt = 90.0, azimuth = heading + 90, face = side_face),
    Surface(name = "Right door window", wall = tinted_glass, A = A_side_door,
            tilt = 90.0, azimuth = heading + 90, face = side_face),
    Surface(name = "Right rear window", wall = tinted_glass, A = A_side_rear,
            tilt = 90.0, azimuth = heading + 90, face = side_face),
    Surface(name = "Rear wall",        wall = cab_wall,     A = W_cab * H_rear,
            tilt = 90.0, azimuth = heading + 180, face = rear_face, L_slope = H_rear,
            sheltered = true, wind = 0.0),
]

# ==========================================================================================
# 4. OCCUPANTS
# ==========================================================================================
#  seating for up to 6 persons -> design with a full cab.
# Metabolic rates from the table of the course notes:

seated_crew_member = Person(M = 60.0)
driver_driving     = Person(M = 185.0)

# ==========================================================================================
# 5. DESIGN CASES                                                          
# ==========================================================================================

v_max = 120 / 3.6      # top speed [km/h] --> [m/s]                                          

# --- COOLING: hottest day of the design range, vehicle on stand-by on the apron in full sun ---
cooling = Case(
    name   = "COOLING CASE - 43.5 degC, full sun, standing still, 6 occupants",
    T_amb  = degC(43.5),            # upper limit of the design temperature range  
    RH_amb = 0.15,                  # hot and dry                                  
    v      = 0.0,                   # standing still, no wind: worst case
    hour   = 12.0,
    DNI    = 1000.0,                # clear day (course notes)
    sun_elevation = 62.6,           # solar noon on 21 June at 50.8° N: 90 - 50.8 + 23.4
    sun_azimuth   = 180.0,          # the sun is in the south at solar noon
    T_ground = degC(43.5 + 15.0),   # sunlit concrete, warmer than the air       
    T_cab  = degC(22.0),            # upper end of the comfort range 20-22 °C
    crew   = fill(seated_crew_member, 6),
    P_equipment = 300.0,            # radios, displays, electronics               
)

# --- HEATING: coldest day of the design range, at night, driving 2/3 speed max ---
heating = Case(
    name   = "HEATING CASE - 0 degC, night, driving at 80 km/h, 6 occupants",
    T_amb  = degC(0.0),             # lower limit of the design temperature range  
    RH_amb = 0.80,                  #                                              
    v      = 2 / 3 * v_max,         # 80 km/h                                     
    hour   = 4.0,                   # night: no sun, clear (cold) sky
    T_cab  = degC(20.0),            #                                             
    crew   = [driver_driving; fill(seated_crew_member, 5)],
    P_equipment = 0.0,              # no help from equipment: worst case
)

# ==========================================================================================
# 6. SOLVE AND PRINT
# ==========================================================================================

println("Rosenbauer Panther 6x6 - crew cab model, REFINED geometry (side-view drawing)")
@printf("  cab volume %.1f m3, glass %.2f m2, opaque %.2f m2\n", V_cab,
        sum(s.A for s in surfaces if s.wall.τ_sol > 0), sum(s.A for s in surfaces if s.wall.τ_sol == 0))
@printf("  windshield %.2f m2 (%.0f deg back), opaque lower front panel %.2f m2 (%.0f deg forward)\n",
        A_ws_upper, rake_ws_upper, A_ws_lower, rake_ws_lower)
@printf("  side glass %.2f m2 per side (corner %.2f, door %.2f, rear %.2f), opaque side wall %.2f m2 per side\n",
        A_side_corner + A_side_door + A_side_rear, A_side_corner, A_side_door, A_side_rear, A_side_opaque)
for w in (cab_wall, cab_floor, windshield_glass, tinted_glass)
    @printf("  %-38s R_cond = %.4f m2K/W\n", w.name, R_cond(w))
end

results = [solve_case(surfaces, case) for case in (cooling, heating)]
foreach(print_report, results)

# --- Check against the insulation requirement of the vehicle specification ---
# average heat loss of the cab ≤ 0.24 BTU/(h ft² °F) = 1.36 W/m²K (opaque walls).
println("\n", "="^120)
println(" Checks")
println("="^120)
U_spec = 0.24 * 5.678
for r in results
    opaque = [w for (w, s) in zip(r.walls, surfaces) if s.wall.τ_sol == 0]
    U_mean = sum(w.U * w.A for w in opaque) / sum(w.A for w in opaque)
    @printf("  %-8s mean U of the opaque walls = %.2f W/m2K  (specification: max %.2f)\n",
            split(r.case.name)[1], U_mean, U_spec)
end

# --- Summary ---
println("\n", "="^120)
println(" Summary")
println("="^120)
@printf("  %-34s %14s %14s\n", "", "cooling case", "heating case")
row(label, f) = @printf("  %-34s %14.1f %14.1f\n", label, f(results[1]), f(results[2]))
row("heat through walls + glass [W]",  r -> r.Q_walls)
row("  of which sun through glass [W]", r -> sum(w.Q_trans for w in r.walls))
row("occupants + equipment, sens. [W]", r -> r.P_sens)
row("occupants, latent [W]",            r -> r.P_lat)
row("T_vent with fresh air only [degC]", r -> in_degC(r.vent.T_vent_hyg))
row("supply temperature used [degC]",   r -> in_degC(r.vent.T_vent))
row("supply flow [m3/min]",             r -> 60 * r.vent.V_supply)
row("fresh air flow [m3/min]",          r -> 60 * r.vent.V_fresh)
row("recirculation [%]",                r -> 100 * r.vent.recirculation)
row("air changes per hour [1/h]",       r -> 3600 * r.vent.V_supply / V_cab)
row("cabin relative humidity [%]",      r -> 100 * r.vent.RH_cab)
row("HEAT EXCHANGER POWER [W]",         r -> r.vent.Q_hx)
