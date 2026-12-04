#=
model3D.jl
==========
TP413 project - 3D view of the Rosenbauer Panther 6x6 crew cab, REFINED geometry.

All dimensions are taken from `panther_6x6_Complex_Geometry.jl` (it is included below,
so changing a parameter there changes this model). Nothing is measured again here.

How the cab is rebuilt:
  - The side profile is drawn from the floor, going round the cab: floor -> lower
    windshield -> upper windshield -> front roof plane -> rear roof plane -> rear wall.
    Each segment uses the length and angle of the Complex geometry file. The traced outline
    closes on the rear wall (H_rear) to within a few mm and its area matches A_side_face,
    so the reconstruction is consistent with the energy balance.
  - The profile is extruded over the cab width W_cab.
  - The Complex geometry file only gives the side windows as areas (A_side_door,
    A_side_rear). Their outlines are read off the dimensioned side-view drawing (LH):
    the door window D (2.03 m2) is the tall window behind the windshield, with the notch
    at its lower rear corner, and the rear side window (0.94 m2) sits high under the rear
    roof. The traced outlines are then scaled very slightly (about 1 %) about their centre,
    so that their areas match the Complex geometry file exactly.
  - The roof window (A_roof_window) is centred on the rear roof plane.
  - The arrow shows the direction of the sun in the cooling case (elevation and azimuth
    of the case, relative to the heading of the vehicle).

Axes: x forward (rear wall at x = 0), y to the left, z up (floor at z = 0), in metres.

Output: an interactive 3D plot (rotate / zoom with the mouse) saved as
`panther_6x6_cab_3D.html` and opened in the browser.

Run:  julia --project=. model3D.jl
=#

using Plots
using Printf

# ==========================================================================================
# 1. PARAMETERS OF THE VEHICLE (from panther_6x6_Complex_Geometry.jl)
# ==========================================================================================
# The file also solves the two design cases and prints the report; the printout is
# suppressed here, only the variables are used.

redirect_stdout(devnull) do
    include("panther_6x6_Complex_Geometry.jl")
end

ε_offset = 0.004    # glass drawn slightly outside the wall so it stays visible [m]

# ==========================================================================================
# 2. 2D POLYGON TOOLS (points as (x, z) tuples, counter-clockwise)
# ==========================================================================================

const Pt = Tuple{Float64, Float64}

"Polygon area (shoelace formula)."
area(P::Vector{Pt}) = 0.5 * abs(sum((P[i][1] * P[mod1(i + 1, end)][2] -
                                     P[mod1(i + 1, end)][1] * P[i][2] for i in eachindex(P)); init = 0.0))

"Scale polygon P about its vertex mean so that its area becomes A."
function scale_to_area(P::Vector{Pt}, A)
    c = (sum(first, P) / length(P), sum(last, P) / length(P))
    k = sqrt(A / area(P))
    return Pt[c .+ k .* (p .- c) for p in P]
end

"True if point p lies inside the convex counter-clockwise polygon P."
inside(p::Pt, P::Vector{Pt}) = all(
    let a = P[i], b = P[mod1(i + 1, length(P))]
        (b[1] - a[1]) * (p[2] - a[2]) - (b[2] - a[2]) * (p[1] - a[1]) >= 0
    end for i in eachindex(P))

# ==========================================================================================
# 3. SIDE PROFILE OF THE CAB
# ==========================================================================================

P_floor_rear  = (0.0, 0.0)
P_floor_front = (L_floor, 0.0)
P_ws_kink     = P_floor_front .+ L_ws_lower .* (sind(rake_ws_lower), cosd(rake_ws_lower))   # leans forward
P_ws_top      = P_ws_kink     .+ L_ws_upper .* (-sind(rake_ws_upper), cosd(rake_ws_upper))  # leans back
P_roof_kink   = P_ws_top      .+ L_roof_front .* (-cosd(tilt_roof_front), sind(tilt_roof_front))
P_roof_end    = P_roof_kink   .+ L_roof_rear  .* (-cosd(tilt_roof_rear),  sind(tilt_roof_rear))
P_rear_top    = (0.0, H_rear)

closure = hypot((P_roof_end .- P_rear_top)...)
closure > 0.05 && @warn @sprintf("the traced outline does not close on the rear wall (gap %.3f m)", closure)

# the rear roof plane ends on top of the rear wall (closure gap of a few mm is ignored)
profile = Pt[P_floor_rear, P_floor_front, P_ws_kink, P_ws_top, P_roof_kink, P_rear_top]
edge_names = ["Floor", "Windshield lower", "Windshield upper", "Roof front", "Roof rear", "Rear wall"]

# ==========================================================================================
# 4. SIDE WINDOWS: outlines read off the side-view drawing (LH)
# ==========================================================================================
# Coordinates (x from the rear wall, z from the floor) in metres, measured on the
# dimensioned drawing (scale 5.80 mm/px horizontally, 5.81 mm/px vertically).

# door window D: tall window behind the windshield, notch at its lower rear corner.
# The first vertex (upper front corner) sees the whole polygon, so the fan
# triangulation of the plot stays valid although the outline is not convex.
door_drawn = Pt[(2.257, 1.743),     # upper front corner, under the front roof plane
                (2.257, 0.058),     # lower front corner
                (1.358, 0.058),     # lower rear corner
                (1.358, 0.569),     # notch
                (1.160, 0.622),
                (1.160, 2.191),     # upper rear corner (B-pillar)
                (1.427, 2.162)]     # under the roof kink
# rear side window: high window under the rear roof plane
rear_drawn = Pt[(1.056, 1.081),     # lower front corner
                (0.116, 1.366),     # lower rear corner
                (0.116, 2.295),     # upper rear corner
                (1.056, 2.179)]     # upper front corner

door_win = scale_to_area(door_drawn, A_side_door)
rear_win = scale_to_area(rear_drawn, A_side_rear)

for (name, W) in (("door window", door_win), ("rear side window", rear_win)),
    p in W
    inside(p, profile) ||
        @warn @sprintf("%s corner (%.3f, %.3f) lies outside the side profile", name, p...)
end

# ==========================================================================================
# 5. 3D FACES
# ==========================================================================================

const P3 = NTuple{3, Float64}
faces = NamedTuple{(:name, :pts, :kind), Tuple{String, Vector{P3}, Symbol}}[]
addface!(name, pts, kind) = push!(faces, (name = name, pts = pts, kind = kind))

yL, yR = W_cab / 2, -W_cab / 2                       # left and right side planes
on_side(P, y) = [(p[1], y, p[2]) for p in P]

# side walls and side windows
addface!("Left side",  on_side(profile, yL), :wall)
addface!("Right side", on_side(profile, yR), :wall)
addface!("Left door window",  on_side(door_win, yL + ε_offset), :glass)
addface!("Left rear window",  on_side(rear_win, yL + ε_offset), :glass)
addface!("Right door window", on_side(door_win, yR - ε_offset), :glass)
addface!("Right rear window", on_side(rear_win, yR - ε_offset), :glass)

# extruded faces: one per edge of the profile
for (i, name) in enumerate(edge_names)
    a, b = profile[i], profile[mod1(i + 1, end)]
    kind = startswith(name, "Windshield") ? :glass : name == "Floor" ? :floor : :wall
    addface!(name, P3[(a[1], yR, a[2]), (b[1], yR, b[2]), (b[1], yL, b[2]), (a[1], yL, a[2])], kind)
end

# roof window: centred on the rear roof plane, 0.80 m along the slope (assumed)
let a = P_roof_kink, b = P_rear_top
    L = hypot((b .- a)...)
    u = (b .- a) ./ L                                 # along the slope, towards the rear
    n = (u[2], -u[1])                                 # outward normal (up)
    s = 0.80                                          # length along the slope [m]
    w = A_roof_window / s                             # width across the cab [m]
    c = (a .+ b) ./ 2 .+ ε_offset .* n
    p1, p2 = c .- (s / 2) .* u, c .+ (s / 2) .* u
    addface!("Roof window", P3[(p1[1], -w / 2, p1[2]), (p2[1], -w / 2, p2[2]),
                               (p2[1],  w / 2, p2[2]), (p1[1],  w / 2, p1[2])], :glass)
end

# ==========================================================================================
# 6. CHECKS against the parameters of the Complex geometry file
# ==========================================================================================

println("Panther 6x6 crew cab - 3D model from panther_6x6_Complex_Geometry.jl")
@printf("  side profile area   %.2f m2   (A_side_face   = %.2f m2)\n", area(profile), A_side_face)
@printf("  outline closure     %.3f m    (end of the roof vs top of the rear wall)\n", closure)
@printf("  door window         %.2f m2   (A_side_door   = %.2f m2, drawing %.2f m2)\n",
        area(door_win), A_side_door, area(door_drawn))
@printf("  rear side window    %.2f m2   (A_side_rear   = %.2f m2, drawing %.2f m2)\n",
        area(rear_win), A_side_rear, area(rear_drawn))
@printf("  cab length %.2f m, height %.2f m, width %.2f m, volume %.1f m3\n",
        maximum(p[1] for p in profile), maximum(p[2] for p in profile), W_cab, V_cab)

# ==========================================================================================
# 7. PLOT
# ==========================================================================================

plotly()        # interactive 3D in the browser (no extra package needed)
                # (the warning about PlotlyBase/PlotlyKaleido only concerns PNG export: ignore it)

style = Dict(:wall  => (color = "#c0392b", alpha = 1.0),    # Rosenbauer red paint
             :floor => (color = "#4d4d4d", alpha = 1.0),
             :glass => (color = "#7fb3d5", alpha = 0.55))

plt = plot(xlabel = "x (forward) [m]", ylabel = "y (left) [m]", zlabel = "z (up) [m]",
           title = "Rosenbauer Panther 6x6 - crew cab (refined geometry)",
           xlims = (-0.6, 3.6), ylims = (-2.1, 2.1), zlims = (-0.2, 3.4),
           aspect_ratio = :equal, size = (1100, 800), legend = :outertopright)

for f in faces
    st = style[f.kind]
    x, y, z = first.(f.pts), getindex.(f.pts, 2), last.(f.pts)
    tris = [(1, k, k + 1) for k in 2:length(f.pts) - 1]           # fan from the first vertex
    mesh3d!(plt, x, y, z; connections = tris, fillcolor = st.color, fillalpha = st.alpha,
            label = f.name)
    # outline of the face
    path3d!(plt, [x; x[1]], [y; y[1]], [z; z[1]]; color = :black, linewidth = 2, label = "")
end

# sun direction in the cooling case, in the frame of the vehicle
let el = cooling.sun_elevation, rel = cooling.sun_azimuth - heading
    d = (cosd(el) * cosd(rel), -cosd(el) * sind(rel), sind(el))   # x forward, y left, z up
    o = (1.5, 0.0, 2.6)
    tip = o .+ 1.0 .* d
    path3d!(plt, [o[1], tip[1]], [o[2], tip[2]], [o[3], tip[3]];
            color = :orange, linewidth = 6,
            label = @sprintf("sun, cooling case (elev. %.1f deg)", el))
end

out = joinpath(@__DIR__, "output/panther_6x6_cab_3D.html")
savefig(plt, out)
println("  3D model saved to ", out)
isinteractive() ? display(plt) : (Sys.iswindows() && run(`cmd /c start "" $out`, wait = false))
