using Gradus, Plots, Random, LaTeXStrings
include("common.jl")

# GR colourbar width as a fraction of the whole figure width (Plots default 0.03).
# Internal Plots setting, so it may move in a future Plots version.
Plots.gr_cbar_width[] = 0.012

# Defining an empty ImagePlane type for later
struct RayPlane{T} <: Gradus.AbstractImagePlane{Nothing}
    αs::Vector{T}
    βs::Vector{T}
end
RayPlane(T = Float64) = RayPlane(T[], T[])   # empty plane

# Updating Gradus internals
Gradus.image_plane(plane::RayPlane, x) = (plane.αs, plane.βs)
Gradus.trajectory_count(plane::RayPlane) = length(plane.αs)
Gradus.unnormalized_areas(plane::RayPlane) = ones(length(plane.αs))


function add_ray!(plane::RayPlane, α, β)
    push!(plane.αs, α)
    push!(plane.βs, β)
    plane
end

# Ray categorisation

# Colour + legend label for each category (order = legend order)
const RAY_CATEGORIES = (
    disc        = (color = :dodgerblue, label = "Hit disc"),
    disc_hole   = (color = :orange,     label = "Hit disc after looping through ISCO"),
    inner       = (color = :red,        label = "Within inner boundary"),
    escaped     = (color = :grey55,     label = "Escaped to infinity"),
)

# Radii at which the ray crosses the equatorial plane (θ = π/2), using the
# integrator's own (adaptive) steps, which are densest in the strong field.
function equatorial_crossings(sol)
    rs = Float64[]
    for i in 2:length(sol.u)
        θ0, θ1 = sol.u[i-1][3] - π/2, sol.u[i][3] - π/2
        if sign(θ0) != sign(θ1)
            # linearly interpolate r at the crossing
            f = θ0 / (θ0 - θ1)
            push!(rs, sol.u[i-1][2] + f * (sol.u[i][2] - sol.u[i-1][2]))
        end
    end
    rs
end

function classify_ray(sol, isco)
    status = Gradus.get_status_code(sol.prob.p)
    if status == StatusCodes.IntersectedWithGeometry
        # did it thread through the hole (cross θ = π/2 at r < ISCO) before landing?
        # The disc only exists for r ≥ ISCO, so any crossing inside it is a pass-through.
        any(r -> r < isco, equatorial_crossings(sol)) ? :disc_hole : :disc
    elseif status == StatusCodes.WithinInnerBoundary
        :inner
    else
        :escaped
    end
end

# Plotting

# Cartesian (x, y, z) along the whole geodesic, with points outside r_clip set
# to NaN so the long straight run-in from r = 1000 doesn't dominate the plot.
function ray_path(sol; n_points = 5000, r_clip = 50.0)
    # Only sample the stretch of the ray inside r_clip, so every point lands where
    # it is plotted (sampling the whole run-in from r = 1000 makes curves jagged).
    inside = findall(u -> u[2] < r_clip, sol.u)
    isempty(inside) && return fill(NaN, 1), fill(NaN, 1), fill(NaN, 1)
    i0 = max(first(inside) - 1, 1)
    i1 = min(last(inside) + 1, length(sol.t))
    ts = range(sol.t[i0], sol.t[i1], n_points)
    us = sol.(ts)
    r = getindex.(us, 2); θ = getindex.(us, 3); ϕ = getindex.(us, 4)
    x = @. r * sin(θ) * cos(ϕ)
    y = @. r * sin(θ) * sin(ϕ)
    z = @. r * cos(θ)
    far = r .> r_clip
    x[far] .= NaN; y[far] .= NaN; z[far] .= NaN
    x, y, z
end

# Concentric rings in the θ = π/2 plane, from the ISCO out to the plot extent.
function disc_rings!(p, isco, extent; n_rings = 6, three_d = true)
    ϕ = range(0, 2π, 200)
    for (i, r) in enumerate(range(isco, extent, n_rings))
        style = i == 1 ? (lw = 1.5, ls = :dash, c = :black) : (lw = 0.8, ls = :solid, c = :grey70)
        if three_d
            plot!(p, r .* cos.(ϕ), r .* sin.(ϕ), zeros(length(ϕ)); label = false, style...)
        end
    end
    if !three_d
        # edge-on, the disc is just the segments isco ≤ |x| ≤ extent at z = 0
        plot!(p, [isco, extent], [0, 0]; c = :black, lw = 3, label = false)
        plot!(p, [-extent, -isco], [0, 0]; c = :black, lw = 3, label = false)
        vline!(p, [-isco, isco]; c = :black, ls = :dash, lw = 0.8, label = false)
    end
    p
end

function plot_categorised_rays(sols, categories, isco; extent = 4.0, three_d = true,
        n_points = 20_000, kwargs...)
    lims = (-extent, extent)
    p = if three_d
        plot(; xlims = lims, ylims = lims, zlims = lims, aspect_ratio = 1, kwargs...)
    else
        plot(; xlims = lims, ylims = lims, aspect_ratio = 1,
            xlabel = L"x\ (r_g)", ylabel = L"z\ (r_g)", kwargs...)
    end
    disc_rings!(p, isco, extent; three_d = three_d)

    labelled = Set{Symbol}()
    for (sol, cat) in zip(sols.u, categories)
        x, y, z = ray_path(sol; n_points = n_points, r_clip = 3extent)
        info = RAY_CATEGORIES[cat]
        label = cat in labelled ? false : info.label     # one legend entry per category
        push!(labelled, cat)
        if three_d
            plot!(p, x, y, z; c = info.color, label = label, lw = 1.2)
        else
            plot!(p, x, z; c = info.color, label = label, lw = 1.2)
        end
    end
    p
end

function MapRays(a, pos, alims, blims, imgsize;
    samples = nothing, num_samples = 25, path_extent = 4.0,
    color = :inferno, color_limits = :auto)

    m = KerrMetric(M = 1.0, a = a)
    isco = Gradus.isco(m)
    d = ThinDisc(isco, 40.0)

    image_height = round(Int, imgsize * (blims[2] - blims[1]) / (alims[2] - alims[1]))

    α, β, img = prerendergeodesics(m, pos, d,
        2000.0,
        αlims = alims, 
        βlims = blims,
        image_width = imgsize, 
        image_height = image_height,
        verbose = true
    )

    redshift = apply(ConstPointFunctions.redshift(m, pos) ∘ ConstPointFunctions.filter_intersected(), img)

    # Random Sampler
    if isnothing(samples)
        Random.seed!()
        rays = Tuple{Float64,Float64}[]
        for _ in 1:num_samples
            push!(rays, (rand(α), rand(β)))
        end
    else
        rays = samples
    end

    map = heatmap(α, β, redshift;
        title = "Redshift Map, a = $a, ϑ = $(round(rad2deg(pos[3]), digits = 1))°",
        color = color,
        clims = color_limits,
        colorbar_title = "Redshift (g)",
        aspect_ratio = :equal,      # 1 unit of α = 1 unit of β, so the image isn't warped
        xlims = alims,
        ylims = blims,
        grid = false,
        fontfamily = "Computer Modern",
        framestyle = :box,
        dpi = 800
    )
    # Defining the rayplane based on our sampled rays
    plane = RayPlane()
    for (α_i, β_i) in rays
        add_ray!(plane, α_i, β_i)
    end

    sols = tracegeodesics(m, pos, plane, d, 2000.0)
    categories = [classify_ray(s, isco) for s in sols.u]

    # sample markers on the heatmap, coloured by category
    scatter!(map, first.(rays), last.(rays); label = false,
        color = [RAY_CATEGORIES[c].color for c in categories],
        markerstrokecolor = :white, markersize = 5.0)

    extent = path_extent
    trace = plot_categorised_rays(sols, categories, isco; extent = extent, three_d = true,
        legend = false, title = "3D ray paths")
    side = plot_categorised_rays(sols, categories, isco; extent = extent, three_d = false,
        legend = :bottomleft, title = "Side-on (x–z plane), ISCO = $(round(isco, digits = 3))",
        fontfamily = "Computer Modern", framestyle = :box, grid = false)

    map, trace, side, sols, categories
end

# Hand-picked (α, β) samples for a = 1.2, ϑ = 80 (older overview set, not used below)
samples_theta80 = [
    # Direct disc image
    (-3.5, 0.2), (-3.0, 1.5), (-2.0, -1.0), (0.0, -2.5), (2.5, -3.0),
    # Redshifted receding side
    (0.5, 3.5), (3.3, 3.4), (3.5, -0.3),
    # No disc intersection)
    (0.5, 2.3), (2.6, 2.1), (3.0, 0.9),
    # Dark inner crescent 
    (1.0, 1.2), (2.0, 0.8),
    # Thin lower white tail
    (-0.5, 0.05), (0.5, 0.0),
    # Small white loop at the tip of the tail
    (-1.17, 0.14),
]

# Region-targeted samples for a = 1.2, ϑ = 60°.
# Picked from a 0.05-spaced category grid: every point sits at least one grid
# cell inside its region, and was checked to have the expected end category.
region_samples = Dict(
    # Disc-hitting "island" enclosed by the white (escaped) ring. All hit the disc.
    :central_island => [
        (0.7, 0.8), (-0.4, 0.65), (1.4, 0.05), (1.4, 0.75), (0.1, 1.05),
        # spares: (1.05, 1.05), (0.5, 1.15), (0.0, 0.7), (1.5, 0.4), (1.05, 0.65), (0.35, 0.75), (0.8, 1.15)
    ],
    # Top-right crescent: rays that pass inside the ISCO and hit the underside of the disc.
    :top_right_crescent => [
        (2.1, 2.0), (0.35, 2.4), (2.8, 0.55), (1.3, 2.6), (2.85, 1.45),
        # spares: (1.8, 2.45), (2.6, 1.9), (0.85, 2.45), (2.75, 1.0), (2.15, 2.35), (1.45, 2.3), (2.4, 2.15)
    ],
    # NaN (white) blob inside the island loop: rays ending within the inner boundary,
    # plus the thin rim of escaped rays immediately around it.
    :inner_boundary_nan => [
        # within inner boundary
        (0.0, 0.0), (-1.05, -0.05), (1.05, -0.05),
        # escaped rim around the blob
        (-0.1, -0.6), (1.25, 0.25),
        # spares (inner): (-0.55, 0.4), (0.55, 0.4), (-0.5, -0.4), (0.5, -0.4), (-0.1, 0.45)
        # spares (rim):   (-1.25, 0.25), (0.1, 0.65), (0.8, -0.55), (-0.95, -0.5)
    ],
)

x = SVector(0.0, 1000, deg2rad(60.0), 0.0)

for (region, pts) in region_samples
    rmap, trace, side, sols, categories = MapRays(1.2, x, (-3,5), (-2,4), 800; samples = pts)

    println("\n== $region ==")
    for (s, c) in zip(pts, categories)
        println(rpad(string(s), 16), c)
    end

    # wider first panel so the equal-aspect heatmap (and its colourbar label) fill it
    combined = plot(rmap, trace, side; layout = grid(1, 3, widths = [0.42, 0.29, 0.29]),
        size = (2400, 700), dpi = 300, plot_title = replace(string(region), "_" => " "))
    display(combined)
    savefig(combined, "PathTrace_$(region).png")
end

# TODO: ring singularity
