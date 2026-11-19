using Gradus, Plots, Random, LaTeXStrings
include("common.jl")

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

function MapRays(a, pos, alims, blims, imgsize;
    samples = nothing, num_samples = 25,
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
        grid = false,
        fontfamily = "Computer Modern",
        framestyle = :box,
        dpi = 800
    )
    scatter!(map, first.(rays), last.(rays); label = false, color = :white, markersize = 5.0)
    
    # Defining the rayplane based on our sampled rays
    plane = RayPlane()
    for (α_i, β_i) in rays
        add_ray!(plane, α_i, β_i)
    end

    sols = tracegeodesics(m, pos, plane, d, 2000.0)
    trace = plot_paths_3d(sols; legend = false, extent = maximum(abs, alims), n_points = 20000)
  

    map, trace, sols
end

# Hand-picked (α, β) samples for a = 1.2, ϑ = 80
samples = [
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

x = SVector(0.0, 1000, deg2rad(80.0), 0.0)
rmap, trace, sols = MapRays(1.2, x, (-4,4), (-4,4), 800; samples = samples);

combined = plot(rmap, trace; layout=(1, 2), size=(1800, 600), dpi = 800)
display(combined)

# TODO: categorise and colour rays based on their endpoints
# TODO: ring singularity
