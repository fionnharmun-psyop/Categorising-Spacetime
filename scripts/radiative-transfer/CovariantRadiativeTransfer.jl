using Gradus, Plots, LaTeXStrings, Serialization
include(joinpath(@__DIR__, "..", "..", "src", "common.jl"))

const FIG_DIR = joinpath(@__DIR__, "..", "..", "figures", "radiative-transfer")
const CACHE_DIR = joinpath(@__DIR__, "..", "..", "cache", "radiative-transfer")
mkpath(FIG_DIR)
mkpath(CACHE_DIR)

# Gradus v0.4.32 bugfix: support single AbstractAccretionGeometry in radiative transfer
function Gradus._radiative_transfer_integration_parameters(
    metric::AbstractMetric,
    status::Gradus.StatusCodes.T,
    geometry::Gradus.AbstractAccretionGeometry,
)
    Gradus.RadiativeTransferIntegrationParameters(
        metric,
        status,
        Bool[!Gradus.is_finite_disc(geometry)],
    )
end

### Rendering copied from Baker 2025 ###
# Gold et al. (2020) analytic disc test functions (matching Baker 2025 chpt-2.test-radiative-transfer.jl)
function number_density(r, cosθ, h, r_in = 0.0, n₀ = 1.0)
    r < r_in && return zero(r)
    return n₀ * exp(-0.5 * ((r / 10)^2 + (h * cosθ)^2))
end

function angular_momentum(r, sinθ, l₀, q = 0.5)
    R = abs(r * sinθ)
    return (l₀ / (1 + R)) * R^(1 + q)
end

function four_velocity(m::AbstractMetric, r, θ, l)
    ginv = Gradus.inverse_metric_components(m, SVector(r, θ))
    M = Gradus._symmetric_matrix(ginv)
    A = √(-(inv(ginv[1] - 2 * ginv[5] * l + ginv[4] * l^2)))
    return M * SVector(-A, 0, 0, A * l)
end

struct AnalyticDiscTest{T} <: AbstractAccretionDisc{T}
    A::T
    α::T
    h::T
    l₀::T
    r_in::T
end
AnalyticDiscTest(; A = 0.0, α = -3.0, h = 0.0, l₀ = 0.0, r_in = 0.0) =
    AnalyticDiscTest(A, α, h, l₀, r_in)
Gradus.is_finite_disc(::Type{<:AnalyticDiscTest}) = false

function Gradus.fluid_velocity(m::AbstractMetric, d::AnalyticDiscTest, x, r_isco, λ)
    l = angular_momentum(x[2], sin(x[3]), d.l₀)
    return four_velocity(m, x[2], x[3], l)
end

function Gradus.fluid_absorption_emission(::AbstractMetric, d::AnalyticDiscTest, x, ν, u)
    C = 6.2104e-6
    n = number_density(x[2], cos(x[3]), d.h, d.r_in)
    jν = C * n * ν^(-d.α)
    αν = d.A * C * n * ν^(-(2.5 + d.α))
    return αν, jν
end

function RenderAnalyticDisc(
    spin,
    angle = 60.0;
    A = 0.0,
    α = 0.0,
    h = 10.0 / 3,
    l₀ = 1.0,
    r_in = nothing,
    r_obs = 1000.0,
    image_width = 512,
    αlims = (-15, 15),
    βlims = (-15, 15),
    clims = (0.0, 2e-4),
    title = nothing,
    colorbar = true,
)
    m = KerrMetric(M = 1.0, a = spin)
    x = SVector(0.0, r_obs, deg2rad(angle), 0.0)
    inner_r = isnothing(r_in) ? Gradus.isco(m) : float(r_in)
    disc = AnalyticDiscTest(A = float(A), α = float(α), h = float(h), l₀ = float(l₀), r_in = inner_r)

    image_height = round(Int, image_width * (βlims[2] - βlims[1]) / (αlims[2] - αlims[1]))
    h_tag = round(h, digits = 2)
    rin_tag = round(inner_r, digits = 3)
    cache_name = "rt_a$(spin)_i$(angle)_h$(h_tag)_A$(A)_al$(α)_l0$(l₀)_rin$(rin_tag)_w$(image_width)_$(αlims[1])to$(αlims[2])_$(βlims[1])to$(βlims[2]).jls"
    cache_path = joinpath(CACHE_DIR, cache_name)

    a, b, img = @time rendergeodesics(
        m,
        x,
        disc,
        2 * r_obs;
        αlims = αlims,
        βlims = βlims,
        image_width = image_width,
        image_height = image_height,
        verbose = true,
        trace = Gradus.TraceRadiativeTransfer(I₀ = 0.0),
        pf = PointFunction((m, gp, t) -> gp.aux[1]),
        chart = Gradus.chart_for_metric(m, 2 * r_obs),
    )
    serialize(cache_path, (; α = a, β = b, img, spin, angle, A, α_spec = α, h, l₀, r_in = inner_r, r_obs, αlims, βlims))

    pixel_scale = (image_width / 128) * (image_height / 128)
    S = sum(filter(!isnan, img)) / pixel_scale
    img_norm = img ./ S

    plt = heatmap(
        a,
        b,
        img_norm;
        aspect_ratio = 1,
        xlims = extrema(a),
        ylims = extrema(b),
        clims = clims,
        colorbar = colorbar,
        xticks = [-10, 0, 10],
        yticks = [-10, 0, 10],
        xlabel = L"\alpha",
        ylabel = L"\beta",
        title = isnothing(title) ? "a = $spin, ϑ = $(angle)°, h = $(h_tag)" : title,
        colorbar_title = L"S / S_{\mathrm{tot}}",
        fontfamily = "Computer Modern",
        framestyle = :box,
        grid = false,
        size = (650, 550),
        dpi = 400,
    )

    return (; α = a, β = b, img, S, plot = plt, cache_path)
end


### Spin Sweep ###

# Optically thin disc (A = 0.0, α = 0.0, l₀ = 1.0)
# RIAF thick torus (h = 10.0 / 3), inclination = 60 degrees, ISCO bounded
spins = [0.0, 0.998, 1.002, 1.2, 1.968]
h_riaf = 10.0 / 3
for spin in spins
    @info "Rendering analytic disc for spin = $spin"
    result = RenderAnalyticDisc(spin, 60.0; A = 0.0, α = 0.0, h = h_riaf, l₀ = 1.0)
    savefig(result.plot, joinpath(FIG_DIR, "rt_spin_a$(spin)_i60_h$(round(h_riaf, digits = 2)).png"))
end

### Disc Geometry Sweep ###

# Optically thin at 60 degrees: spherical ADAF limit (h = 0.0) vs thin disc limit (h = 100.0 / 3)
geo_spins = [0.998, 1.2, 1.968]
geos = [0.0, 100.0 / 3]
for spin in geo_spins
    for h in geos
        @info "Rendering analytic disc for spin = $spin, h = $h"
        result = RenderAnalyticDisc(spin, 60.0; A = 0.0, α = 0.0, h = h, l₀ = 1.0)
        savefig(result.plot, joinpath(FIG_DIR, "rt_geo_a$(spin)_i60_h$(round(h, digits = 2)).png"))
    end
end

### M87* and Sgr A*  ###

# θ_g = GM/(c²D) in μas/r_g is recorded here for downstream EHT PSF blurring & FFT visibilities
eht_targets = [
    (slug = "M87",     name = "M87* (BH)",   spin = 0.94,  angle = 17.0, h = 10.0 / 3, θ_g = 3.83),
    (slug = "M87_NS",  name = "M87* (NS)",   spin = 1.968, angle = 17.0, h = 10.0 / 3, θ_g = 3.83),
    (slug = "SgrA",    name = "Sgr A* (BH)", spin = 0.94,  angle = 30.0, h = 10.0 / 3, θ_g = 5.00),
    (slug = "SgrA_NS", name = "Sgr A* (NS)", spin = 1.968, angle = 30.0, h = 10.0 / 3, θ_g = 5.00),
]
for t in eht_targets
    @info "Rendering analytic disc for $(t.name) (a = $(t.spin), ϑ = $(t.angle)°)"
    result = RenderAnalyticDisc(
        t.spin,
        t.angle;
        A = 0.0,
        α = 0.0,
        h = t.h,
        l₀ = 1.0,
        title = "$(t.name) (a = $(t.spin), ϑ = $(t.angle)°)",
    )
    savefig(result.plot, joinpath(FIG_DIR, "rt_target_$(t.slug)_a$(t.spin)_i$(round(Int, t.angle)).png"))
end
