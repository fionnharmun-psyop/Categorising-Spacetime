using Gradus, Plots, LaTeXStrings, ImageFiltering
using Plots: mm
using ImageFiltering: FFTW

include(joinpath(@__DIR__, "..", "..", "..", "..", "src", "common.jl"))

const OUT_DIR = @__DIR__

# Gradus v0.4.32 single-geometry radiative transfer fix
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

# Compact optically thin RIAF torus (same Gold et al. 2020 form, but r_scale = 4 r_g so outer halo fades like real 230 GHz synchrotron)
struct CompactRIAF{T} <: AbstractAccretionDisc{T}
    h::T
    l₀::T
    r_in::T
    r_scale::T
end
Gradus.is_finite_disc(::Type{<:CompactRIAF}) = false

function Gradus.fluid_velocity(m::AbstractMetric, d::CompactRIAF, x, r_isco, λ)
    r, θ = x[2], x[3]
    R = abs(r * sin(θ))
    l = (d.l₀ / (1 + R)) * R^1.5
    ginv = Gradus.inverse_metric_components(m, SVector(r, θ))
    M = Gradus._symmetric_matrix(ginv)
    denom = -(ginv[1] - 2 * ginv[5] * l + ginv[4] * l^2)
    A = √(inv(denom))
    return M * SVector(-A, 0, 0, A * l)
end

function Gradus.fluid_absorption_emission(::AbstractMetric, d::CompactRIAF, x, ν, u)
    r, cosθ = x[2], cos(x[3])
    r < d.r_in && return 0.0, 0.0
    n = exp(-0.5 * ((r / d.r_scale)^2 + (d.h * cosθ)^2))
    return 0.0, 6.2104e-6 * n
end

function render_compact_eht(spin, angle; h = 10.0 / 3, r_scale = 4.0, width = 300, r_obs = 1000.0)
    m = KerrMetric(M = 1.0, a = spin)
    x = SVector(0.0, r_obs, deg2rad(angle), 0.0)
    disc = CompactRIAF(float(h), 1.0, float(Gradus.isco(m)), float(r_scale))

    α, β, img = @time rendergeodesics(
        m, x, disc, 2 * r_obs;
        αlims = (-15, 15),
        βlims = (-15, 15),
        image_width = width,
        image_height = width,
        verbose = false,
        trace = Gradus.TraceRadiativeTransfer(I₀ = 0.0),
        pf = PointFunction((m, gp, t) -> gp.aux[1]),
        chart = Gradus.chart_for_metric(m, 2 * r_obs),
    )
    return (; α, β, img = replace(Float64.(img), NaN => 0.0), spin, angle)
end

function blur_eht(α, img, θ_g, fwhm_μas)
    fwhm_μas <= 0 && return copy(img)
    σ_pix = (fwhm_μas / (2 * sqrt(2 * log(2)))) / ((α[2] - α[1]) * θ_g)
    return imfilter(img, Kernel.gaussian((σ_pix, σ_pix)), Fill(0.0))
end

function plot_strip(data, θ_g, label; fwhms = [0.0, 5.0, 10.0, 20.0], γ = 0.85)
    θx, θy = data.α .* θ_g, data.β .* θ_g
    panels = map(fwhms) do fwhm
        blurred = blur_eht(data.α, data.img, θ_g, fwhm)
        disp = (blurred ./ maximum(blurred)) .^ γ
        ttl = fwhm == 0 ? "Raw GRRT" : "$(round(Int, fwhm)) μas"
        heatmap(
            θx, θy, disp;
            c = :afmhot,
            clims = (0.0, 1.0),
            aspect_ratio = 1,
            xlims = (-50, 50),
            ylims = (-50, 50),
            xlabel = L"\theta_x\;(\mu\mathrm{as})",
            ylabel = fwhm == first(fwhms) ? L"\theta_y\;(\mu\mathrm{as})" : "",
            title = ttl,
            colorbar = false,
            fontfamily = "Computer Modern",
            framestyle = :box,
            grid = false,
            top_margin = 5mm,
            bottom_margin = 6mm,
            left_margin = fwhm == first(fwhms) ? 6mm : 2mm,
        )
    end
    plot(panels...; layout = (1, length(fwhms)), plot_title = label, size = (1450, 420), dpi = 300)
end

# M87* angular scale θ_g = 3.83 μas / r_g
θ_g = 3.83

runs = [
    (slug = "M87_BH_i17",     label = "M87* BH (a = 0.94, ϑ = 17°)",   spin = 0.94,  angle = 17.0),
    (slug = "BH_i80",         label = "Kerr BH (a = 0.998, ϑ = 80°)",  spin = 0.998, angle = 80.0),
    (slug = "NS_a1.2_i80",    label = "Kerr NS (a = 1.2, ϑ = 80°)",    spin = 1.2,   angle = 80.0),
    (slug = "NS_a1.968_i80",  label = "Kerr NS (a = 1.968, ϑ = 80°)",  spin = 1.968, angle = 80.0),
]

for r in runs
    @info "Rendering $(r.label)"
    data = render_compact_eht(r.spin, r.angle)
    plt = plot_strip(data, θ_g, r.label)
    savefig(plt, joinpath(OUT_DIR, "eht_compact_$(r.slug).png"))
end
