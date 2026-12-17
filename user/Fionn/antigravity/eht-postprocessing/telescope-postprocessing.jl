using Plots, LaTeXStrings, Serialization, ImageFiltering
using Plots: mm
using ImageFiltering: FFTW

const CACHE_DIR = joinpath(@__DIR__, "..", "..", "..", "..", "cache", "radiative-transfer")
const FIG_DIR = @__DIR__
mkpath(FIG_DIR)

### loading data ###
function load_rt_cache(filename)
    d = deserialize(joinpath(CACHE_DIR, filename))
    img = replace(Float64.(d.img), NaN => 0.0)
    return (; α = d.α, β = d.β, img, spin = d.spin, angle = d.angle)
end

### impact parameters to sky angles ###
# Convert impact parameters (r_g) to sky coordinates (μas) via θ_g = GM / (c² D)
sky_angles(α, β, θ_g) = (α .* θ_g, β .* θ_g)

### resolution scaling ###
# Convolve raw linear intensity with a 2D circular Gaussian restoring beam (FWHM in μas)
function blur_eht(α, img, θ_g, fwhm_μas)
    fwhm_μas <= 0 && return copy(img)
    Δθ_μas = (α[2] - α[1]) * θ_g
    σ_pix = (fwhm_μas / (2 * sqrt(2 * log(2)))) / Δθ_μas
    return imfilter(img, Kernel.gaussian((σ_pix, σ_pix)), Fill(0.0))
end

### converting raw intensity to EHT interferometric intensity ###
# 2D FFT of zero-padded linear sky image -> normalized visibility amplitude |V(u)| / |V(0)|
function visibility_slices(α, β, img, θ_g; N_pad = 2048, u_max = 30.0)
    # Smoothly taper the outer rim (r > 0.75 * r_max) to zero so the finite square FOV doesn't add box sinc-ringing
    r_max = maximum(abs, α)
    r_in, r_out = 0.72 * r_max, 0.98 * r_max
    taper = [begin
        r = hypot(a, b)
        r <= r_in ? 1.0 : (r >= r_out ? 0.0 : 0.5 * (1 + cos(π * (r - r_in) / (r_out - r_in))))
    end for b in β, a in α]

    ny, nx = size(img)
    pad = zeros(Float64, N_pad, N_pad)
    oy, ox = div(N_pad - ny, 2), div(N_pad - nx, 2)
    pad[(oy + 1):(oy + ny), (ox + 1):(ox + nx)] .= img .* taper

    V = FFTW.fftshift(abs.(FFTW.fft(FFTW.ifftshift(pad))))
    V ./= maximum(V)

    Δθ_rad = ((α[2] - α[1]) * θ_g) * (π / (180 * 3600 * 1e6))
    u_Gλ = FFTW.fftshift(FFTW.fftfreq(N_pad, 1 / Δθ_rad)) ./ 1e9

    mid = div(N_pad, 2) + 1
    mask = (u_Gλ .>= 0) .& (u_Gλ .<= u_max)
    return (; u = u_Gλ[mask], V_horiz = V[mid, mask], V_vert = V[mask, mid])
end

### plotting helpers ###
function plot_resolution_strip(data, θ_g, label; fwhms = [0.0, 5.0, 10.0, 20.0], γ = 1.0)
    θx, θy = sky_angles(data.α, data.β, θ_g)
    panels = map(fwhms) do fwhm
        blurred = blur_eht(data.α, data.img, θ_g, fwhm)
        disp = (blurred ./ maximum(blurred)) .^ γ
        ttl = fwhm == 0 ? "Raw GRRT" : "$(round(Int, fwhm)) μas"
        heatmap(
            θx, θy, disp;
            c = :afmhot,
            clims = (0.0, 1.0),
            aspect_ratio = 1,
            xlims = extrema(θx),
            ylims = extrema(θy),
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

function plot_visibility_comparison(bh, ns, θ_g, target_name; u_max = 30.0)
    v_bh = visibility_slices(bh.α, bh.β, bh.img, θ_g; u_max = u_max)
    v_ns = visibility_slices(ns.α, ns.β, ns.img, θ_g; u_max = u_max)

    p = plot(
        v_bh.u, v_bh.V_horiz;
        label = "BH (a = $(bh.spin)) E–W",
        color = :black, linewidth = 1.8,
        yscale = :log10, ylims = (1e-3, 1.2), xlims = (0, u_max),
        xlabel = L"\mathrm{Baseline}\;u\;(\mathrm{G}\lambda)",
        ylabel = L"|V(u)| / |V(0)|",
        title = "$target_name Visibility Amplitudes",
        fontfamily = "Computer Modern", framestyle = :box, grid = false,
        size = (720, 450), dpi = 300,
    )
    plot!(p, v_ns.u, v_ns.V_horiz; label = "NS (a = $(ns.spin)) E–W", color = :crimson, linewidth = 1.8)
    plot!(p, v_bh.u, v_bh.V_vert;  label = "BH (a = $(bh.spin)) N–S", color = :black, linewidth = 1.2, linestyle = :dash)
    plot!(p, v_ns.u, v_ns.V_vert;  label = "NS (a = $(ns.spin)) N–S", color = :crimson, linewidth = 1.2, linestyle = :dash)
    vline!(p, [10.0]; color = :gray, linestyle = :dot, label = "EHT Earth limit (10 Gλ)")
    return p
end

### run M87* and Sgr A* comparisons ###
targets = [
    (
        slug = "M87", name = "M87*", θ_g = 3.83,
        bh = "rt_a0.94_i17.0_h3.33_A0.0_al0.0_l01.0_rin2.024_w512_-15to15_-15to15.jls",
        ns = "rt_a1.968_i17.0_h3.33_A0.0_al0.0_l01.0_rin1.237_w512_-15to15_-15to15.jls",
    ),
    (
        slug = "SgrA", name = "Sgr A*", θ_g = 5.00,
        bh = "rt_a0.94_i30.0_h3.33_A0.0_al0.0_l01.0_rin2.024_w512_-15to15_-15to15.jls",
        ns = "rt_a1.968_i30.0_h3.33_A0.0_al0.0_l01.0_rin1.237_w512_-15to15_-15to15.jls",
    ),
]

for t in targets
    bh = load_rt_cache(t.bh)
    ns = load_rt_cache(t.ns)

    savefig(plot_resolution_strip(bh, t.θ_g, "$(t.name) BH (a = $(bh.spin), ϑ = $(bh.angle)°)"),
            joinpath(FIG_DIR, "eht_strip_$(t.slug)_BH.png"))
    savefig(plot_resolution_strip(ns, t.θ_g, "$(t.name) NS (a = $(ns.spin), ϑ = $(ns.angle)°)"),
            joinpath(FIG_DIR, "eht_strip_$(t.slug)_NS.png"))
    savefig(plot_visibility_comparison(bh, ns, t.θ_g, t.name),
            joinpath(FIG_DIR, "eht_visibility_$(t.slug).png"))
end
