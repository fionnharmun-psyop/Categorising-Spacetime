using Gradus, Plots, LaTeXStrings
include(joinpath(@__DIR__, "..", "..", "src", "common.jl"))

const FIG_DIR = joinpath(@__DIR__, "..", "..", "figures", "reverberation")
mkpath(FIG_DIR)

function RenderReverberation(
    spin,
    angle = 60.0;
    h = 10.0,
    Nr = 3600,
    Nθ = 3600,
    N_E = 1000,
    N_t = 650,
)
    m = KerrMetric(1.0, spin)
    x = SVector(0.0, 1000.0, deg2rad(angle), 0.0)
    d = ThinDisc(0.0 , 1000.0)
    model = LampPostModel(h = h)

    # Carter q >= 0 gives b_min >= a*cos(ϑ), so scale r_min with inclination (e.g. ~0.21 at a=1.2, 80°)
    r_min = min(0.5, max(0.15, 0.8 * spin * cos(deg2rad(angle))))
    plane = PolarPlane(GeometricGrid(); Nr = Nr, Nθ = Nθ, r_min = r_min, r_max = 180.0)

    prof_raw = emissivity_profile(m, d, model; n_samples = 20_000)
    # Zero out radii inside the innermost lamppost-illuminated ring so Gradus doesn't clamp ε to peak brightness
    r_cut = first(prof_raw.radii)
    prof = Gradus.RadialDiscProfile(
        vcat(0.0, r_cut - 1e-6, prof_raw.radii),
        vcat(first(prof_raw.t), first(prof_raw.t), prof_raw.t),
        vcat(0.0, 0.0, prof_raw.ε),
    )

    tf = @time lagtransfer(
        m, x, d, model;
        plane = plane,
        callback = domain_upper_hemisphere(),
        n_samples = 2_000,
        verbose = true,
    )
    t0 = continuum_time(m, x, model)

    t, E, f = binflux(
        tf,
        prof;
        N_E = N_E,
        N_t = N_t,
        t0 = t0,
        time_lims = (t0 - 5.0, t0 + 160.0),
        energy_lims = (-0.5, 9.5),
    )

    log_f = fill(NaN, size(f))
    I = isfinite.(f) .& (f .> 0)
    log_f[I] .= log.(f[I])

    heatmap(
        t, E, log_f;
        xlabel = L"\mathrm{Time}\;(GM/c^3)",
        ylabel = L"\mathrm{Energy\; (keV)}",
        title = L"\mathrm{Reverberation:}\; a = %$spin,\; \vartheta = %$(angle)^\circ,\; h = %$(h)\,r_g",
        xlims = (0, 150),
        ylims = (0, 9),
        clims = (-20, 1),
        fontfamily = "Computer Modern",
        framestyle = :box,
        grid = false,
        size = (700, 480),
        dpi = 300,
    )
end

spins = [1.0, 1.41]
for spin in spins
    plt = RenderReverberation(spin, 80.0)
    savefig(plt, joinpath(FIG_DIR, "reverb_noiscobound_lamppost_a$(spin)_i80_h10.png"))
end
