# Scratchpad for testing the covariant radiative transfer
include(joinpath(@__DIR__, "..", "..", "src", "common.jl"))

# Gradus v0.4.32 bugfix: support single AbstractAccretionGeometry in RadiativeTransferIntegrationParameters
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

# Simple optically thin, geometrically slim disc (no surface callbacks -> no missed-exit glitches)
struct SlimDisc{T} <: AbstractAccretionDisc{T}
    r_in::T
    r_out::T
    h_over_r::T
end
Gradus.is_finite_disc(::Type{<:SlimDisc}) = false

# Safe Keplerian 4-velocity (clamped at r_in so plunging_fourvelocity is never called inside ISCO)
Gradus.fluid_velocity(m::AbstractMetric, d::SlimDisc, x, r_isco, λ) =
    Gradus.CircularOrbits.fourvelocity(m, max(x[2] * sin(x[3]), d.r_in))

# Optically thin (α_ν = 0 by default) with simple geometric bounds
function Gradus.emissivity_coefficient(::AbstractMetric, d::SlimDisc, x, ν)
    ρ = x[2] * sin(x[3])
    z = abs(x[2] * cos(x[3]))
    (d.r_in <= ρ <= d.r_out && z <= d.h_over_r * ρ) ? 0.1 : 0.0
end

function radiativetranser(spin, angle)
# metric and metric parameters
m = KerrMetric(M = 1.0, a = spin)
# observer position
x = SVector(0.0, 1000.0, deg2rad(angle), 0.0)
# accretion disc: stops at ISCO, outer radius 30, slim scale height H/R = 0.1
d = SlimDisc(Gradus.isco(m), 30.0, 0.1)

# define point function which reads the auxiliary variable
# which is contextually the intensity
pf = PointFunction((m, gp, t) -> gp.aux[1])

a, b, img = @time rendergeodesics(
    m,
    x,
    d,
    # maximum integration time
    2000.0,
    verbose = true,
    pf = pf,
    # instruct the integrator to solve the covariant radiative transfer equation
    αlims = (-7, 7),
    βlims = (-5, 5),
    trace = Gradus.TraceRadiativeTransfer(I₀ = 0.0),
)

p = heatmap(a, b, img, aspect_ratio = 1, xlabel = "α", ylabel = "β";
title = "Covariant Radiative Transfer (spin = $spin, angle = $angle °)"
)
display(p)
savefig(p, "zoom_covariant_radiative_transfer_a$(spin)_θ$(angle).png")
end

spins = [1.002, 1.2]
angles = [80.0, 60.0]

for spin in spins
    for angle in angles
        radiativetranser(spin, angle)
    end
end
