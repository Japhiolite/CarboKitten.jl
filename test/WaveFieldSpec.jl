module WaveFieldSpec

using Test
using Unitful
using CarboKitten.WaveField: EnergyWindow, suitability

@testset "WaveField/EnergyWindow" begin
    w = EnergyWindow(lo=0.1u"m/s", opt_lo=0.2u"m/s", opt_hi=0.8u"m/s", hi=1.2u"m/s")
    @test suitability(nothing, 0.5u"m/s") == 1.0
    @test suitability(nothing, 99.0u"m/s") == 1.0
    @test suitability(w, 0.05u"m/s") == 0.0
    @test suitability(w, 0.1u"m/s") == 0.0     # boundary is outside
    @test suitability(w, 0.15u"m/s") ≈ 0.5     # rising ramp midpoint
    @test suitability(w, 0.5u"m/s") == 1.0     # plateau
    @test suitability(w, 1.0u"m/s") ≈ 0.5     # falling ramp midpoint
    @test suitability(w, 1.3u"m/s") == 0.0
    # degenerate (step-shaped) window: lo == opt_lo, opt_hi == hi
    s = EnergyWindow(lo=0.1u"m/s", opt_lo=0.1u"m/s", opt_hi=0.8u"m/s", hi=0.8u"m/s")
    @test suitability(s, 0.09u"m/s") == 0.0
    @test suitability(s, 0.5u"m/s") == 1.0
    @test suitability(s, 0.81u"m/s") == 0.0
end

using CarboKitten.WaveField: AiryWaveComponent, march_component, energy_flux_si, solve_dispersion, group_velocity_si

@testset "WaveField/march conservation and shoaling" begin
    g, ρ = 9.81, 1025.0
    comp = AiryWaveComponent(amplitude=1.5u"m", period=8.0u"s", direction=0.0)

    # Conservation: uniform deep water, no attenuation, no breaking.
    # H (hence F) must equal the boundary value everywhere, any direction.
    h = fill(100.0, 20, 12)
    F0 = energy_flux_si(1.5, 2π / 8.0, 100.0, g, ρ)
    for θ in (0.0, π/2, π, -π/4)
        c = AiryWaveComponent(amplitude=1.5u"m", period=8.0u"s", direction=θ)
        F, u_b, _ = march_component(c, h, 150.0, 0.78, 0.0, g, ρ)
        @test all(isapprox.(F, F0; rtol=1e-6))
    end

    # Subaerial absorption: a dry cell has zero flux and zero velocity.
    h2 = fill(100.0, 20, 12); h2[10, 6] = 0.0
    F, u_b, _ = march_component(comp, h2, 150.0, 0.78, 0.0, g, ρ)
    @test F[10, 6] == 0.0
    @test u_b[10, 6] == 0.0

    # Shoaling on a 1-D ramp: H grows as group velocity falls,
    # H(i)/H0 == sqrt(cg(boundary)/cg(i)) while below breaking.
    ω = 2π / 8.0
    hramp = repeat(range(50.0, 8.0; length=30), 1, 4)
    Fr, _, _ = march_component(comp, hramp, 150.0, 0.78, 0.0, g, ρ)
    cg(h) = group_velocity_si(ω, solve_dispersion(ω, h, g), h)
    H(F, h) = sqrt(8.0 * F / (ρ * g * cg(h)))
    for i in (10, 20, 30)
        expected = 1.5 * sqrt(cg(hramp[1, 1]) / cg(hramp[i, 1]))
        @test H(Fr[i, 1], hramp[i, 1]) ≈ expected rtol = 1e-6
    end
end

@testset "WaveField/march breaking, friction, sheltering" begin
    g, ρ = 9.81, 1025.0
    ω = 2π / 8.0
    comp = AiryWaveComponent(amplitude=1.5u"m", period=8.0u"s", direction=0.0)

    # Breaking: in uniformly 1 m of water, H_eff = 0.78 m everywhere.
    h = fill(1.0, 10, 4)
    F, u_b, _ = march_component(comp, h, 150.0, 0.78, 0.0, g, ρ)
    cg1 = group_velocity_si(ω, solve_dispersion(ω, 1.0, g), 1.0)
    @test all(isapprox.(F, ρ * g * 0.78^2 * cg1 / 8.0; rtol=1e-6))

    # Friction: uniform depth, attenuation a; flux ratio between
    # neighboring columns is exp(-2 a dx).
    ca = AiryWaveComponent(amplitude=1.5u"m", period=8.0u"s", direction=0.0,
                           attenuation=1e-4u"m^-1")
    h2 = fill(50.0, 10, 4)
    F2, _, _ = march_component(ca, h2, 150.0, 0.78, 0.0, g, ρ)
    @test F2[5, 2] / F2[4, 2] ≈ exp(-2.0 * 1e-4 * 150.0) rtol = 1e-9

    # Sheltering: an emergent barrier wall casts a zero-energy shadow
    # when diffraction is off ...
    h3 = fill(30.0, 30, 21)
    h3[10, :] .= 0.0                       # full barrier
    F3, _, _ = march_component(comp, h3, 150.0, 0.78, 0.0, g, ρ)
    @test all(F3[11:end, :] .== 0.0)
    @test all(F3[1:9, :] .> 0.0)

    # ... and a partial barrier with diffraction > 0 lets energy bleed
    # into the shadow: nonzero but well below the exposed value.
    h4 = fill(30.0, 30, 21)
    h4[10, 6:16] .= 0.0                    # barrier with open flanks
    F4, _, _ = march_component(comp, h4, 150.0, 0.78, 0.1, g, ρ)
    @test F4[20, 11] > 0.0
    @test F4[20, 11] < 0.5 * F4[5, 11]
end

end
