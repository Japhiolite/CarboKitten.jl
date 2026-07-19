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

end
