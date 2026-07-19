# ~/~ begin <<docs/src/components/wave-energy.md#test/Components/WaveEnergySpec.jl>>[init]
module WaveEnergySpec

using Test
using Unitful
using CarboKitten.Components: WaveEnergy as WE
using CarboKitten.Components.Common
using CarboKitten.Components.WaterDepth: initial_topography
using CarboKitten.WaveField: PropagatingWaveField, AiryWaveComponent, EnergyWindow

@testset "Components/WaveEnergy" begin
    climate = PropagatingWaveField(components=[
        AiryWaveComponent(amplitude=1.5u"m", period=8.0u"s", direction=0.0)])

    input = WE.Input(
        box = Box{Periodic{2}}(grid_size=(16, 8), phys_scale=150.0u"m"),
        time = TimeProperties(Δt=200.0u"yr", steps=10),
        initial_topography = (x, y) -> -20.0u"m",
        facies = [WE.Facies(energy_window=EnergyWindow(
            lo=0.0u"m/s", opt_lo=0.0u"m/s", opt_hi=10.0u"m/s", hi=11.0u"m/s"))],
        wave_climate = climate)

    state = WE.State(step=0, bathymetry=initial_topography(input))
    @test state.wave_energy === nothing

    WE.update_wave_field!(input)(state)
    @test state.wave_energy !== nothing
    @test all(state.wave_energy .> 0.0u"W/m")
    @test all(state.wave_agitation .> 0.0u"m/s")

    # modulator scales production by suitability (window above is ≡ 1)
    p = ones(Float64, 1, 16, 8)
    WE.production_modulator(input)(state, p)
    @test all(p .≈ 1.0)

    # a closed window kills production
    input2 = WE.Input(
        box = input.box, time = input.time,
        initial_topography = input.initial_topography,
        facies = [WE.Facies(energy_window=EnergyWindow(
            lo=8.0u"m/s", opt_lo=9.0u"m/s", opt_hi=10.0u"m/s", hi=11.0u"m/s"))],
        wave_climate = climate)
    state2 = WE.State(step=0, bathymetry=initial_topography(input2))
    WE.update_wave_field!(input2)(state2)
    p2 = ones(Float64, 1, 16, 8)
    WE.production_modulator(input2)(state2, p2)
    @test all(p2 .== 0.0)

    # inert without a climate
    input3 = WE.Input(
        box = input.box, time = input.time,
        initial_topography = input.initial_topography,
        facies = [WE.Facies()])
    state3 = WE.State(step=0, bathymetry=initial_topography(input3))
    WE.update_wave_field!(input3)(state3)
    @test state3.wave_energy === nothing
    p3 = ones(Float64, 1, 16, 8)
    @test WE.production_modulator(input3)(state3, p3) === p3
end

end
# ~/~ end
