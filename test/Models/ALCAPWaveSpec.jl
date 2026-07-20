# ~/~ begin <<docs/src/components/wave-energy.md#test/Models/ALCAPWaveSpec.jl>>[init]
module ALCAPWaveSpec

using Test
using Unitful
using CarboKitten
using CarboKitten.Models: ALCAP
using CarboKitten.WaveField: PropagatingWaveField, AiryWaveComponent, EnergyWindow

function wave_input(climate)
    ALCAP.Input(
        tag = "wave-asymmetry",
        box = Box{Coast}(grid_size=(40, 20), phys_scale=150.0u"m"),
        time = TimeProperties(Δt=200.0u"yr", steps=40),
        output = Dict{Symbol,OutputSpec}(),
        ca_interval = 1,
        # nearly-emergent ridge across x ∈ [1500, 2100] m; basin at -15 m
        initial_topography = (x, y) ->
            (1500.0u"m" <= x <= 2100.0u"m") ? 1.0u"m" : -15.0u"m",
        sea_level = t -> 0.0u"m",
        subsidence_rate = 0.0u"m/Myr",
        disintegration_rate = 50.0u"m/Myr",
        insolation = 400.0u"W/m^2",
        sediment_buffer_size = 50,
        depositional_resolution = 0.5u"m",
        wave_climate = climate,
        facies = [ALCAP.Facies(
            viability_range = (0, 25),      # permissive CA: asymmetry must
            activation_range = (0, 25),     # come from the waves alone
            production = ALCAP.Example.FACIES[2].production,
            energy_window = EnergyWindow(
                lo=0.01u"m/s", opt_lo=0.05u"m/s",
                opt_hi=2.0u"m/s", hi=3.0u"m/s"))])
end

@testset "Models/ALCAP wave coupling" begin
    # Backward compatibility: no climate → wave state stays untouched.
    input0 = wave_input(nothing)
    state0 = ALCAP.initial_state(input0)
    step0! = ALCAP.step!(input0)
    for _ in 1:5
        step0!(state0)
    end
    @test state0.wave_energy === nothing

    # Waves from -x: sediment accumulates windward of the ridge,
    # (almost) nothing accumulates in its lee.
    input = wave_input(PropagatingWaveField(components=[
        AiryWaveComponent(amplitude=2.0u"m", period=8.0u"s", direction=0.0)]))
    state = ALCAP.initial_state(input)
    step! = ALCAP.step!(input)
    for _ in 1:40
        step!(state)
    end
    @test state.wave_energy !== nothing
    windward = sum(state.sediment_thickness[1:9, :])
    lee = sum(state.sediment_thickness[16:40, :])
    @test windward > 2 * lee
end

@testset "Models/ALCAP wave-drift transport" begin
    # Submerged shoreface ramp (all wet), single swell from -x, one facies
    # with wave_drift set and NO energy window: isolates transport coupling.
    function drift_input(wave_drift)
        ALCAP.Input(
            tag = "wave-drift",
            box = Box{Coast}(grid_size=(40, 20), phys_scale=150.0u"m"),
            time = TimeProperties(Δt=200.0u"yr", steps=40),
            output = Dict{Symbol,OutputSpec}(),
            ca_interval = 1,
            initial_topography = (x, y) -> -2.0u"m" - 3.0e-3 * x,  # -2 m .. -20 m
            sea_level = t -> 0.0u"m",
            subsidence_rate = 0.0u"m/Myr",
            disintegration_rate = 50.0u"m/Myr",
            insolation = 400.0u"W/m^2",
            sediment_buffer_size = 50,
            depositional_resolution = 0.5u"m",
            wave_climate = PropagatingWaveField(components=[
                AiryWaveComponent(amplitude=2.0u"m", period=8.0u"s", direction=0.0)]),
            facies = [ALCAP.Facies(
                viability_range = (0, 25),
                activation_range = (0, 25),
                production = ALCAP.Example.FACIES[2].production,
                transport_coefficient = 5.0u"m/yr",
                wave_drift = wave_drift)])
    end

    x_com(th) = sum(i * th[i, j] for i in axes(th, 1), j in axes(th, 2)) / sum(th)

    function run40(inp)
        st = ALCAP.initial_state(inp)
        s! = ALCAP.step!(inp)
        for _ in 1:40
            s!(st)
        end
        st
    end

    st0 = run40(drift_input(0.0u"m/yr"))
    st1 = run40(drift_input(0.5u"m/yr"))

    # Regression: wave-driven transport no longer NaNs the active-layer solve.
    @test all(isfinite, ustrip.(u"m", st1.sediment_thickness))
    @test sum(st1.sediment_thickness) > 0.0u"m"
    # Directional: downwind (+x) drift shifts the sediment centre of mass.
    @test x_com(st1.sediment_thickness) > x_com(st0.sediment_thickness)
end

end
# ~/~ end
