# Wave Energy

The `WaveEnergy` component holds a quasi-steady propagated wave field
(see [Wave fields](../wavefield.md)) in the model state, recomputing it
from evolving bathymetry every `wave_interval` steps. Each facies may
declare an [`EnergyWindow`](../wavefield.md) over near-bed orbital
agitation; the `production_modulator` scales production by the resulting
suitability. Facies *selection* follows automatically through the
`CAFeedback.minimum_production` mechanism — no changes to the cellular
automaton rules.

With `wave_climate = nothing` (the default) every function in this
component is inert.

``` {.julia file=src/Components/WaveEnergy.jl}
@compose module WaveEnergy
@mixin Boxes, TimeIntegration, WaterDepth, FaciesBase

using ..Common
using ..WaterDepth: water_depth
using ...WaveField: PropagatingWaveField
using ...WaveField: EnergyWindow
using ...WaveField: propagate
using ...WaveField: suitability
using GeometryBasics: Vec2
using Unitful
using HDF5

export update_wave_field!, production_modulator

@kwdef struct Input <: AbstractInput
    wave_climate::Union{Nothing,PropagatingWaveField} = nothing
    wave_interval::Int = 1
end

@kwdef struct Facies <: AbstractFacies
    energy_window::Union{Nothing,EnergyWindow} = nothing
end

@kwdef mutable struct State <: AbstractState
    wave_energy::Union{Nothing,Matrix{typeof(1.0u"W/m")}} = nothing
    wave_velocity_field::Union{Nothing,Matrix{Vec2{typeof(1.0u"m/s")}}} = nothing
    wave_shear_field::Union{Nothing,Matrix{Vec2{typeof(1.0u"s^-1")}}} = nothing
    wave_agitation::Union{Nothing,Matrix{typeof(1.0u"m/s")}} = nothing
end

@constructor _initial_state(input)::State[wave_energy, wave_velocity_field, wave_shear_field, wave_agitation] =
    (wave_energy = nothing, wave_velocity_field = nothing,
     wave_shear_field = nothing, wave_agitation = nothing)

"""
    update_wave_field!(input) -> f!

Curried: returns `f!(state)` recomputing the propagated wave maps from
the current bathymetry on the first call and every `wave_interval` steps
thereafter. No-op closure when `wave_climate === nothing`.
"""
function update_wave_field!(input::AbstractInput)
    input.wave_climate === nothing && return _ -> nothing
    wd = water_depth(input)
    wc = input.wave_climate
    box = input.box
    n = max(input.wave_interval, 1)
    return function (state::AbstractState)
        if state.wave_energy === nothing || state.step % n == 0
            f = propagate(box, wc, wd(state))
            state.wave_energy = f.energy
            state.wave_velocity_field = f.velocity
            state.wave_shear_field = f.shear
            state.wave_agitation = f.agitation
        end
        return nothing
    end
end

"""
    production_modulator(input) -> f

Curried: returns `f(state, p)` scaling the production array `p`
(facies × x × y, mutated in place and returned) by each facies'
energy-window suitability at the local agitation. Identity when
`wave_climate === nothing` or no facies has a window.
"""
function production_modulator(input::AbstractInput)
    input.wave_climate === nothing && return (_, p) -> p
    windows = [f.energy_window for f in input.facies]
    all(w -> w === nothing, windows) && return (_, p) -> p
    return function (state::AbstractState, p::AbstractArray)
        agit = state.wave_agitation
        for i in eachindex(IndexCartesian(), agit)
            for (f, w) in pairs(windows)
                p[f, i] *= suitability(w, agit[i])
            end
        end
        return p
    end
end

function write_header(input::AbstractInput, output::AbstractOutput)
    wc = input.wave_climate
    wc === nothing && return
    set_attribute(output, "wave_amplitude",
        [c.amplitude |> in_units_of(u"m") for c in wc.components])
    set_attribute(output, "wave_period",
        [c.period |> in_units_of(u"s") for c in wc.components])
    set_attribute(output, "wave_direction", [c.direction for c in wc.components])
    set_attribute(output, "wave_attenuation",
        [c.attenuation |> in_units_of(u"m^-1") for c in wc.components])
    set_attribute(output, "wave_breaker_index", wc.breaker_index)
    set_attribute(output, "wave_diffraction", wc.diffraction)
end

end
```

## Tests

``` {.julia file=test/Components/WaveEnergySpec.jl}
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
```

## Integration tests

``` {.julia file=test/Models/ALCAPWaveSpec.jl}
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
```
