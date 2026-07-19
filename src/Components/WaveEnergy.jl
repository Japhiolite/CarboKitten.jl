# ~/~ begin <<docs/src/components/wave-energy.md#src/Components/WaveEnergy.jl>>[init]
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
# ~/~ end
