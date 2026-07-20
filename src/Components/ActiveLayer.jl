# ~/~ begin <<docs/src/active-layer-transport.md#src/Components/ActiveLayer.jl>>[init]
@compose module ActiveLayer
@mixin WaterDepth, FaciesBase, SedimentBuffer

export disintegrator, transporter, lithification_factor

using ..Common
using CarboKitten.Transport.Advection: transport, advection_coef!, transport_dC!, max_dt
using CarboKitten.Transport.Solvers: runge_kutta_4, forward_euler
using CarboKitten.WaveField: PropagatedField
using Unitful
using GeometryBasics

const default_wave_velocity = _ -> (Vec2(0.0u"m/Myr", 0.0u"m/Myr"), Vec2(0.0u"1/Myr", 0.0u"1/Myr"))

@kwdef struct Facies <: AbstractFacies
    transport_coefficient::typeof(1.0u"m/yr") = 0.0u"m/Myr"
    wave_velocity = default_wave_velocity
    wave_drift::typeof(1.0u"m/yr") = 0.0u"m/Myr"
end

@kwdef mutable struct State <: AbstractState
    active_layer::Array{Amount,3}
end

@kwdef struct Input <: AbstractInput
    intertidal_zone::Height = 0.0u"m"
    disintegration_rate::Rate = 50.0u"m/Myr"
    disintegration_transfer::Function = x -> x
    lithification_time::Union{typeof(1.0u"Myr"),Nothing} = nothing
    transport_solver = Val{:forward_euler}
    transport_substeps = :adaptive
    save_active_layer::Bool = false
end

@constructor _initial_state(input)::State[active_layer] = (
    active_layer = zeros(Amount, n_facies(input), input.box.grid_size...),)

courant_max(::Type{Val{:RK4}}) = 2.0
courant_max(::Type{Val{:forward_euler}}) = 1.0

transport_solver(f, _) = f
transport_solver(::Type{Val{:RK4}}, box) = runge_kutta_4(typeof(1.0u"m"), box)
transport_solver(::Type{Val{:forward_euler}}, _) = forward_euler

function lithification_factor(input::AbstractInput)
    if input.lithification_time === nothing
        return 1.0
    else
        return 1.0 - exp(input.time.Δt * log(1 / 2) / input.lithification_time)
    end
end

# ponytail: hasproperty-based feature probe instead of a trait; fine while
# WaveEnergy is the only optional cross-component coupling.
has_wave_climate(input) =
    hasproperty(input, :wave_climate) && input.wave_climate !== nothing

"""
    effective_wave_velocity(input, state, f)

The wave forcing the transport solver uses for facies `f`.

Without a `wave_climate`, returns the facies' own `wave_velocity` closure
(unchanged legacy behaviour). With a `wave_climate` and a non-zero
`wave_drift`, returns a [`PropagatedField`](@ref) built from the propagated
orbital field cached in `state`: the field's *direction and relative
intensity* are preserved but rescaled so the peak drift speed equals
`f.wave_drift`. This bridges the ~10^13 gap between Airy orbital velocity
(m/s) and the geological transport ODE (m/Myr) — raw m/s velocities blow up
the adaptive Courant step and produce NaN. Facies with `wave_drift == 0`
are not advected by the wave field (production is still modulated via
`production_modulator`).
"""
function effective_wave_velocity(input, state, f)
    has_wave_climate(input) || return f.wave_velocity
    iszero(f.wave_drift) && return default_wave_velocity
    vfield = state.wave_velocity_field
    vfield === nothing && return default_wave_velocity
    # Reference: peak orbital speed in the field, so peak drift == wave_drift.
    u_ref = maximum(sqrt(v[1]^2 + v[2]^2) for v in vfield)
    iszero(u_ref) && return default_wave_velocity
    scale = f.wave_drift / u_ref   # (m/Myr)/(m/s); applied to velocity AND shear
    velocity = [Vec2(scale * v[1], scale * v[2]) for v in vfield]
    shear = [Vec2(scale * s[1], scale * s[2]) for s in state.wave_shear_field]
    return PropagatedField(velocity, shear)
end

function adaptive_transporter(input)
    solver = transport_solver(input.transport_solver, input.box)

    w = water_depth(input)
    box = input.box
    Δt = input.time.Δt  # / input.transport_substeps
    fs = input.facies
    adv = Matrix{Vec2{Rate}}(undef, box.grid_size...)
    rct = Matrix{typeof(1.0u"1/Myr")}(undef, box.grid_size...)
    dC = Matrix{Rate}(undef, box.grid_size...)
    cm = courant_max(input.transport_solver)
    iz = input.intertidal_zone

    return function (state)
        wd = w(state)
        wd .+= iz

        C = state.active_layer
        for (i, f) in pairs(fs)
            advection_coef!(box, f.transport_coefficient,
                effective_wave_velocity(input, state, f), wd, adv, rct)
            m = max_dt(adv, box.phys_scale, cm)
            steps = ceil(Int, Δt / m)

            # @debug "step $(state.step) - transport substeps $(steps)"
            subdt = Δt / steps
            for j in 1:steps
                solver(
                    (C, _) -> transport_dC!(input.box, adv, rct, C, dC),
                    view(C, i, :, :), TimeIntegration.time(input, state), subdt)
            end
        end

        for i in eachindex(C)
            if C[i] < zero(Amount)
                C[i] = zero(Amount)
            elseif isnan(C[i]) || isinf(C[i])
                # solver has returned a bad value, output the physical location and grid position in error message
                err_loc = Tuple(CartesianIndices(C)[i])
                x,y = box_axes(box)
                error("""

                $(C[i]) in the active layer after transport solve at grid cell $(err_loc[2:3]),
                (physical location x = $(x[err_loc[2]]), y = $(y[err_loc[3]])).

                For tips on troubleshooting transport solver issues see https://mindthegap-erc.github.io/CarboKitten.jl/dev/debugging/

                """)
            end
        end
    end
end

"""
    disintegrator(input) -> f!

Prepares the disintegration step. Returns a function `f!(state::State)`. The returned function
modifies the state, popping sediment from the `sediment_buffer` and returns an array of `Amount`.
"""
function disintegrator(input)
    max_h = input.disintegration_rate * input.time.Δt
    w = water_depth(input)
    output = Array{Amount,3}(undef, n_facies(input), input.box.grid_size...)
    depositional_resolution = input.depositional_resolution
    iz = input.intertidal_zone
    tf = input.disintegration_transfer
    pop! = pop_sediment(input)

    return function (state)
        wn = w(state)
        wn .+= iz
        h = min.(max_h, state.sediment_thickness)
        h[wn.<=0.0u"m"] .= 0.0u"m"

        @assert all(h .<= max_h)
        pop!(state, h, output)
        return output
    end
end

"""
    transporter(input::Input) -> f

Prepares the transportation step. Returns a function `f(state::State, active_layer)`,
transporting the active layer, returning a transported `Amount` of sediment.
"""
function transporter(input)
    if has_wave_climate(input)
        input.transport_substeps == :adaptive || error(
            "wave_climate requires transport_substeps = :adaptive " *
            "(got $(input.transport_substeps)): the fixed-substep stencil " *
            "path cannot evaluate a propagated wave field")
        for (i, f) in pairs(input.facies)
            f.wave_velocity === default_wave_velocity ||
                @warn "facies $i: wave_velocity closure is superseded by input.wave_climate"
        end
    end

    if input.transport_substeps == :adaptive
        return adaptive_transporter(input)
    end

    solver = transport_solver(input.transport_solver, input.box)

    w = water_depth(input)
    box = input.box
    Δt = input.time.Δt / input.transport_substeps
    steps = input.transport_substeps
    fs = input.facies
    iz = input.intertidal_zone

    return function (state)
        wd = w(state)
        wd .+= iz

        C = state.active_layer
        for (i, f) in pairs(fs)
            for j in 1:steps
                solver(
                    (C, _) -> transport(
                        input.box, f.transport_coefficient, f.wave_velocity,
                        C, wd),
                    view(C, i, :, :), TimeIntegration.time(input, state), Δt)
            end
        end

        for i in eachindex(C)
            if C[i] < zero(Amount)
                C[i] = zero(Amount)
            elseif isnan(C[i]) || isinf(C[i])
                # solver has returned a bad value, output the physical location and grid position in error message
                err_loc = Tuple(CartesianIndices(C)[i])
                x,y = box_axes(box)
                error("""

                $(C[i]) in the active layer after transport solve at grid cell $(err_loc[2:3]),
                (physical location x = $(x[err_loc[2]]), y = $(y[err_loc[3]])).

                For tips on troubleshooting transport solver issues see https://mindthegap-erc.github.io/CarboKitten.jl/dev/debugging/

                """)

            end
        end
    end
end

function write_header(input::AbstractInput, output::AbstractOutput)
    set_attribute(output, "intertidal_zone", input.intertidal_zone |> in_units_of(u"m"))
    set_attribute(output, "disintegration_rate", input.disintegration_rate |> in_units_of(u"m/Myr"))
    if input.lithification_time !== nothing
        set_attribute(output, "lithification_time", input.lithification_time |> in_units_of(u"Myr"))
    end
end

end
# ~/~ end
