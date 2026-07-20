# ~/~ begin <<docs/src/wavefield.md#src/WaveField.jl>>[init]
module WaveField

using Unitful
using GeometryBasics

export AiryWaveComponent, AiryWaveField, energy_flux, group_velocity, EnergyWindow, suitability,
       PropagatingWaveField, PropagatedField, propagate

# =============================================================================
# Types
# =============================================================================

"""
    AiryWaveComponent(; amplitude, period, direction, phase=0.0, attenuation=0.0u"m^-1")

A single monochromatic wave component:

- `amplitude` — wave height H (crest-to-trough) in meters.
- `period` — wave period T in seconds.
- `direction` — propagation angle θ in radians (0 = +x, π/2 = +y).
- `phase` — phase offset φ₀ in radians.
- `attenuation` — spatial decay coefficient (e.g. for bottom friction).
"""
@kwdef struct AiryWaveComponent
    amplitude::typeof(1.0u"m")       = 1.0u"m"
    period::typeof(1.0u"s")          = 10.0u"s"
    direction::Float64               = 0.0
    phase::Float64                   = 0.0
    attenuation::typeof(1.0u"m^-1")  = 0.0u"m^-1"
end

"""
    AiryWaveField(; components, breaker_index=0.78, gravity=9.81u"m/s^2", density=1025.0u"kg/m^3")

A superposition of `AiryWaveComponent`s. Callable: `wf(water_depth)` returns
`(Vec2{velocity}, Vec2{shear})` compatible with the existing
`Facies.wave_velocity` interface in `Components.ActiveLayer`.

Existing lambda-based wave velocities (including the default no-transport
closure and `v_const`) continue to work — this type is an alternative, not
a replacement.

- `breaker_index` — γ_b for depth-limited breaking (default 0.78).
- `gravity` — gravitational acceleration.
- `density` — water density (for energy flux diagnostics).
"""
@kwdef struct AiryWaveField
    components::Vector{AiryWaveComponent} = AiryWaveComponent[]
    breaker_index::Float64               = 0.78
    gravity::typeof(1.0u"m/s^2")         = 9.81u"m/s^2"
    density::typeof(1.0u"kg/m^3")        = 1025.0u"kg/m^3"
end

# =============================================================================
# Facies energy windows
# =============================================================================

"""
    EnergyWindow(; lo, opt_lo, opt_hi, hi)

Trapezoidal suitability window over near-bed orbital velocity (agitation).
Suitability is 0 at or below `lo`, ramps linearly to 1 at `opt_lo`, stays 1
until `opt_hi`, ramps to 0 at `hi`, and is 0 at or above `hi`.
"""
@kwdef struct EnergyWindow
    lo::typeof(1.0u"m/s")
    opt_lo::typeof(1.0u"m/s")
    opt_hi::typeof(1.0u"m/s")
    hi::typeof(1.0u"m/s")
end

"""
    suitability(window, agitation) -> Float64

Evaluate an `EnergyWindow` at the given agitation. `window === nothing`
means "no preference" and always returns 1.0.
"""
suitability(::Nothing, u) = 1.0

function suitability(w::EnergyWindow, u)
    (u <= w.lo || u >= w.hi) && return 0.0
    u < w.opt_lo && return (u - w.lo) / (w.opt_lo - w.lo)
    u > w.opt_hi && return (w.hi - u) / (w.hi - w.opt_hi)
    return 1.0
end

# =============================================================================
# Dispersion relation
# =============================================================================

"""
    solve_dispersion(ω, h, g; tol, maxiter) -> k

Solve ω² = g k tanh(k h) for wave number k using Newton–Raphson iteration,
starting from the deep-water approximation k₀ = ω²/g. All arguments are
plain Float64 in SI units.
"""
function solve_dispersion(ω::Float64, h::Float64, g::Float64;
                          tol::Float64=1e-8, maxiter::Int=50)
    h <= 0.0 && return 0.0
    k = ω^2 / g                        # deep-water initial guess
    for _ in 1:maxiter
        kh = k * h
        th = tanh(kh)
        f  = ω^2 - g * k * th
        df = -g * (th + k * h * (1.0 - th^2))
        abs(df) < 1e-30 && break
        dk = -f / df
        k += dk
        abs(dk) < tol * abs(k) && break
    end
    return max(k, 0.0)
end

# =============================================================================
# Per-component orbital velocity (all SI, no units)
# =============================================================================

"""
    _orbital_velocity(H, T, k, h, γ_b) -> (u_b, H_eff)

Near-bed orbital velocity amplitude and depth-limited wave height.
All arguments in SI (m, s), returns (m/s, m).
"""
function _orbital_velocity(H::Float64, T::Float64, k::Float64, h::Float64, γ_b::Float64)
    h <= 0.0 && return (0.0, 0.0)

    # Depth-limited breaking
    H_eff = min(H, γ_b * h)

    # u_b = π H / (T sinh(kh))
    kh = k * h
    sh = sinh(max(kh, 1e-10))
    u_b = π * H_eff / (T * sh)

    return (u_b, H_eff)
end

# =============================================================================
# Energy-flux marching (propagating wave field, SI internals)
# =============================================================================

"Group velocity c·n from linear theory, SI floats."
function group_velocity_si(ω::Float64, k::Float64, h::Float64)
    k <= 0.0 && return 0.0
    kh = k * h
    return (ω / k) * 0.5 * (1.0 + 2kh / sinh(max(2kh, 1e-10)))
end

"Energy flux per unit crest length E = ρ g H² c_g / 8, SI floats."
function energy_flux_si(H::Float64, ω::Float64, h::Float64, g::Float64, ρ::Float64)
    h <= 0.0 && return 0.0
    k = solve_dispersion(ω, h, g)
    return ρ * g * H^2 * group_velocity_si(ω, k, h) / 8.0
end

"""
    local_wave(f_in, h, ω, T, γ_b, a, dx, g, ρ) -> (f_out, u_b)

Process one cell of the march: recover wave height from incoming flux
(shoaling), apply depth-limited breaking as dissipation, bottom friction
over one cell length, and return outgoing flux and near-bed orbital
velocity amplitude. Subaerial cells (h ≤ 0) absorb everything.
"""
function local_wave(f_in::Float64, h::Float64, ω::Float64, T::Float64,
                    γ_b::Float64, a::Float64, dx::Float64, g::Float64, ρ::Float64)
    h <= 0.0 && return (0.0, 0.0)
    k = solve_dispersion(ω, h, g)
    cg = group_velocity_si(ω, k, h)
    cg <= 0.0 && return (0.0, 0.0)
    H = sqrt(max(8.0 * f_in / (ρ * g * cg), 0.0))     # shoaling
    H_eff = min(H, γ_b * h)                            # breaking dissipation
    f_out = (ρ * g * H_eff^2 * cg / 8.0) * exp(-2.0 * a * dx)  # friction
    u_b = π * H_eff / (T * sinh(max(k * h, 1e-10)))
    return (f_out, u_b)
end

"3-point lateral smoothing [d, 1-2d, d]; stands in for diffraction."
function smooth_line!(F::AbstractVector{Float64}, d::Float64)
    n = length(F)
    n < 3 && return
    prev = F[1]
    for j in 2:n-1
        cur = F[j]
        F[j] = d * prev + (1.0 - 2.0d) * cur + d * F[j+1]
        prev = cur
    end
end

"""
    march_component(comp, h, dx, γ_b, diffraction, g, ρ) -> (F, u_b, Fin)

March one wave component's energy flux across the depth grid `h` [m].
Returns outgoing flux `F` [W/m], near-bed orbital velocity `u_b` [m/s],
and incoming flux `Fin` [W/m] (kept for the shear computation).
"""
function march_component(comp::AiryWaveComponent, h::Matrix{Float64}, dx::Float64,
                         γ_b::Float64, diffraction::Float64, g::Float64, ρ::Float64)
    cx, cy = cos(comp.direction), sin(comp.direction)
    if abs(cy) > abs(cx)
        # flip axes so the dominant travel direction is the first index;
        # direction components swap under transposition
        F, u_b, Fin = march_dominant_x(comp, permutedims(h), dx, cy, cx, γ_b, diffraction, g, ρ)
        return permutedims(F), permutedims(u_b), permutedims(Fin)
    end
    return march_dominant_x(comp, h, dx, cx, cy, γ_b, diffraction, g, ρ)
end

function march_dominant_x(comp::AiryWaveComponent, h::Matrix{Float64}, dx::Float64,
                          cx::Float64, cy::Float64,
                          γ_b::Float64, diffraction::Float64, g::Float64, ρ::Float64)
    T = ustrip(u"s", comp.period)
    H₀ = ustrip(u"m", comp.amplitude)
    a = ustrip(u"m^-1", comp.attenuation)
    ω = 2π / T

    (nx, ny) = size(h)
    F = zeros(nx, ny)
    Fin = zeros(nx, ny)
    u_b = zeros(nx, ny)

    wx = abs(cx) / (abs(cx) + abs(cy))
    wy = 1.0 - wx
    si = cx >= 0.0 ? 1 : -1
    sj = cy >= 0.0 ? 1 : -1

    boundary_flux(hd) = energy_flux_si(H₀, ω, hd, g, ρ)

    for i in (si > 0 ? (1:nx) : (nx:-1:1))
        for j in (sj > 0 ? (1:ny) : (ny:-1:1))
            iu, ju = i - si, j - sj
            Fx = 1 <= iu <= nx ? F[iu, j] : boundary_flux(h[i, j])
            Fy = wy == 0.0 ? 0.0 :
                 (1 <= ju <= ny ? F[i, ju] : boundary_flux(h[i, j]))
            f_in = wx * Fx + wy * Fy
            Fin[i, j] = f_in
            F[i, j], u_b[i, j] = local_wave(f_in, h[i, j], ω, T, γ_b, a, dx, g, ρ)
        end
        # ponytail: smoothing runs along the second axis, which is only exactly
        # cross-wave for axis-aligned travel; good enough as a diffraction
        # stand-in, replace with a directional-spectrum solver if it matters.
        if diffraction > 0.0
            smooth_line!(view(F, i, :), diffraction)
        end
    end
    return F, u_b, Fin
end

# =============================================================================
# Velocity vector at a given depth (SI, no units)
# =============================================================================

function _velocity_si(wf::AiryWaveField, h::Float64)
    g  = ustrip(u"m/s^2", wf.gravity)
    γ_b = wf.breaker_index
    vx = 0.0
    vy = 0.0

    for comp in wf.components
        H  = ustrip(u"m", comp.amplitude)
        T  = ustrip(u"s", comp.period)
        ω  = 2π / T
        k  = solve_dispersion(ω, h, g)
        u_b, _ = _orbital_velocity(H, T, k, h, γ_b)

        vx += u_b * cos(comp.direction)
        vy += u_b * sin(comp.direction)
    end

    return (vx, vy)
end

# =============================================================================
# Callable interface: (::AiryWaveField)(water_depth) -> (Vec2, Vec2)
# =============================================================================

"""
    (wf::AiryWaveField)(water_depth)

Evaluate the wave field at `water_depth`. Returns
`(velocity::Vec2, shear::Vec2)` in units of m/s and 1/s respectively,
compatible with the `Facies.wave_velocity` interface.

Velocity is the vector sum of near-bed orbital velocity amplitudes directed
along each component's propagation direction. Shear is d(velocity)/d(depth),
computed by central finite differences.
"""
function (wf::AiryWaveField)(water_depth)
    h = ustrip(u"m", water_depth)

    vx, vy = _velocity_si(wf, h)

    # Shear = dv/dh via central differences
    δ = max(abs(h) * 1e-4, 1e-4)
    vx_p, vy_p = _velocity_si(wf, h + δ)
    vx_m, vy_m = _velocity_si(wf, max(0.0, h - δ))
    sx = (vx_p - vx_m) / (2δ)
    sy = (vy_p - vy_m) / (2δ)

    return (Vec2(vx * u"m/s", vy * u"m/s"),
            Vec2(sx * u"s^-1", sy * u"s^-1"))
end

# =============================================================================
# Diagnostics: group velocity and energy flux
# =============================================================================

"""
    group_velocity(comp, h, g) -> c_g  [m/s]

Group velocity from linear theory: c_g = c · n where
n = ½(1 + 2kh / sinh(2kh)) and c = ω/k.
"""
function group_velocity(comp::AiryWaveComponent, h_m::Float64, g::Float64)
    T  = ustrip(u"s", comp.period)
    ω  = 2π / T
    k  = solve_dispersion(ω, h_m, g)
    k <= 0.0 && return 0.0
    kh = k * h_m
    c  = ω / k
    n  = 0.5 * (1.0 + 2kh / sinh(max(2kh, 1e-10)))
    return c * n
end

"""
    energy_flux(wf::AiryWaveField, water_depth) -> E  [W/m]

Total wave energy flux per unit crest length from all components:
E = Σ (1/8) ρ g H_eff² c_g
"""
function energy_flux(wf::AiryWaveField, water_depth)
    h  = ustrip(u"m", water_depth)
    g  = ustrip(u"m/s^2", wf.gravity)
    ρ  = ustrip(u"kg/m^3", wf.density)
    γ_b = wf.breaker_index

    E = 0.0
    for comp in wf.components
        H  = ustrip(u"m", comp.amplitude)
        T  = ustrip(u"s", comp.period)
        ω  = 2π / T
        k  = solve_dispersion(ω, h, g)
        _, H_eff = _orbital_velocity(H, T, k, h, γ_b)
        c_g = group_velocity(comp, h, g)
        E += (1.0 / 8.0) * ρ * g * H_eff^2 * c_g
    end
    return E * u"W/m"
end

# =============================================================================
# Propagating wave field: PropagatingWaveField, PropagatedField, propagate
# =============================================================================

"""
    PropagatingWaveField(; components, breaker_index=0.78, diffraction=0.05,
                         gravity=9.81u"m/s^2", density=1025.0u"kg/m^3")

A wave climate that is *propagated* across the grid by [`propagate`](@ref),
as opposed to the pointwise [`AiryWaveField`](@ref). `diffraction ∈ [0, 0.5)`
controls lateral smoothing of shadow zones (0 disables).
"""
@kwdef struct PropagatingWaveField
    components::Vector{AiryWaveComponent} = AiryWaveComponent[]
    breaker_index::Float64               = 0.78
    diffraction::Float64                 = 0.05
    gravity::typeof(1.0u"m/s^2")         = 9.81u"m/s^2"
    density::typeof(1.0u"kg/m^3")        = 1025.0u"kg/m^3"
end

"""
    PropagatedField(velocity, shear)

Transport-ready drift maps consumed by the advection solver in place of a
pointwise `wave_velocity` closure. Unlike the raw m/s orbital field returned
by [`propagate`](@ref), `velocity` (m/Myr) and `shear` (1/Myr) are already
rescaled to geological transport units — see `effective_wave_velocity` in the
`ActiveLayer` component, which builds this from a facies' `wave_drift`.
"""
struct PropagatedField
    velocity::Matrix{Vec2{typeof(1.0u"m/Myr")}}
    shear::Matrix{Vec2{typeof(1.0u"Myr^-1")}}
end

"d(u_b)/dh at fixed incoming flux, by central differences (SI floats)."
function shear_at(f_in::Float64, h::Float64, ω::Float64, T::Float64,
                  γ_b::Float64, a::Float64, dx::Float64, g::Float64, ρ::Float64)
    δ = max(abs(h) * 1e-4, 1e-4)
    _, up = local_wave(f_in, h + δ, ω, T, γ_b, a, dx, g, ρ)
    _, um = local_wave(f_in, max(0.0, h - δ), ω, T, γ_b, a, dx, g, ρ)
    return (up - um) / (2δ)
end

"""
    propagate(box, wf::PropagatingWaveField, water_depth) ->
        (energy, velocity, shear, agitation)

March every component of `wf` across the grid and superpose. `energy` is
total flux [W/m]; `velocity`/`shear` are vector sums (transport advects
along the net direction); `agitation` is the *scalar* sum of orbital
velocity amplitudes — opposing swells agitate, they don't cancel.
"""
function propagate(box, wf::PropagatingWaveField, water_depth::AbstractMatrix)
    g = ustrip(u"m/s^2", wf.gravity)
    ρ = ustrip(u"kg/m^3", wf.density)
    dx = ustrip(u"m", box.phys_scale)
    h = Float64[max(ustrip(u"m", w), 0.0) for w in water_depth]

    energy = zeros(size(h))
    vx = zeros(size(h)); vy = zeros(size(h))
    shx = zeros(size(h)); shy = zeros(size(h))
    agitation = zeros(size(h))

    for comp in wf.components
        F, u_b, Fin = march_component(comp, h, dx, wf.breaker_index, wf.diffraction, g, ρ)
        T = ustrip(u"s", comp.period)
        a = ustrip(u"m^-1", comp.attenuation)
        ω = 2π / T
        dcx, dcy = cos(comp.direction), sin(comp.direction)
        for i in eachindex(h)
            energy[i] += F[i]
            agitation[i] += u_b[i]
            vx[i] += u_b[i] * dcx
            vy[i] += u_b[i] * dcy
            s = shear_at(Fin[i], h[i], ω, T, wf.breaker_index, a, dx, g, ρ)
            shx[i] += s * dcx
            shy[i] += s * dcy
        end
    end

    return (energy = energy .* u"W/m",
            velocity = [Vec2(vx[i] * u"m/s", vy[i] * u"m/s") for i in CartesianIndices(h)],
            shear = [Vec2(shx[i] * u"s^-1", shy[i] * u"s^-1") for i in CartesianIndices(h)],
            agitation = agitation .* u"m/s")
end

end
# ~/~ end
