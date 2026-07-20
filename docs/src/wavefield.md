# Wave Field

The `WaveField` module extends CarboKitten's wave transport with physically consistent wave dynamics based on linear (Airy) wave theory. It provides a callable `AiryWaveField` struct that plugs directly into the existing `Facies.wave_velocity` interface — no changes to the transport solver or active layer code are required.

## Motivation

The original transport module represents wave action through a single depth-dependent velocity function `wave_velocity(h) -> (velocity, shear)`. While flexible, this approach requires the user to hand-craft a closure for each scenario. The `AiryWaveField` type automates this by computing physically consistent near-bed orbital velocities from standard wave parameters (amplitude, period, direction).

## Linear wave theory

Each wave component is defined by amplitude $H$, period $T$, propagation direction $\theta$, phase offset $\varphi_0$, and a base attenuation coefficient.

### Dispersion relation

Wavelength is computed dynamically at each grid cell using the full dispersion relation:

$$\omega^2 = g k \tanh(k h)$$

where $\omega = 2\pi/T$ is angular frequency, $k$ is wave number, $g$ is gravitational acceleration, and $h$ is local water depth. The equation is solved numerically using a Newton–Raphson iteration with the deep-water approximation $k_0 = \omega^2/g$ as initial guess. This formulation ensures correct behavior across deep, intermediate, and shallow water regimes.

### Depth-limited breaking

To prevent unrealistic growth in shallow water, wave height is limited by a breaker index formulation (McCowan criterion):

$$H_{\mathrm{eff}} = \min(H, \gamma_b \cdot h)$$

with $\gamma_b = 0.78$ by default, corresponding to the classical shallow-water breaking index. This prevents wave heights from exceeding approximately 78% of local water depth.

### Near-bed orbital velocity

The near-bed orbital velocity amplitude is:

$$u_b = \frac{\pi H_{\mathrm{eff}}}{T \sinh(k h)}$$

This expression decays rapidly with depth and approaches deep-water behavior for large $kh$.

![Near-bed orbital velocity vs depth](./fig/velocity_combination.png)

### Multi-directional superposition

Multiple wave components can be superposed. The total near-bed velocity vector is:

$$\mathbf{v} = \sum_i u_{b,i} \, \hat{\mathbf{d}}_i$$

where $\hat{\mathbf{d}}_i = (\cos\theta_i, \sin\theta_i)$ is the propagation direction of component $i$.

![Components combination](./fig/components_superimposition.png)
![Velocity combination](./fig/velocity_superimposition.png)

### Energy flux

Wave energy flux per unit crest length is:

$$E = \frac{1}{8} \rho g H_{\mathrm{eff}}^2 \, c_g$$

where group velocity $c_g = c \cdot n$ with phase velocity $c = \omega/k$ and the group velocity factor:

$$n = \frac{1}{2}\left(1 + \frac{2kh}{\sinh 2kh}\right)$$

## Usage

The `AiryWaveField` is a drop-in replacement for the lambda-based `wave_velocity` closures. Existing closures (including the default no-transport and `v_const`) continue to work unchanged.

    using CarboKitten.WaveField: AiryWaveField, AiryWaveComponent

    # Single dominant swell from the west
    wf = AiryWaveField(components=[
        AiryWaveComponent(amplitude=1.5u"m", period=8.0u"s", direction=0.0),
    ])

    # Multi-directional sea state
    wf = AiryWaveField(components=[
        AiryWaveComponent(amplitude=1.5u"m", period=8.0u"s", direction=0.0),
        AiryWaveComponent(amplitude=0.5u"m", period=5.0u"s", direction=π/4),
    ], breaker_index=0.78)

    # Plug into a facies definition
    facies = ALCAP.Facies(
        wave_velocity = wf,
        transport_coefficient = 50.0u"m/yr",
        ...)

## Backward compatibility

The `Facies.wave_velocity` field accepts any callable with signature `water_depth -> (Vec2{velocity}, Vec2{shear})`. The existing lambda-based closures and `v_const` helpers satisfy this interface. `AiryWaveField` is simply a new callable that also satisfies it. No existing code changes, no dispatch ambiguity, no type constraints broken.

## Propagating wave field

The pointwise `AiryWaveField` maps *local* water depth to a near-bed orbital
velocity, so a cell in the lee of a reef receives exactly the wave energy its
own depth implies — a sheltered back-reef lagoon and an exposed fore-reef at
equal depth come out identical. Carbonate factories are energy-zoned, not
merely depth-zoned: reef framework wants persistent agitation, ooid shoals
want moderate energy, lagoonal mud wants shelter. To let that zonation
*emerge* from bathymetry, `PropagatingWaveField` marches wave energy across the
grid instead of evaluating it pointwise.

`propagate(box, wf, water_depth)` sweeps the grid once per component in the
propagation direction. Each cell draws its incoming energy flux from an
upwind-weighted blend of its two up-wave neighbours; cells on the up-wave edge
receive the deep-water boundary flux `⅛ρg H₀² c_g`. Shoaling is implicit in
the flux form — local wave height is recovered as `H = √(8F / ρg c_g)`, growing
as the group velocity `c_g` drops into shallow water. Breaking enters as
*dissipation*: where `H` would exceed `γ_b·h` (McCowan, `breaker_index` ≈ 0.78)
the surplus flux is stripped from the march, so a reef crest depletes the
energy reaching the lagoon behind it — this is the sheltering mechanism. Bottom
friction attenuates flux per cell through the component's `attenuation`, and
the `diffraction` knob laterally smooths each cross-wave line so shadow zones
fill in progressively down-wave (`0` disables).

Components superpose by physical quantity: fluxes add into `energy`;
orbital-velocity *vectors* add into `velocity` (transport advects along the net
direction); scalar amplitudes add into `agitation` — two opposing swells
agitate the bed rather than cancel, and `agitation` is the metric facies
suitability sees.

The propagated field couples into the model in two per-facies ways, both inert
by default:

- **Production / facies survival** via an `EnergyWindow`: a trapezoid over
  local `agitation` that scales a facies' production. Together with the
  existing production feedback, a reef window survives only on agitated
  margins and a mud window only in shelter — with no change to the CA rules.
- **Transport** via a per-facies `wave_drift` (m/yr, like
  `transport_coefficient`). The propagated orbital field (m/s) is far too large
  for the geological transport solver (m/Myr), so `wave_drift` rescales the
  field's direction and relative intensity to a drift velocity whose peak
  equals `wave_drift`. Facies with `wave_drift = 0` are transported by
  diffusion alone.

    using CarboKitten.WaveField: PropagatingWaveField, AiryWaveComponent, EnergyWindow

    climate = PropagatingWaveField(components=[
        AiryWaveComponent(amplitude=2.0u"m", period=8.0u"s", direction=0.0)])

    facies = ALCAP.Facies(
        # ... production, CA ranges ...
        energy_window = EnergyWindow(
            lo=0.05u"m/s", opt_lo=0.2u"m/s", opt_hi=3.0u"m/s", hi=4.0u"m/s"),
        wave_drift = 0.2u"m/yr")

Setting `wave_climate = nothing` (the default) reproduces the pointwise
behaviour exactly.

## Implementation

``` {.julia file=src/WaveField.jl}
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
```

## Tests

```{.julia .task file=examples/wavefield/airy_test.jl}
module AiryTest

using Unitful
using CarboKitten
using CarboKitten.WaveField: AiryWaveField, AiryWaveComponent, energy_flux

# ── 1. Basic sanity: single swell ──────────────────────────────────────

wf = AiryWaveField(components=[
    AiryWaveComponent(amplitude=1.5u"m", period=8.0u"s", direction=0.0),
])

# Evaluate at several depths
for h in [5.0, 10.0, 20.0, 50.0, 100.0]
    v, s = wf(h * u"m")
    E = energy_flux(wf, h * u"m")
    println("h=$(h)m  v=$(v)  shear=$(s)  E=$(E)")
end

# ── 2. Verify breaking: velocity should plateau in very shallow water ──

v_deep, _  = wf(50.0u"m")
v_shallow, _ = wf(0.5u"m")
println("\nDeep velocity: $(v_deep)")
println("Shallow velocity (depth-limited): $(v_shallow)")

# ── 3. Multi-directional sea state ─────────────────────────────────────

wf2 = AiryWaveField(components=[
    AiryWaveComponent(amplitude=1.5u"m", period=8.0u"s", direction=0.0),
    AiryWaveComponent(amplitude=0.5u"m", period=5.0u"s", direction=π/4),
    AiryWaveComponent(amplitude=0.3u"m", period=12.0u"s", direction=-π/6),
])

v, s = wf2(10.0u"m")
println("\nMulti-directional at 10m: v=$(v)  shear=$(s)")

# ── 4. Plug into ALCAP facies (backward compat demo) ───────────────────

input = ALCAP.Input(
    tag = "airy-wave-test",
    box = Box{Coast}(grid_size=(50, 25), phys_scale=150.0u"m"),
    time = TimeProperties(Δt=0.0002u"Myr", steps=1000),
    output = Dict(
        :profile => OutputSpec(slice=(:, 13), write_interval=1)),
    ca_interval = 1,
    initial_topography = (x, y) -> -x / 300.0,
    sea_level = t -> 4.0u"m" * sin(2π * t / 0.2u"Myr"),
    subsidence_rate = 50.0u"m/Myr",
    disintegration_rate = 50.0u"m/Myr",
    lithification_time = 100.0u"yr",
    insolation = 400.0u"W/m^2",
    sediment_buffer_size = 50,
    depositional_resolution = 0.5u"m",
    facies = [ALCAP.Facies(
        viability_range = (4, 10),
        activation_range = (6, 10),
        production = ALCAP.Example.FACIES[1].production,
        transport_coefficient = 50.0u"m/yr",
        wave_velocity = wf,
        name = "airy-swell")])

mkpath("data/output")
run_model(Model{ALCAP}, input, "data/output/airy-wave-test.h5")
println("\nModel run complete → data/output/airy-wave-test.h5")

end
```

## Unit tests

``` {.julia file=test/WaveFieldSpec.jl}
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
using GeometryBasics: Vec2
using CarboKitten.WaveField: PropagatingWaveField, PropagatedField, propagate
using CarboKitten: Box, Periodic
using CarboKitten.Transport.Advection: advection_coef!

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

@testset "WaveField/propagate superposition" begin
    box = Box{Periodic{2}}(grid_size=(20, 10), phys_scale=150.0u"m")
    wd = fill(10.0u"m", 20, 10)

    # Two identical opposing swells: agitation adds, velocity cancels.
    wf = PropagatingWaveField(components=[
            AiryWaveComponent(amplitude=1.0u"m", period=8.0u"s", direction=0.0),
            AiryWaveComponent(amplitude=1.0u"m", period=8.0u"s", direction=Float64(π))],
        diffraction=0.0)
    f = propagate(box, wf, wd)
    i = CartesianIndex(10, 5)
    @test f.agitation[i] > 0.05u"m/s"
    @test abs(f.velocity[i][1]) < 1e-6u"m/s"
    @test abs(f.velocity[i][2]) < 1e-6u"m/s"

    # Single swell: agitation equals |velocity|, energy positive.
    wf1 = PropagatingWaveField(components=[
        AiryWaveComponent(amplitude=1.0u"m", period=8.0u"s", direction=0.0)])
    f1 = propagate(box, wf1, wd)
    @test f1.agitation[i] ≈ abs(f1.velocity[i][1]) rtol = 1e-6
    @test f1.energy[i] > 0.0u"W/m"
    # Shear is finite and negative-x-ish (velocity decays with depth)
    @test isfinite(ustrip(u"s^-1", f1.shear[i][1]))
end

@testset "Advection/wave_at dispatch" begin
    box = Box{Periodic{2}}(grid_size=(8, 8), phys_scale=100.0u"m")
    wd = [10.0u"m" + 0.1u"m" * i for i in 1:8, j in 1:8]
    v = Vec2(0.1u"m/Myr", 0.05u"m/Myr")
    s = Vec2(0.001u"Myr^-1", 0.0u"Myr^-1")
    pf = PropagatedField(fill(v, 8, 8), fill(s, 8, 8))
    closure = _ -> (v, s)

    Rate = typeof(1.0u"m/Myr")
    adv1 = Matrix{Vec2{Rate}}(undef, 8, 8); rct1 = Matrix{typeof(1.0u"1/Myr")}(undef, 8, 8)
    adv2 = Matrix{Vec2{Rate}}(undef, 8, 8); rct2 = Matrix{typeof(1.0u"1/Myr")}(undef, 8, 8)
    advection_coef!(box, 10.0u"m/yr", closure, wd, adv1, rct1)
    advection_coef!(box, 10.0u"m/yr", pf, wd, adv2, rct2)
    @test all(isapprox.(adv1, adv2))
    @test all(isapprox.(rct1, rct2))
end

end
```

## Windward–leeward validation example

An idealized conical island under a single westerly swell, with three facies
whose energy windows range from agitation-loving reef through intermediate
grainstone to shelter-loving mud. Expected result: a windward reef rim,
flanking grainstone, and mud collecting in the lee. Run with
`julia --project=workenv examples/wavefield/windward-leeward.jl`, then
visualize the `.h5` with `summary_plot` if GLMakie is available.

``` {.julia .task file=examples/wavefield/windward-leeward.jl}
module WindwardLeeward

using Unitful
using CarboKitten
using CarboKitten.WaveField: PropagatingWaveField, AiryWaveComponent, EnergyWindow

const CLIMATE = PropagatingWaveField(components=[
    AiryWaveComponent(amplitude=2.0u"m", period=8.0u"s", direction=0.0)])

# conical island: peak ≈ -5 m in the middle of a -60 m basin
initial_topography(x, y) = begin
    r = sqrt((x - 3750.0u"m")^2 + (y - 1875.0u"m")^2)
    -60.0u"m" + 55.0u"m" * exp(-(r / 1200.0u"m")^2)
end

windows = [
    EnergyWindow(lo=0.05u"m/s", opt_lo=0.2u"m/s", opt_hi=3.0u"m/s", hi=4.0u"m/s"),  # reef
    EnergyWindow(lo=0.02u"m/s", opt_lo=0.1u"m/s", opt_hi=1.0u"m/s", hi=1.5u"m/s"),  # grainstone
    EnergyWindow(lo=0.0u"m/s", opt_lo=0.0u"m/s", opt_hi=0.05u"m/s", hi=0.12u"m/s")] # mud

const INPUT = ALCAP.Input(
    tag = "windward-leeward",
    box = Box{Coast}(grid_size=(50, 25), phys_scale=150.0u"m"),
    time = TimeProperties(Δt=200.0u"yr", steps=2000),
    output = Dict(:full => OutputSpec(slice=(:, :), write_interval=20)),
    ca_interval = 1,
    initial_topography = initial_topography,
    sea_level = t -> 0.0u"m",
    subsidence_rate = 50.0u"m/Myr",
    disintegration_rate = 50.0u"m/Myr",
    insolation = 400.0u"W/m^2",
    sediment_buffer_size = 50,
    depositional_resolution = 0.5u"m",
    wave_climate = CLIMATE,
    facies = [ALCAP.Facies(
        viability_range = (4, 10),
        activation_range = (6, 10),
        production = ALCAP.Example.FACIES[i].production,
        energy_window = windows[i])
        for i in 1:3])

function main()
    mkpath("data/output")
    run_model(Model{ALCAP}, INPUT, "data/output/windward-leeward.h5")
    @info "written data/output/windward-leeward.h5 — visualize with " *
          "`using GLMakie, CarboKitten.Visualization; summary_plot(\"data/output/windward-leeward.h5\")`"
end

end

WindwardLeeward.main()
```
