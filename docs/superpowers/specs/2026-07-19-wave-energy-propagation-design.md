# Design: Propagating Wave-Energy Field

Date: 2026-07-19
Status: approved (design review with user)
Approach: directional energy-flux marching ("Approach A"), selected over a
stationary spectral balance (SWAN-style) and geometric ray tracing.

## Context and motivation

CarboKitten's wave forcing is pointwise: `Facies.wave_velocity` maps *local*
water depth to a near-bed orbital velocity, so a cell in the lee of a reef
receives the same wave energy as an exposed cell at equal depth. Carbonate
facies are energy-zoned, not just depth-zoned: reef framework demands high
wave energy, ooid shoals demand agitation, lagoonal mud demands shelter.
None of that zonation can currently emerge.

Waves equilibrate to bathymetry in hours while model steps span 10–500 yr,
so a quasi-steady wave field recomputed from evolving bathymetry is the
physically correct formulation at this scale — no time-resolved
hydrodynamics required.

## Goals

1. Propagate wave energy across the model grid so that shoaling, breaking,
   frictional decay, and **sheltering** (windward–leeward asymmetry) emerge
   from bathymetry.
2. Couple the resulting energy field to **production and facies survival**
   via a per-facies suitability window.
3. Couple the propagated orbital-velocity field to the existing active-layer
   **transport** solver.
4. Full backward compatibility: inputs without a wave climate reproduce
   current behavior exactly.

## Non-goals (Phase 2+)

- Refraction (wave bending toward headlands / into shadows). The solver
  boundary is designed so a refractive solver can replace the internals.
- Circulation currents, tidal exchange, channelized flow.
- Energy-dependent CA activation rules (selection happens via production
  feedback instead).
- Time-varying wave climate (storm sequences); the climate is fixed per run.

## Physics and algorithm

New pure function in the `WaveField` module (`src/WaveField.jl`, tangled
from `docs/src/wavefield.md`):

```julia
propagate(box, wf::PropagatingWaveField, water_depth::Matrix) ->
    (energy      :: Matrix{typeof(1.0u"W/m")},      # total flux, all components
     velocity    :: Matrix{Vec2{typeof(1.0u"m/s")}}, # vector sum (for transport)
     shear       :: Matrix{Vec2{typeof(1.0u"s^-1")}},
     agitation   :: Matrix{typeof(1.0u"m/s")})       # scalar sum of |u_b| (for suitability)
```

Per `AiryWaveComponent` (existing struct; `amplitude`, `period`,
`direction`, `attenuation` — the last currently unused — are reused):

1. **March.** Sweep the grid in the propagation direction. Iteration order
   follows the signs of `(cos θ, sin θ)`; each cell's incoming energy flux
   is the upwind-weighted combination of its two up-wave neighbors:
   `F_in(i,j) = w_x F(up-wave x-neighbor) + w_y F(up-wave y-neighbor)` with
   `w_x = |cos θ| / (|cos θ| + |sin θ|)`, `w_y = 1 − w_x`. Cells on the
   up-wave domain edge receive the boundary flux
   `F₀ = ⅛ ρ g H₀² c_g(k, h)`, computed from the component's amplitude
   `H₀` with `k` from the dispersion solve at that cell's local depth.
   Wave inflow/outflow is independent of the sediment `Boundary` trait
   (waves always enter at the up-wave edge, leave elsewhere).
2. **Shoaling** is implicit: local wave height is recovered from flux,
   `H = sqrt(8 F / (ρ g c_g(k, h)))`, using the existing Newton–Raphson
   dispersion solve; `H` grows as `c_g` falls in shallow water.
3. **Breaking as dissipation.** `H_eff = min(H, γ_b h)` (McCowan,
   `breaker_index` default 0.78); flux is reduced to
   `⅛ ρ g H_eff² c_g` and the excess is *lost from the march*, so
   down-wave cells see the depleted flux. This is the sheltering mechanism:
   a reef crest strips energy before it reaches the lagoon.
4. **Bottom friction.** `F := F · exp(−2 a Δx)` per cell with
   `a = attenuation`. The per-cell path length is approximated as `Δx`
   regardless of direction (the coefficient is an empirical knob;
   direction-exact path lengths are not warranted).
5. **Subaerial absorption.** Cells with `h ≤ 0` set `F = 0`.
6. **Diffraction stand-in.** After each cross-wave line of the march, the
   flux line is smoothed with the 3-point kernel `[d, 1−2d, d]`,
   `d = diffraction ∈ [0, 0.5)`, default `0.05`, `0` disables. Shadows
   therefore fill in progressively with down-wave distance.

Per-cell, per-component near-bed orbital velocity uses the existing
formula `u_b = π H_eff / (T sinh(k h))`.

**Superposition.** Across components: fluxes add into `energy`; velocity
vectors `u_b · (cos θ, sin θ)` add into `velocity` (transport advects along
the *net* direction); scalar amplitudes `|u_b|` add into `agitation`
(agitation from opposing swells does not cancel — this is the metric facies
suitability sees).

**Shear** (`d velocity / d h`, needed by the transport reaction term) is
computed locally per cell: hold the arrived flux fixed, perturb local depth
by ±δ, redo steps 2–3 and the orbital-velocity evaluation, central
difference — same numerical approach as `AiryWaveField` uses today.

## Data structures

In `WaveField`:

```julia
@kwdef struct PropagatingWaveField
    components::Vector{AiryWaveComponent} = AiryWaveComponent[]
    breaker_index::Float64                = 0.78
    diffraction::Float64                  = 0.05
    gravity::typeof(1.0u"m/s^2")          = 9.81u"m/s^2"
    density::typeof(1.0u"kg/m^3")         = 1025.0u"kg/m^3"
end
```

In the `WaveEnergy` component (facies-level):

```julia
@kwdef struct EnergyWindow
    lo::typeof(1.0u"m/s")      # suitability 0 below
    opt_lo::typeof(1.0u"m/s")  # ramps 0→1 on [lo, opt_lo]
    opt_hi::typeof(1.0u"m/s")  # 1 on [opt_lo, opt_hi]
    hi::typeof(1.0u"m/s")      # ramps 1→0 on [opt_hi, hi]; 0 above
end

suitability(::Nothing, u) = 1.0
suitability(w::EnergyWindow, u)::Float64  # trapezoid over agitation u
```

## Component: `WaveEnergy`

New `@compose module WaveEnergy` in `src/Components/`
(`@mixin Boxes, TimeIntegration, WaterDepth, FaciesBase`):

- **Input members:**
  - `wave_climate::Union{Nothing, PropagatingWaveField} = nothing`
  - `wave_interval::Int = 1` — recompute the field every N steps
    (same pattern as `ca_interval`).
- **Facies members:**
  - `energy_window::Union{Nothing, EnergyWindow} = nothing`
- **State members:** cached `wave_energy`, `wave_velocity_field`,
  `wave_shear_field`, `wave_agitation` matrices (uninitialized/inert when
  `wave_climate === nothing`).
- **Functions:** curried `update_wave_field!(input)` returning a
  `state -> state` closure that recomputes the four maps from
  `water_depth(input)(state)` when `state.step % wave_interval == 0`;
  `wave_suitability(input)` returning per-facies suitability evaluation.

## Model integration

`WaveEnergy` is mixed **directly into ALCAP** (no new model module).
`step!` calls `update_wave_field!` before production and transport. With
the default `wave_climate = nothing` every coupling below is a no-op and
existing input files reproduce current results exactly (regression-tested).

`write_header` records the wave climate (component list, breaker index,
diffraction) as HDF5 attributes for provenance when present.

## Production/facies coupling

In `CAProduction.production`, the produced amount per facies becomes

```julia
suitability(facies[f].energy_window, state.wave_agitation[i]) *
    capped_production(...)
```

This single multiplication is the entire facies coupling: the existing
`CAFeedback.minimum_production` mechanism already clears facies cells whose
production collapses, so **facies selection responds to wave energy with no
change to the CA rules**. A reef facies (high window) may activate anywhere
the CA permits but only survives on exposed margins; a mud facies (low
window) survives only in sheltered/deep positions.

The `production_profile` interface is untouched.

## Transport coupling

The advection solver evaluates `wave_velocity(h)` pointwise today. Add one
indirection in `src/Transport/Advection.jl`:

```julia
eval_wave_velocity(wv, i, h) = wv(h)                  # existing closures, AiryWaveField
eval_wave_velocity(wv::PropagatedField, i, h) =
    (wv.velocity[i], wv.shear[i])                     # propagated maps
```

where `PropagatedField` is a thin view over the `WaveEnergy` state arrays,
passed to the transport call by ALCAP when `wave_climate` is set. All
existing `wave_velocity` closures work unchanged.

**Precedence:** when `wave_climate` is set, the propagated field supersedes
any per-facies `wave_velocity` closures for *all* facies (per-facies
transport differentiation remains available via `transport_coefficient`).
Setting both `wave_climate` and a non-default `Facies.wave_velocity` logs a
warning naming the ignored closure.

## Performance and cadence

The march is O(grid × components) with one dispersion Newton solve per cell
per component — comparable to a single existing transport stencil pass, so
the default `wave_interval = 1` is affordable on the typical 100×50 grid.
For large grids, raising `wave_interval` trades wave-field freshness for
speed; bathymetry changes per step are ≪ wavelength scales, so staleness
over a few steps is physically negligible.

## Testing

Unit tests (`test/WaveFieldSpec.jl` + component spec, added to
`runtests.jl` via the Entangled markdown):

1. **Conservation:** flat deep bottom, no attenuation → `H` equals `H₀`
   everywhere (flux conserved along the march), any direction.
2. **Shoaling:** 1-D depth ramp → `H(h)` matches the linear-theory shoaling
   coefficient up to the breakpoint; beyond it `H = γ_b h`.
3. **Sheltering:** subaerial ridge across mid-domain → windward energy
   unchanged, lee energy ≈ 0 with `diffraction = 0`; smoothly filled with
   `diffraction > 0`.
4. **Suitability:** trapezoid endpoints and plateau values; `nothing ≡ 1`.
5. **Coupling:** prescribed agitation map → reef-window facies production
   zero in lee, full windward (component-level, no full model run).
6. **Regression:** ALCAP run with `wave_climate = nothing` matches current
   ALCAP output on the standard example input.

## Validation example (documentation figure)

`examples/wavefield/windward-leeward.jl`: idealized conical platform,
single swell direction, three facies — reef (high window), ooid/grainstone
(intermediate), mud (low). Expected result: windward reef rim, flanking
grainstone shoals, leeward mud lagoon. Rendered via the existing
`summary_plot`; becomes the headline figure in the wave-field docs.

## Documentation plan (Entangled)

- `docs/src/wavefield.md`: new "Propagating wave field" section containing
  the solver implementation and unit tests.
- `docs/src/components/wave-energy.md`: new component page containing the
  `WaveEnergy` component and its spec.
- ALCAP model page: note the new optional input members.
- All code enters via the markdown; `entangled sync` before every commit.

## Out of scope, revisit criteria

Replace the march internals with a stationary directional-spectrum balance
(refraction) only if validation shows lee zones or channel mouths are
qualitatively wrong for real case studies. The `propagate` signature is the
stable interface for that swap.
