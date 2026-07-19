# Propagating Wave-Energy Field Implementation Plan

> **For agentic workers:** REQUIRED SUB-SKILL: Use superpowers:subagent-driven-development (recommended) or superpowers:executing-plans to implement this plan task-by-task. Steps use checkbox (`- [ ]`) syntax for tracking.

**Goal:** A quasi-steady wave-energy field marched across the model grid (shoaling, breaking dissipation, friction, diffraction smoothing) that modulates carbonate production per facies and feeds the transport solver, producing windward–leeward facies asymmetry.

**Architecture:** A pure marching solver (`propagate`) in the existing `WaveField` module; a new `WaveEnergy` component caching the field in model state; production modulation via a per-facies trapezoid `EnergyWindow` over near-bed orbital agitation (facies selection then follows through the existing `CAFeedback` mechanism); transport coupling via a `wave_at` dispatch shim in the advection solver. Integrated into ALCAP with `wave_climate = nothing` as an inert default.

**Tech Stack:** Julia ≥ 1.12, Unitful.jl, GeometryBasics (Vec2), ModuleMixins (`@compose`/`@mixin`), Entangled literate programming.

**Spec:** `docs/superpowers/specs/2026-07-19-wave-energy-propagation-design.md`. Four deliberate deviations, all behavior-preserving vs. the spec's intent: (1) `propagate` returns a NamedTuple, not a positional tuple; (2) the propagated field requires the **adaptive** transport path (`transport_substeps = :adaptive`, the default) because the fixed-substep path evaluates wave velocity inside a stencil kernel that has no cell index — a guard raises an informative error; (3) the production multiplication lives in a `WaveEnergy.production_modulator` called from `ALCAP.step!` rather than inside `CAProduction` — same math, applied before `CAFeedback` sees production, but keeps `CAProduction` free of a WaveEnergy dependency (the CAP model also uses it, without waves); (4) the spec's `eval_wave_velocity` shim is named `wave_at`.

## Global Constraints

- **Branch:** all work happens on `wave-energy-propagation`.
- **Entangled:** `src/`, `test/` (except `test/runtests.jl`), `ext/`, and tangled examples are generated from `docs/src/**/*.md`. To **modify** an existing tangled file: edit the `.jl` *inside* its `# ~/~ begin ... # ~/~ end` markers, then run `uv run entangled sync` (it stitches changes back into the markdown). To **create** a new file: add a ` ``` {.julia file=path/to/file.jl} ` fenced block to a markdown document, then run `uv run entangled sync` (it tangles the new file). After every sync, verify both sides changed before committing, and commit the markdown together with the generated file. `test/runtests.jl`, `docs/make.jl`, and `Project.toml` are NOT tangled — edit directly.
- **Units:** every physical quantity carries Unitful units at API boundaries (`u"m"`, `u"m/s"`, `u"W/m"`). Solver internals work in stripped SI Float64 (existing `WaveField` convention).
- **Backward compatibility:** with `wave_climate = nothing` (the default) every change in this plan must be behaviorally inert. The full existing test suite must pass after every task.
- **Single-spec test command (fast path):** `julia --project=. -e 'using Test, Unitful, CarboKitten; include("test/WaveFieldSpec.jl")'`. **Full suite (slow, use where the task says so):** `julia --project=. -e 'using Pkg; Pkg.test()'`.
- **Commit style:** short lowercase imperative subject (matches repo history), ending with the trailer `Co-Authored-By: Claude Fable 5 <noreply@anthropic.com>`.

---

### Task 1: `EnergyWindow` and `suitability`

**Files:**
- Modify: `src/WaveField.jl` (inside the module, after the `AiryWaveField` struct definition) — via marker-edit + `uv run entangled sync` into `docs/src/wavefield.md`
- Create: `test/WaveFieldSpec.jl` — via a new fenced block in `docs/src/wavefield.md`
- Modify: `test/runtests.jl` (not tangled; edit directly)

**Interfaces:**
- Produces: `EnergyWindow(; lo, opt_lo, opt_hi, hi)` — four `typeof(1.0u"m/s")` fields; `suitability(::Nothing, u) = 1.0` and `suitability(w::EnergyWindow, u)::Float64` — trapezoid: 0 outside `[lo, hi]`, ramps on `[lo, opt_lo]` and `[opt_hi, hi]`, 1 on `[opt_lo, opt_hi]`. Both exported from `WaveField`. Used by Tasks 5, 6, 7.

- [ ] **Step 1: Write the failing test.** Add this fenced block at the end of `docs/src/wavefield.md` under a new `## Unit tests` heading:

````markdown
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

end
```
````

Run `uv run entangled sync`, verify `test/WaveFieldSpec.jl` now exists. Then register it in `test/runtests.jl`: add `include("WaveFieldSpec.jl")` on the line after `include("StencilSpec.jl")`.

- [ ] **Step 2: Run test to verify it fails.**

Run: `julia --project=. -e 'using Test, Unitful, CarboKitten; include("test/WaveFieldSpec.jl")'`
Expected: FAIL with `UndefVarError` / "EnergyWindow not defined in WaveField".

- [ ] **Step 3: Write the implementation.** In `src/WaveField.jl`, inside the module (directly after the `AiryWaveField` struct and its docstring, before the `# Dispersion relation` banner), add — then `uv run entangled sync`:

```julia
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
```

Also extend the module's export line: `export AiryWaveComponent, AiryWaveField, energy_flux, group_velocity, EnergyWindow, suitability`.

- [ ] **Step 4: Run test to verify it passes.**

Run: `julia --project=. -e 'using Test, Unitful, CarboKitten; include("test/WaveFieldSpec.jl")'`
Expected: PASS (12 tests).

- [ ] **Step 5: Commit.**

```bash
uv run entangled sync
git add docs/src/wavefield.md src/WaveField.jl test/WaveFieldSpec.jl test/runtests.jl
git commit -m "add EnergyWindow suitability to WaveField

Co-Authored-By: Claude Fable 5 <noreply@anthropic.com>"
```

---

### Task 2: Marching core — shoaling and subaerial absorption

**Files:**
- Modify: `src/WaveField.jl` (add solver helpers inside the module, after the `_orbital_velocity` section) + `uv run entangled sync`
- Modify: `test/WaveFieldSpec.jl` (append testset) — edit the fenced block in `docs/src/wavefield.md`

**Interfaces:**
- Consumes: `solve_dispersion(ω, h, g)` (already in `WaveField`).
- Produces (internal, not exported; Tasks 3–4 use them):
  - `group_velocity_si(ω::Float64, k::Float64, h::Float64) -> Float64` (m/s)
  - `energy_flux_si(H, ω, h, g, ρ) -> Float64` (W/m)
  - `local_wave(f_in, h, ω, T, γ_b, a, dx, g, ρ) -> (f_out::Float64, u_b::Float64)`
  - `march_component(comp::AiryWaveComponent, h::Matrix{Float64}, dx, γ_b, diffraction, g, ρ) -> (F, u_b, Fin)` — three `Matrix{Float64}`: outgoing flux (W/m), orbital velocity (m/s), incoming flux (W/m).

- [ ] **Step 1: Write the failing tests.** Append inside the `module WaveFieldSpec` block (before its final `end`) in `docs/src/wavefield.md`, then sync:

```julia
using CarboKitten.WaveField: AiryWaveComponent, march_component, energy_flux_si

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
    using CarboKitten.WaveField: solve_dispersion, group_velocity_si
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
```

- [ ] **Step 2: Run to verify failure.**

Run: `julia --project=. -e 'using Test, Unitful, CarboKitten; include("test/WaveFieldSpec.jl")'`
Expected: FAIL with `UndefVarError: march_component`.

- [ ] **Step 3: Implement.** Inside `src/WaveField.jl` after the `_orbital_velocity` section, add — then sync:

```julia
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
```

Note: the per-cell friction path length is `dx` regardless of direction — the attenuation coefficient is an empirical knob (spec §"Physics and algorithm" item 4).

- [ ] **Step 4: Run to verify pass.**

Run: `julia --project=. -e 'using Test, Unitful, CarboKitten; include("test/WaveFieldSpec.jl")'`
Expected: PASS (all testsets).

- [ ] **Step 5: Commit.**

```bash
uv run entangled sync
git add docs/src/wavefield.md src/WaveField.jl test/WaveFieldSpec.jl
git commit -m "add energy-flux marching core to WaveField

Co-Authored-By: Claude Fable 5 <noreply@anthropic.com>"
```

---

### Task 3: Breaking, friction, and diffraction behavior tests

The physics is already inside `local_wave`/`march_dominant_x`; this task pins it with tests so regressions in the march are caught. (Reviewer gate: reject if any of these behaviors needs code changes — that means Task 2 was wrong.)

**Files:**
- Modify: `test/WaveFieldSpec.jl` (append testset) via `docs/src/wavefield.md` + sync

**Interfaces:**
- Consumes: `march_component` (Task 2).

- [ ] **Step 1: Write the tests.** Append inside `module WaveFieldSpec`:

```julia
@testset "WaveField/march breaking, friction, sheltering" begin
    g, ρ = 9.81, 1025.0
    ω = 2π / 8.0
    comp = AiryWaveComponent(amplitude=1.5u"m", period=8.0u"s", direction=0.0)

    # Breaking: in uniformly 1 m of water, H_eff = 0.78 m everywhere.
    using CarboKitten.WaveField: solve_dispersion, group_velocity_si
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
```

- [ ] **Step 2: Run the tests.**

Run: `julia --project=. -e 'using Test, Unitful, CarboKitten; include("test/WaveFieldSpec.jl")'`
Expected: PASS. If any fail, fix `local_wave`/`march_dominant_x` from Task 2 (do not weaken the assertions).

- [ ] **Step 3: Commit.**

```bash
uv run entangled sync
git add docs/src/wavefield.md test/WaveFieldSpec.jl
git commit -m "pin breaking, friction and sheltering behavior of wave march

Co-Authored-By: Claude Fable 5 <noreply@anthropic.com>"
```

---

### Task 4: `propagate`, `PropagatedField`, and the advection shim

**Files:**
- Modify: `src/WaveField.jl` (add `propagate`, `PropagatedField`, `shear_at`) + sync into `docs/src/wavefield.md`
- Modify: `src/Transport/Advection.jl` (add `wave_at` dispatch) + sync into `docs/src/algorithms/finite-difference-transport.md`
- Modify: `test/WaveFieldSpec.jl` (append testsets) via `docs/src/wavefield.md` + sync

**Interfaces:**
- Consumes: `march_component`, `local_wave` (Task 2); `advection_coef!(box, diffusivity, wave_velocity, w, adv, rct)` (existing, `src/Transport/Advection.jl:13`).
- Produces:
  - `propagate(box, wf::PropagatingWaveField, water_depth::AbstractMatrix)` returning a NamedTuple `(energy, velocity, shear, agitation)` with unit types `Matrix{typeof(1.0u"W/m")}`, `Matrix{Vec2{typeof(1.0u"m/s")}}`, `Matrix{Vec2{typeof(1.0u"s^-1")}}`, `Matrix{typeof(1.0u"m/s")}`. Exported.
  - `PropagatingWaveField(; components, breaker_index=0.78, diffraction=0.05, gravity, density)`. Exported.
  - `struct PropagatedField` with fields `velocity::Matrix{Vec2{typeof(1.0u"m/s")}}`, `shear::Matrix{Vec2{typeof(1.0u"s^-1")}}`. Exported.
  - `wave_at(wv, i, w) = wv(w[i])` / `wave_at(pf::PropagatedField, i, w) = (pf.velocity[i], pf.shear[i])` inside `Transport.Advection`; `advection_coef!` now calls `wave_at`. Tasks 5–6 rely on all of these names exactly.

- [ ] **Step 1: Write the failing tests.** Append inside `module WaveFieldSpec`:

```julia
using GeometryBasics: Vec2
using CarboKitten.WaveField: PropagatingWaveField, PropagatedField, propagate
using CarboKitten: Box, Periodic
using CarboKitten.Transport.Advection: advection_coef!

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
    v = Vec2(0.1u"m/s", 0.05u"m/s")
    s = Vec2(0.001u"s^-1", 0.0u"s^-1")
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
```

- [ ] **Step 2: Run to verify failure.**

Run: `julia --project=. -e 'using Test, Unitful, CarboKitten; include("test/WaveFieldSpec.jl")'`
Expected: FAIL with `UndefVarError: PropagatingWaveField`.

- [ ] **Step 3: Implement in `WaveField`.** Inside `src/WaveField.jl` after the marching section, add — then sync:

```julia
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

Grid maps produced by [`propagate`](@ref), consumed by the transport solver
in place of a pointwise `wave_velocity` closure.
"""
struct PropagatedField
    velocity::Matrix{Vec2{typeof(1.0u"m/s")}}
    shear::Matrix{Vec2{typeof(1.0u"s^-1")}}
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
```

Extend the export line again: add `PropagatingWaveField, PropagatedField, propagate`.

- [ ] **Step 4: Implement the advection shim.** In `src/Transport/Advection.jl` (inside markers, then sync): add below the `using` lines

```julia
using ...WaveField: PropagatedField

"""
    wave_at(wave_velocity, i, w)

Evaluate the wave forcing at cell `i`. Closures see only local depth
`w[i]` (existing behavior); a [`PropagatedField`](@ref) looks up its
precomputed maps.
"""
wave_at(wave_velocity, i, w) = wave_velocity(w[i])
wave_at(pf::PropagatedField, i, w) = (pf.velocity[i], pf.shear[i])
```

and inside `advection_coef!` replace the line `v, s = wave_velocity(w[i])` with `v, s = wave_at(wave_velocity, i, w)`.

- [ ] **Step 5: Run to verify pass, plus no regression.**

Run: `julia --project=. -e 'using Test, Unitful, CarboKitten; include("test/WaveFieldSpec.jl")'` — Expected: PASS.
Run: `julia --project=. -e 'using Pkg; Pkg.test()'` — Expected: full suite PASS (advection change is behavior-preserving).

- [ ] **Step 6: Commit.**

```bash
uv run entangled sync
git add docs/src/wavefield.md docs/src/algorithms/finite-difference-transport.md \
        src/WaveField.jl src/Transport/Advection.jl test/WaveFieldSpec.jl
git commit -m "add propagate solver and PropagatedField advection dispatch

Co-Authored-By: Claude Fable 5 <noreply@anthropic.com>"
```

---

### Task 5: The `WaveEnergy` component

**Files:**
- Create: `docs/src/components/wave-energy.md` (owns both new files below)
- Create: `src/Components/WaveEnergy.jl` (tangled)
- Create: `test/Components/WaveEnergySpec.jl` (tangled)
- Modify: `src/Components.jl` (inside markers + sync into `docs/src/components/components.md`)
- Modify: `docs/make.jl` (not tangled): after the line `"Water Depth" => "components/waterdepth.md",` (≈line 125) insert `"Wave Energy" => "components/wave-energy.md",`
- Modify: `test/runtests.jl`: after `include("Components/WaterDepthSpec.jl")` add `include("Components/WaveEnergySpec.jl")`

**Interfaces:**
- Consumes: `propagate`, `PropagatingWaveField`, `EnergyWindow`, `suitability` (Tasks 1, 4); `water_depth(input)` (WaterDepth component); `set_attribute` (same import pattern as `WaterDepth.write_header`).
- Produces (Task 6 relies on these exact names):
  - Input members `wave_climate::Union{Nothing,PropagatingWaveField} = nothing`, `wave_interval::Int = 1`
  - Facies member `energy_window::Union{Nothing,EnergyWindow} = nothing`
  - State members `wave_energy`, `wave_velocity_field`, `wave_shear_field`, `wave_agitation` (all `Union{Nothing, Matrix{...}} = nothing`)
  - `update_wave_field!(input) -> (state -> nothing)`
  - `production_modulator(input) -> ((state, p::Array{3}) -> p)` (mutates and returns `p`)
  - `write_header(input, output)`

- [ ] **Step 1: Create the component page with failing test.** Write `docs/src/components/wave-energy.md`:

````markdown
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
using ...WaveField: PropagatingWaveField, EnergyWindow, propagate, suitability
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
````

Then: `uv run entangled sync`; register the component in `src/Components.jl` (inside markers, then sync): add `include("Components/WaveEnergy.jl")` after `include("Components/FaciesBase.jl")` and add `WaveEnergy` to the `export` list. Register the docs page in `docs/make.jl` and the spec in `test/runtests.jl` as listed under **Files**.

- [ ] **Step 2: Run to verify failure, then pass.**

Run: `julia --project=. -e 'using Test, Unitful, CarboKitten; include("test/Components/WaveEnergySpec.jl")'`
First run before syncing the component: FAIL (`UndefVarError: WaveEnergy`). After Step 1 is fully done: Expected PASS. If `WE.State(step=0, bathymetry=...)` errors on a missing keyword, a mixin State member lacks a default — check against the State definitions in `WaterDepth`/`TimeIntegration`.

- [ ] **Step 3: Full suite.**

Run: `julia --project=. -e 'using Pkg; Pkg.test()'`
Expected: PASS (component is registered but unused by any model).

- [ ] **Step 4: Commit.**

```bash
uv run entangled sync
git add docs/src/components/wave-energy.md docs/src/components/components.md \
        src/Components/WaveEnergy.jl src/Components.jl \
        test/Components/WaveEnergySpec.jl test/runtests.jl docs/make.jl
git commit -m "add WaveEnergy component

Co-Authored-By: Claude Fable 5 <noreply@anthropic.com>"
```

---

### Task 6: ALCAP integration

**Files:**
- Modify: `src/Models/ALCAP.jl` (inside markers + sync into `docs/src/models/alcap.md`)
- Modify: `src/Components/ActiveLayer.jl` (inside markers + sync into `docs/src/active-layer-transport.md`)
- Create: `test/Models/ALCAPWaveSpec.jl` — via a new fenced block in `docs/src/components/wave-energy.md` (under a `## Integration tests` heading)
- Modify: `test/runtests.jl`: after `include("Models/BS92Spec.jl")` add `include("Models/ALCAPWaveSpec.jl")`

**Interfaces:**
- Consumes: `WaveEnergy.update_wave_field!`, `WaveEnergy.production_modulator` (Task 5); `PropagatedField`, `wave_at` (Task 4).
- Produces:
  - `ActiveLayer.default_wave_velocity` (named function replacing the anonymous Facies default — identity-comparable)
  - `ActiveLayer.has_wave_climate(input)::Bool`
  - `ActiveLayer.effective_wave_velocity(input, state, f)`
  - ALCAP `Input` accepts `wave_climate`, `wave_interval`; ALCAP `Facies` accepts `energy_window`.

- [ ] **Step 1: Write the failing integration test.** Append to `docs/src/components/wave-energy.md`:

````markdown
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
            (1500.0u"m" <= x <= 2100.0u"m") ? -1.0u"m" : -15.0u"m",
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

end
```
````

Sync, register in `test/runtests.jl`, then run:
`julia --project=. -e 'using Test, Unitful, CarboKitten; include("test/Models/ALCAPWaveSpec.jl")'`
Expected: FAIL — `ALCAP.Input` has no keyword `wave_climate`.

- [ ] **Step 2: Wire `WaveEnergy` into ALCAP.** In `src/Models/ALCAP.jl` (inside markers, then sync):

1. Extend the mixin line to
   `@mixin Tag, Output, CAProduction, CAFeedback, ActiveLayer, InitialSediment, Diagnostics, WaveEnergy`
2. Add `using ..WaveEnergy` next to the other component imports.
3. In `step!`, add the two preparation lines after `pop! = pop_sediment(input)`:

```julia
    update_waves! = WaveEnergy.update_wave_field!(input)
    modulate! = WaveEnergy.production_modulator(input)
```

4. In the returned closure, insert `update_waves!(state)` immediately before `wd = local_water_depth(state)`, and change

```julia
        p = produce(state, wd)
        kill_unproductivity!(state.ca, p)
```

to

```julia
        p = produce(state, wd)
        modulate!(state, p)             # wave-energy suitability, before the
        kill_unproductivity!(state.ca, p)   # CA feedback sees production
```

`initial_state` needs no change: the `WaveEnergy` State members default to `nothing`. `write_header` needs no change: the `@for_each(P -> P.write_header(...), PARENTS)` loop picks up `WaveEnergy.write_header` automatically.

- [ ] **Step 3: Route transport through the propagated field.** In `src/Components/ActiveLayer.jl` (inside markers, then sync):

1. Add `using CarboKitten.WaveField: PropagatedField` next to the other `using CarboKitten...` lines.
2. Replace the anonymous Facies default with a named function (identity-comparable) — directly above the `Facies` struct:

```julia
default_wave_velocity(_) = (Vec2(0.0u"m/Myr", 0.0u"m/Myr"), Vec2(0.0u"1/Myr", 0.0u"1/Myr"))
```

   and in the struct: `wave_velocity = default_wave_velocity`.
3. Add below the struct definitions:

```julia
# ponytail: hasproperty-based feature probe instead of a trait; fine while
# WaveEnergy is the only optional cross-component coupling.
has_wave_climate(input) =
    hasproperty(input, :wave_climate) && input.wave_climate !== nothing

"""
    effective_wave_velocity(input, state, f)

The wave forcing the transport solver should use for facies `f`: the
model-wide propagated field when a `wave_climate` is configured,
otherwise the facies' own `wave_velocity` closure.
"""
function effective_wave_velocity(input, state, f)
    has_wave_climate(input) &&
        return PropagatedField(state.wave_velocity_field, state.wave_shear_field)
    return f.wave_velocity
end
```

4. In `adaptive_transporter`, change the `advection_coef!` call to

```julia
            advection_coef!(box, f.transport_coefficient,
                effective_wave_velocity(input, state, f), wd, adv, rct)
```

   (`input` is already in the closure's scope via `fs = input.facies`; also capture `input` itself before the returned function: add `inp = input` next to `fs = input.facies` and use `inp` inside if the sync complains about scoping — plain `input` capture works in Julia closures.)
5. In `transporter(input)`, add at the top (before the `:adaptive` branch check):

```julia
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
```

- [ ] **Step 4: Run the integration test.**

Run: `julia --project=. -e 'using Test, Unitful, CarboKitten; include("test/Models/ALCAPWaveSpec.jl")'`
Expected: PASS. If the asymmetry assertion fails, print `extrema(state.wave_agitation)` windward vs. lee before weakening anything — the lee agitation must be below `0.01u"m/s"` (the window's `lo`); if it isn't, the ridge in the test topography is not blocking (check ridge depth vs. breaker index).

- [ ] **Step 5: Full suite (regression gate).**

Run: `julia --project=. -e 'using Pkg; Pkg.test()'`
Expected: PASS — in particular the existing `Models/CAPSpec.jl` and `Models/BS92Spec.jl` prove `wave_climate = nothing` models are untouched.

- [ ] **Step 6: Commit.**

```bash
uv run entangled sync
git add docs/src/models/alcap.md docs/src/active-layer-transport.md \
        docs/src/components/wave-energy.md src/Models/ALCAP.jl \
        src/Components/ActiveLayer.jl test/Models/ALCAPWaveSpec.jl test/runtests.jl
git commit -m "couple propagated wave field into ALCAP production and transport

Co-Authored-By: Claude Fable 5 <noreply@anthropic.com>"
```

---

### Task 7: Validation example, docs, version bump

**Files:**
- Create: `examples/wavefield/windward-leeward.jl` — via a new fenced block in `docs/src/wavefield.md` (tangled, same pattern as the existing `airy_test.jl` block)
- Modify: `docs/src/wavefield.md` — prose section "Propagating wave field" describing the march (see spec §"Physics and algorithm" — summarize, link the spec's equations into the existing linear-theory narrative)
- Modify: `docs/src/models/alcap.md` — one prose paragraph noting the optional `wave_climate` / `wave_interval` inputs and `energy_window` facies parameter, linking to the component page
- Modify: `Project.toml` (not tangled): `version = "0.6.1"` → `version = "0.7.0"`

**Interfaces:**
- Consumes: everything from Tasks 1–6. Produces no new interfaces.

- [ ] **Step 1: Write the example.** Add to `docs/src/wavefield.md` (after the `airy_test.jl` block):

````markdown
## Windward–leeward validation example

An idealized conical island under a single westerly swell. Three facies
with distinct energy windows: a reef that needs agitation, a grainstone
of intermediate tolerance, and a mud that only survives in shelter.
Expected output: reef rim windward, grainstone flanks, mud in the lee.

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
````

Sync, then run: `julia --project=workenv examples/wavefield/windward-leeward.jl`
Expected: completes (a few minutes), writes `data/output/windward-leeward.h5`. Inspect with `summary_plot` if GLMakie is available; the windward (low-x) flank must show thicker/shallow-facies accumulation than the lee.

- [ ] **Step 2: Write the docs prose.** In `docs/src/wavefield.md`, add a `## Propagating wave field` section before the implementation block: motivation (pointwise vs. propagated), the marching scheme in 5–6 sentences (upwind-weighted sweep, flux-form shoaling, breaking-as-dissipation = sheltering, friction via `attenuation`, `diffraction` smoothing knob), the `agitation` vs. `velocity` superposition distinction, and a usage snippet mirroring the integration test input. In `docs/src/models/alcap.md`, add the paragraph on `wave_climate`, `wave_interval`, and `energy_window`.

- [ ] **Step 3: Bump version.** In `Project.toml`: `version = "0.7.0"`.

- [ ] **Step 4: Full verification.**

```bash
uv run entangled sync            # must be a no-op / clean
julia --project=. -e 'using Pkg; Pkg.test()'
julia +1.12 --project=docs -e 'using Pkg; Pkg.instantiate(); include("docs/make.jl")'
```

Expected: suite PASS; docs build succeeds (the "could not auto-detect deployment" warning is normal).

- [ ] **Step 5: Commit.**

```bash
git add docs/src/wavefield.md docs/src/models/alcap.md \
        examples/wavefield/windward-leeward.jl Project.toml
git commit -m "add windward-leeward validation example and wave docs; bump to 0.7.0

Co-Authored-By: Claude Fable 5 <noreply@anthropic.com>"
```
