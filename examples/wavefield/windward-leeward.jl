# ~/~ begin <<docs/src/wavefield.md#examples/wavefield/windward-leeward.jl>>[init]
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
# ~/~ end
