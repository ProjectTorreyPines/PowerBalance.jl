using PowerBalance
using Test
import IMAS
const PB = PowerBalance

@testset "PowerBalance" begin
    @testset "options" begin
        base = ["shot=1", "data_dir=a", "save_dir=b"]
        opt = options(base)
        @test opt["mode"] == "snapshot" && opt["current"] == "equilibrium"
        @test options(vcat(base, "mode=evolved"))["current"] == "evolved"
        @test options(vcat(base, "mode=evolved", "current=equilibrium"))["current"] == "equilibrium"    # given beats mode
        presets = Dict("mine" => Dict("radiation_gaps" => "zero", "zeff_max" => "4"))
        opt = options(vcat(base, "mode=mine", "zeff_max='3'"); presets)
        @test opt["radiation_gaps"] == "zero" && opt["zeff_max"] == "3" && opt["current"] == "equilibrium"
        @test_throws ErrorException options(["shot=1"])
        @test_throws ErrorException options(vcat(base, "mode=other"))
        @test_throws ErrorException options(vcat(base, "current=other"))
        @test_throws ErrorException options(vcat(base, "radiation_gaps=other"))
        @test_throws ErrorException options(vcat(base, "imas_format=other"))
    end

    @testset "radiation in time" begin
        times = [1.0, 1.02, 1.04, 1.20, 1.22]
        @test PB.radiation_weights(times, 1.025, 0.011, :interpolate) == ((2,), (1.0,), :measured)
        rows, weights, kind = PB.radiation_weights(times, 1.08, 0.011, :interpolate)
        @test rows == (3, 4) && kind == :interpolated
        @test collect(weights) ≈ [0.75, 0.25]
        @test PB.radiation_weights(times, 1.08, 0.011, :zero) == ((), (), :zero)
        @test PB.radiation_weights(times, 1.08, 0.011, :model) === nothing
        @test PB.radiation_weights(times, 0.5, 0.011, :interpolate) === nothing       # outside the measured range
        @test PB.radiation_weights(times, 2.0, 0.011, :interpolate) === nothing
        @test PB.radiation_weights(times, 2.0, 0.011, :zero) == ((), (), :zero)
    end

    @testset "radiation file" begin
        file = joinpath(mktempdir(), "radiation.txt")
        open(file, "w") do io
            println(io, "1.0 2e5 0.0 0.5 1.0 10.0 20.0 30.0")
            println(io, "1.1 3e5 0.0 0.5 1.0 11.0 21.0 31.0")
        end
        r = PB.read_radiation(file)
        @test r.time == [1.0, 1.1]
        @test r.rho == [0.0 0.5 1.0; 0.0 0.5 1.0]
        @test r.power == [10.0 20.0 30.0; 11.0 21.0 31.0]
        @test PB.read_radiation(file * ".none") === nothing
    end

    @testset "helpers" begin
        t = collect(0.0:0.001:1.0)
        @test PB.running_mean(t, ones(length(t)), 0.01) ≈ ones(length(t))
        y = zeros(length(t)); y[500] = 1.0
        @test maximum(PB.running_mean(t, y, 0.01)) ≈ 1 / 11
        @test PB.smoothstep(-1) == 0 && PB.smoothstep(2) == 1 && PB.smoothstep(0.5) == 0.5
    end

    @testset "Zeff limit" begin
        cp1d = IMAS.core_profiles__profiles_1d()
        rho = collect(range(0.0, 1.0, 11))
        cp1d.grid.rho_tor_norm = rho
        ne = fill(1e19, 11)
        zeff = collect(range(1.5, 5.5, 11))
        nc = ne .* (zeff .- 1) ./ 30                    # carbon density for this Zeff
        resize!(cp1d.ion, 2)
        for (ion, z, n) in zip(cp1d.ion, (1.0, 6.0), (ne .- 6 .* nc, nc))
            resize!(ion.element, 1)
            ion.element[1].z_n = z
            ion.density_thermal = n
        end
        cp1d.zeff = zeff
        @test !PB.limit_zeff!(cp1d, Inf, 0.0, Inf, 0.975)
        @test PB.limit_zeff!(cp1d, 4.0, 0.05, 2.0, 0.975)
        nd, nc2 = cp1d.ion[1].density_thermal, cp1d.ion[2].density_thermal
        @test nd .+ 6 .* nc2 ≈ ne                                   # charge is conserved
        znew = (nd .+ 36 .* nc2) ./ ne
        @test znew ≈ cp1d.zeff
        @test cp1d.zeff[1] == 1.5                                   # inside zeff_max_rho: untouched
        @test maximum(cp1d.zeff[rho .<= 0.975]) == 4.0
        @test cp1d.zeff[end] == 2.0
    end
end
