#using Documenter
#DocMeta.setdocmeta!(TOFTracer2, :DocTestSetup, :(using TOFTracer2); recursive=true)


ENV["GKSwstype"] = "100"   # GR headless mode: no plot windows (also used in CI)
using Plots
gr()                        # force the lightweight backend for tests

using Test
using Dates
using MassSpecSimulator
import MassSpecSimulator.MassSpecFunctions as MSF
import MassSpecSimulator.ExportImport as EI

using Logging
global_logger(ConsoleLogger(stderr, Logging.Warn))   # only print warnings and errors



@testset "MassSpecFunctions" begin
    @testset "time_bin_to_massAxis" begin
        # endpoints map correctly (linear)
        @test MSF.time_bin_to_massAxis(200, 1;   mass_min=1, mass_max=200) == 1.0
        @test MSF.time_bin_to_massAxis(200, 200; mass_min=1, mass_max=200) == 200.0
        # midpoint, custom range
        @test MSF.time_bin_to_massAxis(101, 51; mass_min=0, mass_max=100) ≈ 50.0
        # vector input returns vector of matching length
        m = MSF.time_bin_to_massAxis(200, [1, 100, 200])
        @test m isa Vector{Float64} && length(m) == 3
        @test issorted(m)
        # square scaling: endpoint correct, midpoint below linear midpoint
        @test MSF.time_bin_to_massAxis(200, 200; mass_min=0, mass_max=200,
                                       mass2timeScaling="square") ≈ 200.0
        @test MSF.time_bin_to_massAxis(200, 100; mass_min=0, mass_max=200,
                                       mass2timeScaling="square") ≈ 50.0
        # invalid scaling should error (currently UndefVarError — see note below)
        @test_throws Exception MSF.time_bin_to_massAxis(200, 1;
                                       mass2timeScaling="cubic")
    end

    @testset "Gaussian basis G" begin
        tb = collect(1:100)
        g = MSF.G(tb, [50], 4.0)
        @test size(g) == (100, 1)
        @test g[50, 1] ≈ 1.0                    # peak value at center
        @test g[50+4, 1] ≈ exp(-0.5)            # one sigma away
        @test all(0 .<= g .<= 1)
        # multiple peaks → one column each
        @test size(MSF.G(tb, [20, 50, 80], 4.0)) == (100, 3)
    end

    @testset "generate_randomSpectrum" begin
        total, spectra, pos, amps, masses, seed =
            MSF.generate_randomSpectrum(N=3, peaks_per_compound=2, T=150, seed=42)
        # shapes
        @test size(spectra) == (3, 150)
        @test size(total) == (1, 150)
        @test length(pos) == length(amps) == length(masses) == 6
        # value constraints
        @test all(10 .<= pos .<= 140)           # positions away from edges
        @test all(0.5 .<= amps .<= 1.0)
        @test seed == 42                        # given seed is returned
        # total spectrum is the sum of compound spectra
        @test vec(total) ≈ vec(sum(spectra, dims=1))
        # reproducibility: same seed → identical output
        total2, = MSF.generate_randomSpectrum(N=3, peaks_per_compound=2, T=150, seed=42)
        @test total2 == total
        # different seeds → (almost surely) different output
        total3, = MSF.generate_randomSpectrum(N=3, peaks_per_compound=2, T=150, seed=43)
        @test total3 != total
    end

    @testset "recoverAmplitudes / reconstructSpectrum round trip" begin
        # noiseless case: recovery should be essentially exact
        total, _, pos, amps, _, _ =
            MSF.generate_randomSpectrum(N=4, factor_noise=0.0, seed=1, T=200)
        A_est = MSF.recoverAmplitudes(total, pos)
        @test A_est ≈ amps atol=1e-8
        # reconstruction matches the observed spectrum
        rec = MSF.reconstructSpectrum(A_est, pos; T=200)
        @test length(rec) == 200
        @test rec ≈ vec(total) atol=1e-8
        # noisy case: recovery still close
        totaln, _, posn, ampsn, _, _ =
            MSF.generate_randomSpectrum(N=4, factor_noise=0.02, seed=1, T=200)
        @test MSF.recoverAmplitudes(totaln, posn) ≈ ampsn atol=0.05
    end

    @testset "run_MassSpecSimulator smoke test" begin
        data = MSF.run_MassSpecSimulator(N=2, T=100, plotting_backend=:gr)
        @test data isa MassSpecSimulator.MassSpecData
        @test data.N == 2 && data.T == 100
        @test length(data.estimatedAmplitudes) == 2
        @test isfile(data.savepath * ".png")    # plot file was written
    end
end

# helper: small dummy struct with deterministic contents
function make_testdata()
    T, N, P = 20, 2, 2
    MassSpecData(
        N, T, 4.0, 1, 0.02, 42.0, 1.0, 200.0, "linear",
        rand(1, T),                   # total_spectrum
        rand(N, T),                   # spectra
        [5, 15],                      # peak_positions
        [50.0, 150.0],                # peak_positions_masses
        [0.8, 0.6],                   # peak_intensities
        [0.79, 0.61],                 # estimatedAmplitudes
        rand(T),                      # reconstructed_spectrum
        DateTime(2026, 1, 15, 14, 30, 5),
        "dummy/path",
        plot(),
    )
end

# compare all fields except the plot (plots don't survive HDF5 round trip)
function fields_equal(a::MassSpecData, b::MassSpecData; skip=(:spectrumPlot,))
    all(name -> name in skip || getfield(a, name) == getfield(b, name),
        fieldnames(MassSpecData))
end

@testset "ExportImport" begin
    @testset "JLD2 round trip" begin
        mktempdir() do dir
            data = make_testdata()
            path = joinpath(dir, "test")
            EI.exportData(data, path; fileextension=".jld2")
            @test isfile(path * ".jld2")
            data2 = EI.importData(path * ".jld2")
            @test data2 isa MassSpecData
            @test fields_equal(data, data2)
			@test data2.spectrumPlot isa Plots.Plot         # plot survived as a valid object in jld2 data handling
            # test for error when trying to load a non-existent file
            @test_throws Exception EI.importData(path * ".doesnotexist.jld2")
            # test for error when trying to save data to a non-existent directory
            @test_throws Exception EI.exportData(data, joinpath(dir, "doesnotexist", "test");
                                              fileextension=".jld2")
        end
    end

    @testset "HDF5 round trip" begin
        mktempdir() do dir
            data = make_testdata()
            path = joinpath(dir, "test")
            EI.exportData(data, path; fileextension=".h5")
            @test isfile(path * ".h5")
            data2 = EI.importData(path * ".h5")
            @test data2 isa MassSpecData
            # all storable fields survive exactly
            @test fields_equal(data, data2)
            # DateTime round trip (unix encoding, ms precision)
            @test data2.creationTime == data.creationTime
            # plot field is replaced by default empty plot
            @test data2.spectrumPlot isa Plots.Plot
        end
    end

    @testset "HDF5 file layout (external readability)" begin
        mktempdir() do dir
            data = make_testdata()
            path = joinpath(dir, "test")
            EI.exportData(data, path; fileextension=".h5")
            EI.HDF5.h5open(path * ".h5", "r") do file
                @test haskey(file, "SpectrumInfos")
                g = file["SpectrumInfos"]
                @test read(g["N"]) == data.N
                @test read(g["creationTime"]) ==
                      Dates.datetime2unix(data.creationTime)   # stored as Float64
                @test !haskey(g, "spectrumPlot")               # deliberately not stored
            end
        end
    end

    @testset "decode helpers" begin
        dt = DateTime(2026, 1, 1, 12, 0, 0)
        @test EI.hdf5_decode(DateTime, Dates.datetime2unix(dt)) == dt
        @test EI.hdf5_decode(Int, Int64(5)) === 5
        @test EI.hdf5_decode(Float64, 1) === 1.0
        @test EI.default_value(Plots.Plot) isa Plots.Plot
    end

    @testset "error handling" begin
        mktempdir() do dir
            data = make_testdata()
            # unsupported extension should error, not silently do nothing
            @test_throws ArgumentError EI.exportData(data, joinpath(dir, "x");
                                              fileextension=".csv")
            @test_throws ArgumentError EI.importData(joinpath(dir, "x.csv"))
            # missing file
            @test_throws Exception EI.importData(joinpath(dir, "doesnotexist.h5"))
        end
    end
end
