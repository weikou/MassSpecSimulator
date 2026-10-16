@testset "MassSpecFunctions" begin

    import MassSpecSimulator.MassSpecFunctions as MSF

    #(total_spectrum, spectra, peak_positions, peak_intensities, peak_positions_masses, seed) = MSF.generate_randomSpectrum(;N=5,peaks_per_compound=1,factor_noise=0.01,seed=10, sigma=4.0, T=200, mass_min=1, mass_max = 200, mass2timeScaling="linear")
    #returnvals = MSF.generate_randomSpectrum(;N=5,peaks_per_compound=1,factor_noise=0.01,seed=10, sigma=4.0, T=200, mass_min=1, mass_max = 200, mass2timeScaling="linear")
    


    # G(time_bins,peak_positions,sigma)


    # recoverAmplitudes(total_spectrum, peak_positions; sigma=4.0)

    # reconstructSpectrum(A_est, peak_positions; sigma=4.0, T=200)

    # time_bin_to_massAxis(T,t;mass_min=1,mass_max=200,mass2timeScaling="linear")

    #=
    # plotSpectra(total_spectrum, spectra, reconstructed_spectrum, peak_positions;
                        N=5,T=200,sigma=4.0,peaks_per_compound=1,factor_noise=0.02, mass_min=1, mass_max=200,
                        mass2timeScaling="linear",
                        backend=:plotlyjs)
                        =#
    # init_plotting_backend(backend)

    #=
    run_MassSpecSimulator(;
        N = 5,     # number of compounds
        T = 200,      # number of time bins
        sigma = 4.0,  # peak width
        peaks_per_compound = 1,  # number of peaks per compound
        factor_noise = 0.02,  # noise factor
        mass_min = 1,
        mass_max = 200,
        mass2timeScaling = "linear",
        plotting_backend = :pythonplot
        )    
        =#       
end