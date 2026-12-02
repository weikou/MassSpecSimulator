
module MassSpecFunctions
    using Base: AbstractCmd
using Plots
    using Random
    using Dates
    import MassSpecSimulator

    export generate_randomSpectrum, recoverAmplitudes, reconstructSpectrum, plotSpectra, run_MassSpecSimulator


    """
        generate_randomSpectrum(;N=5,peaks_per_compound=1,
                                factor_noise=0.01, seed=nothing, sigma=4.0, T=200,
                                mass_min=1, mass_max=200, mass2timeScaling="linear")

    Generate synthetic mass spectra for N compounds.
    Each compound has `peaks_per_compound` Gaussian peaks with random positions and amplitudes.
    ## Arguments:
    - N: number of compounds (int)
    - peaks_per_compound: number of peaks per compound (int)
    - factor_noise: noise factor to add random noise to the spectrum (float)
    - seed: random seed for reproducibility (int or Nothing)
    - sigma: width of the Gaussian peaks (float)
    - T: number of time bins (int)
    - mass_min: minimum mass value (float)
    - mass_max: maximum mass value (float)
    - mass2timeScaling: scaling of mass to time axis, either "linear" or "square" (string)

    ## Returns:
    - spectra: N x M matrix of spectra
    - peak_positions: vector of all peak positions
    - peak_intensities: vector of all peak amplitudes
    """
    function generate_randomSpectrum(;N::Int=5,
                                    peaks_per_compound::Int=1,
                                    factor_noise::Real=0.01,
                                    seed::Union{Nothing,Integer}=nothing, 
                                    sigma::Real=4.0, T::Int=200, 
                                    mass_min::Real=1, 
                                    mass_max::Real=200, 
                                    mass2timeScaling::String="linear")
        time_bins = collect(1:T)
        if seed isa Integer
            Random.seed!(seed)
        else
            @info "Generating random seed.\n"
            seed = rand(1:10^9)
            Random.seed!(seed)
        end

        # Store all peak positions and amplitudes
        total_peaks = N * peaks_per_compound
        peak_positions = rand(10:T-10, total_peaks)
        peak_intensities = rand(0.5:0.05:1.0, total_peaks)

        # Build spectra matrix: each row = one compound
        spectra = zeros(Float64, N, T)
        for i in 1:N
            idx_start = (i-1)*peaks_per_compound + 1
            idx_end = idx_start + peaks_per_compound - 1
            positions = peak_positions[idx_start:idx_end]
            amplitudes = peak_intensities[idx_start:idx_end]
            for (A, mu) in zip(amplitudes, positions)
                spectra[i, :] .+= A .* exp.(-((time_bins .- mu).^2) ./ (2*sigma^2)) .+ rand(length(time_bins)).*factor_noise .- factor_noise.*0.5  # create gaussian noisy peaks
            end
        end
        total_spectrum = ones(1, N) * spectra   # sum rows

        peak_positions_masses = time_bin_to_massAxis(T,peak_positions;mass_min=mass_min,mass_max=mass_max, mass2timeScaling=mass2timeScaling)
        @info string("Created a random spectrum. \nPeak positions: ",peak_positions,"\n",
        "True amplitudes: ",peak_intensities,"\n",
        "Peak masses: ",peak_positions_masses,"\n")
        

        return total_spectrum, spectra, peak_positions, peak_intensities, peak_positions_masses, seed
    end


    """
        G(time_bins, peak_positions, sigma)   
        
    Generate the Gaussian basis matrix for all peak positions (P) along the time axis (T).

    ## Arguments:
    - `time_bins::Vector{<:Real}`: time bins
    - `peak_positions::Vector{<:Real}` known peak positions
    - `sigma::Real` peak width

    ## Returns:
    - `G::Matrix{Real}` Gaussian basis matrix (T x P)
    """
    G(time_bins::Vector{<:Real},peak_positions::Vector{<:Real},sigma::Real) = exp.(-((time_bins .- peak_positions').^2) ./ (2*sigma^2))   # broadcasting


    """
        recoverAmplitudes(total_spectrum, peak_positions; sigma=4.0)

    Recover peak (P) amplitudes from the total spectrum (length T) using linear least squares.

    ## Arguments:
    - `total_spectrum::Matrix{Real}`: observed total spectrum (1 x T)
    - `peak_positions::Vector{Real}`: known peak positions (length P)

    ## Keywords: 
    - `sigma::Real`: width of gaussian basis peaks

    ## Returns:
    - `A_est::Vector{Real}`: estimated peak amplitudes (length P)
    """
    function recoverAmplitudes(total_spectrum::Matrix{<:Real}, peak_positions::Vector{<:Real}; sigma::Real=4.0)
        time_bins = collect(1:length(total_spectrum))
        # Baseline correction
        #total_spectrum = correctBaseline!(total_spectrum)
        # Solve linear least squares to recover amplitudes
        A_est = G(time_bins,peak_positions,sigma) \ vec(total_spectrum)   # use vec() to convert to 1D vector
        @info string("Recovered amplitudes: ", A_est, "\n")
        return A_est
    end

    """
        reconstructSpectrum(A_est, peak_positions; sigma=4.0, T=200)  

    Reconstruct the spectrum from estimated amplitudes.

    # Arguments
    - `A_est:: Vector{Real}`: estimated peak amplitudes 
    - `peak_positions:: Vector{Real}`: known peak positions

    # Keywords
    - `sigma::Real=4.0`: width of Gaussian Basis peaks, depending on time-axis (Float)
    - `T::Int`: number of time-bins per spectrum

    # Returns
    - `Vector{Float64}`: reconstructed_spectrum (length T)
    """
    function reconstructSpectrum(A_est::Vector{<:Real}, peak_positions::Vector{<:Real}; sigma::Real=4.0, T::Int=200)
        time_bins = collect(1:T)
        return G(time_bins,peak_positions,sigma) * A_est # matrix multiplication of gaussian basis peaks with amplitudes!
    end

    """
        time_bin_to_massAxis(T, t; mass_min=1, mass_max=200, mass2timeScaling="linear")

    Convert time bin(s) `t` of a spectrum with `T` total time bins to the
    corresponding mass(es) on a mass axis spanning `mass_min` to `mass_max`.

    # Arguments
    - `T::Int`: number of time bins per spectrum.
    - `t::Union{Int, AbstractVector{Int}}`: time bin index/indices to convert.

    # Keywords
    - `mass_min::Real=1`: minimum of the mass axis.
    - `mass_max::Real=200`: maximum of the mass axis.
    - `mass2timeScaling::String="linear"`: scaling between time and mass,
    either `"linear"` or `"square"`.

    # Returns
    - `Float64` or `Vector{Float64}`: the mass(es) corresponding to `t`.
    """
    function time_bin_to_massAxis(T::Int, t::Union{Int, AbstractVector{Int}}; mass_min::Real=1, mass_max::Real=200, mass2timeScaling::String="linear")
        if mass2timeScaling=="linear"
            mass_axis = collect(range(mass_min, mass_max, length=T))
        elseif mass2timeScaling=="square"
            time_bins = collect(1:T)
            mass_axis = mass_min .+ (mass_max - mass_min) .* (time_bins ./ T).^2
        end
        return mass_axis[t]
    end


    """
        plotSpectra(total_spectrum, spectra, reconstructed_spectrum;
                    N=5, T=200, mass_min=1, mass_max=200,
                    mass2timeScaling="linear", backend=:plotlyjs, savePlot=true)

    Plot the individual compound spectra, the total spectrum, and the reconstructed
    spectrum against a common mass axis, and optionally save the figure to the
    `exportedData` folder with a timestamped filename.

    The time bins `1:T` are converted to a mass axis via [`time_bin_to_massAxis`](@ref).
    Compound spectra are drawn as dashed lines, the total spectrum as a solid line,
    and the reconstruction as a dotted line. If `savePlot=true`, the figure is saved
    as `.html` for the `:plotlyjs` backend and as `.png` for all other backends.

    # Arguments
    - `total_spectrum::Matrix{Float64}`: observed total spectrum (1 × T).
    - `spectra::Matrix{Float64}`: individual compound spectra (N × T), one row per compound.
    - `reconstructed_spectrum::Vector{Float64}`: reconstructed spectrum (length T).

    # Keywords
    - `N::Int=5`: number of compounds (rows of `spectra`) to plot.
    - `T::Int=200`: number of time bins per spectrum.
    - `mass_min::Real=1`: minimum of the mass axis.
    - `mass_max::Real=200`: maximum of the mass axis.
    - `mass2timeScaling::String="linear"`: time-to-mass scaling, `"linear"` or `"square"`.
    - `backend::Symbol=:plotlyjs`: plotting backend; determines the saved file format
    (`:plotlyjs` → `.html`, otherwise `.png`).
    - `savePlot::Bool=true`: whether to save the figure to disk.

    # Returns
    - `fig::Plots.Plot`: the created figure.
    - `savepath_base::String`: intended save path *without* file extension
    (empty string, if `savePlot=false`).
    - `creationTime::Dates.DateTime`: timestamp used in the filename.

    # Side effects
    If `savePlot=true`, writes the figure to
    `exportedData/synthetic_mass_spectrum_<timestamp>.<ext>` relative to the
    package's `src` directory.
    """
    function plotSpectra(total_spectrum::Matrix{Float64}, spectra::Matrix{Float64}, reconstructed_spectrum::Vector{Float64};
                        N::Int=5, T::Int=200, mass_min::Real=1, mass_max::Real=200,
                        mass2timeScaling::String="linear", backend::Symbol=:plotlyjs, savePlot::Bool=true)
        time_bins = collect(1:T)
        mass_axis = time_bin_to_massAxis(T,time_bins;mass_min=mass_min,mass_max=mass_max, mass2timeScaling=mass2timeScaling)

        # Create the plot
        fig = plot(title="Synthetic Mass Spectrum and Reconstructed Peaks",
            xlabel="m/z",ylabel="Normalized intensity",
            legend=:topright,grid=true,size=(1200, 500)  # Equivalent to figsize=(12,5) in PyPlot
            )

        # Plot individual compounds
        for i in 1:N
            plot!(mass_axis, spectra[i, :], linestyle=:dash, label="Compound $i")
        end

        # Plot total spectrum
        plot!(mass_axis, vec(total_spectrum), linewidth=2, label="Total spectrum")

        # Plot reconstructed spectrum
        plot!(mass_axis, vec(reconstructed_spectrum), linestyle=:dot, linewidth=2, label="Reconstructed")

        creationTime = now()
        # Save the plot
        if savePlot
            savepath_base = create_savepath(;creationTime = creationTime)
            # Determine the extension and command based on backend, then save (and re-open)
            if backend == :plotlyjs
                extension = ".html"
            else
                extension = ".png"
            end
            savepath = savepath_base * extension
            savefig(fig, savepath)
        else
            savepath_base = ""
        end
        return fig, savepath_base, creationTime
    end

    """
        create_savepath(; addInfo="yyyy-mm-dd_HHhMM", creationTime=Dates.DateTime(0))

    Construct a save path (without file extension) in the `exportedData` folder for
    a synthetic mass spectrum, of the form
    `exportedData/synthetic_mass_spectrum_<suffix>`.
    
    The suffix is determined as follows:
    - If `addInfo` is nothing, a timestamp is used:
    Either the given `creationTime`, formatted as `yyyy-mm-dd_HHhMM`, or the current time
    (`now()`) if `creationTime` is left as nothing.
    - Otherwise, `addInfo` itself is used verbatim as the suffix.

    # Returns
    - `String`: path of the form
    `<pkg>/exportedData/synthetic_mass_spectrum_<suffix>`, without file extension.

    """
    function create_savepath(; addInfo=nothing, creationTime=nothing)
        if addInfo === nothing
            t = creationTime === nothing ? now() : creationTime
            suffix = Dates.format(t, "yyyy-mm-dd_HHhMM")
        else
            suffix = addInfo
        end
        return joinpath(@__DIR__, "..", "exportedData", "synthetic_mass_spectrum_$suffix")
    end

    """
        init_plotting_backend(backend)

    Activate the requested Plots.jl backend.

    Supported values for `backend`:
    - `:plotlyjs` — interactive HTML plots via PlotlyJS.jl
    - `:pythonplot` — matplotlib-based plots via PythonPlot.jl
    - `:gr` — fast static plots via GR (Plots.jl default)

    Any other value gives a warning and Plots falls back on its previously set backend. 

    # Arguments
    - `backend::Symbol`: the backend to activate.

    # Returns 
    - nothing.
    """
    function init_plotting_backend(backend::Symbol)
        if backend == :plotlyjs
            plotlyjs()
            @info "initialized PlotlyJS."
        elseif backend == :pythonplot
            pythonplot()
            @info "initialized PythonPlot."
        elseif backend == :gr
            gr()
            @info "initialized GR."
        else
            @warn "Unknown plotting backend :$backend — keeping current backend. Supported: :plotlyjs, :pythonplot, :gr"
        end
    end

    """
        run_MassSpecSimulator(; N=5, T=200, sigma=4.0, peaks_per_compound=1,
                            factor_noise=0.02, mass_min=1, mass_max=200,
                            mass2timeScaling="linear", plotting_backend=:gr)

    Run the complete mass spectrometry simulation pipeline and return all results
    bundled in a [`MassSpecSimulator.ExportImport.MassSpecData`](@ref) struct.

    The pipeline consists of four steps:
    1. Generate a synthetic spectrum of `N` compounds with random Gaussian peaks
    ([`generate_randomSpectrum`](@ref)).
    2. Recover the peak amplitudes from the total spectrum via linear least squares
    ([`recoverAmplitudes`](@ref)).
    3. Reconstruct the spectrum from the estimated amplitudes
    ([`reconstructSpectrum`](@ref)).
    4. Plot original, individual, and reconstructed spectra, and save the figure
    ([`plotSpectra`](@ref)).

    # Keywords
    - `N::Int=5`: number of compounds.
    - `T::Int=200`: number of time bins per spectrum.
    - `sigma::Float64=4.0`: Gaussian peak width (in time bins).
    - `peaks_per_compound::Int=1`: number of peaks per compound.
    - `factor_noise::Float64=0.02`: amplitude of the uniform noise added to each peak.
    - `mass_min::Real=1`: minimum of the mass axis.
    - `mass_max::Real=200`: maximum of the mass axis.
    - `mass2timeScaling::String="linear"`: time-to-mass scaling, `"linear"` or `"square"`.
    - `plotting_backend::Symbol=:gr`: Plots.jl backend to activate
    (`:gr`, `:plotlyjs`, or `:pythonplot`); also determines the saved figure format.

    # Returns
    - [`MassSpecSimulator.ExportImport.MassSpecData`](@ref): struct containing all simulation parameters, the
    generated and reconstructed spectra, the true and estimated amplitudes, the
    random seed used, the creation timestamp, the figure save path, and the
    figure itself.

    # Side effects
    Switches the global Plots.jl backend and writes the figure to the
    `exportedData` folder.

    # Examples
    ```julia
    data = run_MassSpecSimulator(N=3, T=150, plotting_backend=:gr)
    data.estimatedAmplitudes   # recovered peak amplitudes
    exportData(data, "myrun"; fileextension=".h5")
    """
    function run_MassSpecSimulator(;
        N::Int = 5,     # number of compounds
        T::Int = 200,      # number of time bins
        sigma::Float64 = 4.0,  # peak width
        peaks_per_compound::Int = 1,  # number of peaks per compound
        factor_noise::Float64 = 0.02,  # noise factor
        mass_min::Real = 1,
        mass_max::Real = 200,
        mass2timeScaling::String = "linear",
        plotting_backend::Symbol = :gr
        )           
        init_plotting_backend(plotting_backend)

        # Step 1: Generate synthetic data
        total_spectrum, spectra, peak_positions, peak_intensities, peak_positions_masses, randomseed = generate_randomSpectrum(N=N,peaks_per_compound=peaks_per_compound, factor_noise=factor_noise, 
                                                                                                T=T, sigma=sigma, mass_min=mass_min, mass_max=mass_max, mass2timeScaling=mass2timeScaling)
        # Step 2: Recover amplitudes
        estimatedAmplitudes = recoverAmplitudes(total_spectrum, peak_positions; sigma=sigma)
        # Step 3: Reconstruct spectrum
        reconstructed_spectrum = reconstructSpectrum(estimatedAmplitudes, peak_positions; sigma=sigma, T=T)
        # ----------------------
        # Step 3: plot Results
        spectrumPlot, savepath, creationTime = plotSpectra(total_spectrum, spectra, reconstructed_spectrum;
                                                    N=N,T=T,mass_min=mass_min, mass_max=mass_max, 
                                                    mass2timeScaling = mass2timeScaling,
                                                    backend = plotting_backend, savePlot=true)
        # ----------------------
        # Step 4: return all relevant data as a struct
        return MassSpecSimulator.MassSpecData(
                N,
                T,
                sigma,
                peaks_per_compound,
                factor_noise,
                randomseed,
                mass_min,
                mass_max,
                mass2timeScaling,
                total_spectrum,
                spectra,
                peak_positions,
                peak_positions_masses,
                peak_intensities,
                estimatedAmplitudes,
                reconstructed_spectrum,
                creationTime,
                savepath,
                spectrumPlot)
    end
end # module MassSpecCreation