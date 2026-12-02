module ExportImport

    import JLD2
    import HDF5
    import Dates
    import Plots

    export MassSpecData, exportData, importData

    """
        MassSpecData

    Container for all inputs, results, and metadata of one mass spectrometry
    simulation run, as produced by [`MassSpecSimulator.MassSpecFunctions.run_MassSpecSimulator`](@ref).

    Can be written to and read from disk with [`exportData`](@ref) and
    [`importData`](@ref). Note that the `spectrumPlot` field is only persisted in
    the JLD2 format; HDF5 export skips it, and on import a default empty plot is
    substituted.

    # Fields

    ## Simulation parameters
    - `N::Int`: number of compounds.
    - `T::Int`: number of time bins per spectrum.
    - `sigma::Float64`: Gaussian peak width (in time bins).
    - `peaks_per_compound::Int`: number of peaks per compound.
    - `factor_noise::Float64`: amplitude of the uniform noise added to each peak.
    - `seed::Float64`: random seed used for generation (enables reproducing the run).
    - `mass_min::Float64`: minimum of the mass axis.
    - `mass_max::Float64`: maximum of the mass axis.
    - `scale::String`: time-to-mass scaling, `"linear"` or `"square"`.

    ## Simulation results
    - `total_spectrum::Matrix{Float64}`: observed total spectrum (1 × T).
    - `spectra::Matrix{Float64}`: individual compound spectra (N × T), one row per compound.
    - `peak_positions::Vector{Int}`: true peak positions in time bins.
    - `peak_positions_masses::Vector{Float64}`: true peak positions on the mass axis.
    - `peak_intensities::Vector{Float64}`: true peak amplitudes.
    - `estimatedAmplitudes::Vector{Float64}`: peak amplitudes recovered by least squares.
    - `reconstructed_spectrum::Vector{Float64}`: spectrum rebuilt from the estimated amplitudes (length T).

    ## Metadata
    - `creationTime::Dates.DateTime`: timestamp of the simulation run.
    - `savepath::String`: path (without extension) where the figure was saved.
    - `spectrumPlot::Plots.Plot`: the result figure (not persistent in HDF5 export).
    """
    struct MassSpecData
        N::Int
        T::Int
        sigma::Float64
        peaks_per_compound::Int
        factor_noise::Float64
        seed::Float64
        mass_min::Float64
        mass_max::Float64
        scale::String
        total_spectrum::Matrix{Float64}
        spectra::Matrix{Float64}
        peak_positions::Vector{Int}
        peak_positions_masses::Vector{Float64}
        peak_intensities::Vector{Float64}
        estimatedAmplitudes::Vector{Float64}
        reconstructed_spectrum::Vector{Float64}
        creationTime::Dates.DateTime
        savepath::String
        spectrumPlot::Plots.Plot
    end


    """
        exportData(data::MassSpecData, savepath::String; fileextension=".jld2")

    Write a [`MassSpecData`](@ref) struct to disk as `savepath * fileextension`.

    Two formats are supported:
    - `".jld2"`: saves the complete struct (including the plot) via JLD2 under the
    key `"data"`. Julia-native; best for lossless round trips.
    - `".h5"`: saves all fields as individual datasets in an HDF5 group named
    `"SpectrumInfos"`, readable from other languages (e.g. Python/h5py). Two
    fields are treated specially:
    - `creationTime` is stored as a Unix timestamp (`Float64` seconds).
    - `spectrumPlot` is **not stored** (plots are not representable in HDF5);
        [`importData`](@ref) substitutes an empty default plot.

    Files can be read back with [`importData`](@ref).

    # Arguments
    - `data::MassSpecData`: the simulation data to export.
    - `savepath::String`: target path *without* file extension.

    # Keywords
    - `fileextension::String=".jld2"`: output format, `".jld2"` or `".h5"`.

    # Throws
    - `ArgumentError`: if `fileextension` is neither `".jld2"` nor `".h5"`.

    # Examples
    ```julia
    data = run_MassSpecSimulator(N=3)
    exportData(data, "myrun")                        # → myrun.jld2
    exportData(data, "myrun"; fileextension=".h5")   # → myrun.h5 (Python-readable)
    """
    function exportData(data::MassSpecData, savepath::String; fileextension=".jld2")
        full_savepath = savepath * fileextension
        @info "Exporting Data to $full_savepath"
        try
            if fileextension == ".jld2"
                JLD2.jldsave(full_savepath; data)    
            elseif fileextension == ".h5"
                HDF5.h5open(full_savepath, "w") do file
                    g = HDF5.create_group(file, "SpectrumInfos")
                    for name in fieldnames(typeof(data)) # equivalent to manual addition by looping through fieldnames g["N"] = data.N ... etc ...
                        if !(String(name) in ["creationTime", "spectrumPlot"])
                            g[String(name)] = getfield(data, name)
                        elseif String(name) == "creationTime"
                            g["creationTime"] = Dates.datetime2unix(data.creationTime)
                        end
                    end
                end
            else
                throw(ArgumentError("Unsupported file extension: $fileextension (expected .jld2 or .h5)")) # to not get a silent fail
            end
        catch e
            @error "$e : Failed to export data to $full_savepath. Ensure, that the path exists and is writable."
            throw(e)
        end
    end

    """
        importData(path::String)

    Read a [`MassSpecData`](@ref) struct from a file previously written with
    [`exportData`](@ref). The format is inferred from the file extension.

    Supported formats:
    - `".jld2"`: loads the complete struct (including the plot) from the key `"data"`.
    - `".h5"`: reconstructs the struct from the datasets in the `"SpectrumInfos"`
    group via [`load_struct`](@ref). The `creationTime` field is decoded from its
    Unix timestamp back to a `DateTime`. Since plots are not stored in HDF5, the
    `spectrumPlot` field is set to an empty default plot; fields missing from the
    file are also filled with type-appropriate defaults.

    # Arguments
    - `path::String`: path to the file, *including* extension.

    # Returns
    - [`MassSpecData`](@ref): the loaded simulation data.

    # Throws
    - `ArgumentError`: if the file extension is neither `.jld2` nor `.h5`.
    - An error from the underlying I/O library if the file does not exist or is
    not a valid file of the given format.

    # Examples
    ```julia
    data = importData("myrun.jld2")   # lossless round trip
    data = importData("myrun.h5")     # plot replaced by empty default
    """
    function importData(path::String)
        @info "Importing Data from $path"
        fileextension = splitext(path)[end]
        try
            if fileextension == ".jld2"
                data = JLD2.load(path, "data") 
            elseif fileextension == ".h5"
                data = HDF5.h5open(path, "r") do file
                    load_struct(MassSpecData, file["SpectrumInfos"])
                end
            else
                throw(ArgumentError("Unsupported file extension: .$fileextension (expected .jld2 or .h5)"))
            end
            return data     
        catch e
            @error "$e : Failed to import data from $path. Ensure, that the file exists and is a valid .jld2 or .h5 file."
            throw(e)
        end        
    end


    # ---------------------------------------------------------
    # helpers for HDF5 reading back to MassSpecData struct:
    # ---------------------------------------------------------
    
    """
        load_struct(::Type{S}, g) where S

    Construct an instance of struct type `S` from an HDF5 group (or similar
    dictionary-like container) `g`, matching fields by name.

    For each field of `S`:
    - if a dataset with the field's name exists in `g`, it is read and converted to
    the field's type via [`hdf5_decode`](@ref) (e.g. Unix timestamp → `DateTime`);
    - otherwise, a type-appropriate default is substituted via [`default_value`](@ref)
    (e.g. an empty plot for `Plots.Plot`, since plots cannot be stored in HDF5).

    The field values are then passed positionally to the constructor of `S`, so the
    group's contents must be compatible with `S`'s field types after decoding.

    # Arguments
    - `::Type{S}`: the struct type to construct (e.g. `MassSpecData`).
    - `g`: an HDF5 group supporting `haskey(g, name)` and `read(g[name])`.

    # Returns
    - An instance of `S` with fields populated from `g`, missing fields defaulted.

    # Examples
    ```julia
    data = HDF5.h5open("myrun.h5", "r") do file
        load_struct(MassSpecData, file["SpectrumInfos"])
    end
    """
    function load_struct(::Type{S}, g) where S
        vals = map(fieldnames(S), fieldtypes(S)) do name, type
            if haskey(g, String(name))
                hdf5_decode(type, read(g[String(name)]))
            else
                @info "an empty plot is returned (current default behaviour), because HDF5 can't store plots. Better would be: derive plot from loaded data."
                @info "Field :$name not found in file — using default value for $(type)." *
                        (type <: Plots.Plot ? " (HDF5 can't store plots; better: re-derive the plot from loaded data.)" : "")
                default_value(type)          # field not in file → construct default
            end
        end
        return S(vals...)
    end

    """
        hdf5_decode(::Type{T}, x)

    Convert a raw value `x` read from an HDF5 file to field type `T`.

    The generic fallback is `convert(T, x)`, which covers numbers, strings, and
    arrays. Special cases are added as methods, e.g. `Dates.DateTime`, which is
    stored as a Unix timestamp (`Float64`) and decoded via `Dates.unix2datetime`.

    To support a new non-HDF5-native field type, add a method
    `hdf5_decode(::Type{MyType}, x)`.
    """
    hdf5_decode(::Type{T}, x) where T = convert(T, x)                   # generic fallback
    # special cases
    hdf5_decode(::Type{Dates.DateTime}, x)   = Dates.unix2datetime(x)   # stored as Float64

    """
        default_value(T)

    Return a placeholder value of type `T` for struct fields that are missing from
    an HDF5 file (e.g. `spectrumPlot`, which cannot be stored). Used by
    [`load_struct`](@ref).

    defined for types
        * Plots.Plot
        * < Number
        * < AbstractString
        * < AbstractTime
    """
    default_value(::Type{Plots.Plot}) = Plots.plot()              # empty plot as default for now. Could be adjusted to produce plot again with infos in loaded data...
    default_value(::Type{<:AbstractString}) = "" 
    default_value(::Type{<:Dates.AbstractTime}) = DateTime(0)
    default_value(::Type{<:T}) where T<:Number = one(T) * -9999

end   # module ExportImport