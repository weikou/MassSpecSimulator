module UserInteraction

    function getParametersFromUser()
        println("Enter the number of compounds that make up the mass spectrum (N, Integer, default: 5, if nothing is entered): ")
        answer = readline()
        if isempty(answer)
            N = 5
        else
            N = parse(Int, answer)
        end
        println("Enter the number of time bins per spectrum (T, Integer, default: 200, if nothing is entered): ")
        answer = readline()
        if isempty(answer)
            T = 200
        else
            T = parse(Int, answer)
        end
        println("Enter the peak width (sigma, Float64, default: 4.0, if nothing is entered): ")
        answer = readline()
        if isempty(answer)
            sigma = 4.0
        else
            sigma = parse(Float64, answer)
        end
        println("Enter the number of peaks per compound (default: 1, Integer, if nothing is entered): ")
        answer = readline()
        if isempty(answer)
            peaks_per_compound = 1
        else
            peaks_per_compound = parse(Int, answer)
        end
        println("Enter the noise factor (default: 0.02, Float64, if nothing is entered): ")
        answer = readline()
        if isempty(answer)
            factor_noise = 0.02
        else
            factor_noise = parse(Float64, answer)
        end
        println("Select the mass axis minimum (default: 1.0, Float64, if nothing is entered)")
        answer = readline()
        if isempty(answer)
            mass_min = 1
        else 
            mass_min = parse(Float64,answer)
        end
        println("Select the mass axis maximum (default: M, Float64, if nothing is entered)")
        answer = readline()
        if isempty(answer)
            mass_max = T
        else 
            mass_max = parse(Float64,answer)
        end
        println("Is the mass axis linear (l) or square (s) of available bins?")
        scale = readline()
        if !(scale in ["linear", "square", "l", "s"])
            scale = "linear"
            @info "default 'linear' will be set."
        elseif scale == "l"
            scale = "linear"
        elseif scale == "s"
            scale = "square"
        end

        return N, T, sigma, peaks_per_compound, factor_noise, mass_min, mass_max, scale
    end

    function tryToGetParameters()
        try
            return getParametersFromUser()
        catch e
            println("Error: ", e)
            println("Invalid User input. Follow the prompts and ensure that you enter the correct data types or nothing, if you want to use the default value.")
            return fallbackToDefaultParameter()
        end
    end

    function fallbackToDefaultParameter()
        @info "Using default parameters: N=5, M=200, sigma=4.0, peaks_per_compound=1, factor_noise=0.02, no scaling (1 mz-bin = 1 amu)"
        return 5, 200, 4.0, 1, 0.02, 1, 200, "linear"
    end

end # module UserInteraction