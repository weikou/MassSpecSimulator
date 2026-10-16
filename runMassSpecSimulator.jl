        println("Running MassSpecSimulator...")
        println("Loading dependencies...")
        using Revise # for developing
        using Plots
        import PlotlyJS
        import PythonPlot
        using MassSpecSimulator

        # init plotting backend either with non-interactive addition of arguments (ARGS) or via interactive "chat" in terminal
        if length(ARGS) > 0
            backend = Symbol(ARGS[1]) # with usage of 
        else
            println("Which plotting backend do you want to work with? Choose between gr, pythonplot, plotlyjs (Default: gr)")
            answer = readline()
            backend = Symbol(answer)
        end
        MassSpecSimulator.init_plotting_backend(backend) # early initialization needed especially for pythonplot. Doesn't hurt for plotlyjs

        # get Parameters to create random
        N_input, T_input, sigma_input, peaks_per_compound_input, factor_noise_input, massWindow_min, massWindow_max, massAxis_scaling = MassSpecSimulator.tryToGetParameters()

        DataToExport = MassSpecSimulator.run_MassSpecSimulator(;N=N_input, T=T_input, sigma=sigma_input, peaks_per_compound=peaks_per_compound_input, factor_noise=factor_noise_input, 
                        mass_min=massWindow_min, mass_max=massWindow_max,mass2timeScaling = massAxis_scaling,plotting_backend = backend)   

        MassSpecSimulator.exportData(DataToExport, DataToExport.savepath; fileextension=".jld2")
        MassSpecSimulator.exportData(DataToExport, DataToExport.savepath; fileextension=".h5")

        Plots.display(DataToExport.spectrumPlot)

        
        ImportedData_fromJLD = MassSpecSimulator.importData(DataToExport.savepath * ".jld2")
        ImportedData_fromHDF5 = MassSpecSimulator.importData(DataToExport.savepath * ".h5")





