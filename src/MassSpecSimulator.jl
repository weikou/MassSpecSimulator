
module MassSpecSimulator
    
    export MassSpecFunctions, UserInteraction, ExportFunctions, ImportFunctions, run_MassSpecSimulator, tryToGetParameters, importData, exportData, MassSpecData

    include("MassSpecFunctions.jl")
    include("UserInteraction.jl")
    include("ExportImport.jl")
    
    import MassSpecSimulator.MassSpecFunctions: run_MassSpecSimulator
    import MassSpecSimulator.MassSpecFunctions: init_plotting_backend
    import MassSpecSimulator.UserInteraction: tryToGetParameters
    import MassSpecSimulator.ExportImport: exportData, importData, MassSpecData

    if abspath(PROGRAM_FILE) == abspath(@__FILE__) #main
        include(joinpath(@__DIR__,"..","runMassSpecSimulator.jl"))
    end

end # module MassSpecSimulator


