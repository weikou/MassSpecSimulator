# MassSpecSimulator.jl

A teaching simulator for synthetic mass spectra: generate noisy Gaussian
peak spectra, recover amplitudes via linear least squares, and export/import
results with JLD2 or HDF5. Plot data with gr(), pythonplot() or plotlyjs() backends

## Package Installation

* The package is developed under julia 1.13.1 
* clone the repository to your hard drive, then cd to the main folder "MassSpecSimulator". 
    The folder should contain 
    - this README.md, 
    - a Project.toml and Manifest.toml (containing package dependencies)
    - runMassSpecSimulator.jl entry script
    - src/
    - test/
    - docs/
    - exportedData/
* type ```]``` to get into Package mode, then ```activate . ``` to activate the local environment
* ```instantiate ``` will install the dependencies in the environment
* use ```precompile ``` to check, if the package precompiles. If it does, run ```test ``` (all in package mode)
* to update the .html docs, rerun ```julia --project=./docs/ make.jl```

## Quick Start from julia REPL

Always activate the local environment first (```activate . ```). Then:

```julia
import MassSpecSimulator

data = run_MassSpecSimulator(N=5,                           # nr of "compounds"
                            T=400,                          # nr of time-bins per spectrum
                            sigma=5.0,                      # how many time-bins make up one sigma width in the Gaussian peaks
                            peaks_per_compound=1,           # nr of "peaks per compound" (e.g. simulating multiple clusters / fragmentation)
                            factor_noise=0.02,              # fraction of noise compared to maximum signal = 1
                            mass_min=1,                     # start of the mass axis
                            mass_max=200,                   # end of the mass axis
                            mass2timeScaling = "square",    # mass proportional to time (linear) or time^2 (square)
                            plotting_backend = gr(), 
                            savePlot = false)        # plotting backend. Extension-backends such as pythonplot and plotlyjs need to be pre-initialized. See runMassSpecSimulator.jl
# export with
exportData(data, data.savepath; fileextension=".jld2")
# import with
data2 = importData("$(data.savepath).jld2") # or alter path manually to import previously exported data. 
```

## Quick start from command line

Run the script runMassSpecSimulator.jl in the main folder (-i for interactive mode thereafter is not required) from the command line with 

    $ julia (-i) --project=. runMassSpecSimulator.jl extension

extension: choose plotyljs, pythonplot, or gr. Can also be left undefined, then the User-Interaction script will ask you for it. 

# LICENSE
Copyright (c) 2026 Carolin Wiebke Scholz (University of Innsbruck)
Docstrings and tests were created with the support of Claude Fable 5.

This work is predominantly aimed for use in teaching and is distributed under the *CC BY-NC-SA license*.

This license enables reusers to distribute, remix, adapt, and build upon the material in any medium or format for noncommercial purposes only if attribution is given to the creator. If you remix, adapt, or build upon the material, you must license the modified material under the same or a compatible license. 