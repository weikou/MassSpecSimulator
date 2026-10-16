using Documenter
using MassSpecSimulator

# copy README content to index to reuse information:
cp(joinpath(@__DIR__, "..", "README.md"),
   joinpath(@__DIR__, "src", "index.md");
   force = true)

makedocs(
    sitename = "MassSpecSimulator.jl",
    modules  = [MassSpecSimulator],
    format   = Documenter.HTML(
        prettyurls = false,
        edit_link  = nothing,     # removes the "Edit on GitHub" button
    ),
    remotes  = nothing,           # no Git remote source links. Remove, when putting it to git.
    pages = [
        "Home"          => "index.md",
        "API Reference" => "api.md",
    ],
    checkdocs = :none,
    warnonly  = true,
)
# to put on github, add in makedocs():
# format = Documenter.HTML(prettyurls = false),   # edit_link auto-detected again
# repo   = Documenter.Remotes.GitHub("yourname", "MassSpecSimulator.jl")