using CoordinateMaps
using Documenter

DocMeta.setdocmeta!(
    CoordinateMaps, :DocTestSetup, :(using CoordinateMaps); recursive = true)

makedocs(;
    modules = [CoordinateMaps],
    authors = "Michael Kraus",
    repo = Remotes.GitHub("JuliaDEC", "CoordinateMaps.jl"),
    sitename = "CoordinateMaps.jl",
    checkdocs = :exports,
    format = Documenter.HTML(;
        prettyurls = get(ENV, "CI", "false") == "true",
        canonical = "https://JuliaDEC.github.io/CoordinateMaps.jl",
        edit_link = "main",
        assets = String[]
    ),
    pages = ["Home" => "index.md"]
)

deploydocs(;
    repo = "github.com/JuliaDEC/CoordinateMaps.jl",
    devbranch = "main"
)
