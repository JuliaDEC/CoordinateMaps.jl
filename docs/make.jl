using CoordinateMaps
using Documenter
import ForwardDiff      # loads the extension with `interface_violations`
import GeometricBase

DocMeta.setdocmeta!(
    CoordinateMaps, :DocTestSetup, :(using CoordinateMaps); recursive = true)

makedocs(;
    modules = [
        CoordinateMaps, Base.get_extension(CoordinateMaps, :CoordinateMapsForwardDiffExt)],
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
    pages = [
        "Home" => "index.md",
        "Manual" => [
            "First example" => "manual/first_example.md",
            "The three maps" => "manual/maps.md",
            "G-frames and their data" => "manual/g_frame.md",
            "Extending the package" => "manual/extending.md",
            "Conventions" => "manual/conventions.md"
        ],
        "Mathematics" => [
            "Frames, Jacobians and metrics" => "mathematics/frames.md",
            "Field periods" => "mathematics/field_periods.md",
            "Interpolation in the turning frame" => "mathematics/interpolation.md"
        ],
        "Reference" => "reference.md"
    ]
)

deploydocs(;
    repo = "github.com/JuliaDEC/CoordinateMaps.jl",
    devbranch = "main"
)
