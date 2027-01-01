using SafeTestsets

const GROUPS = isempty(ARGS) ? ["core", "slow"] : ARGS

if "core" in GROUPS
    @safetestset "Reference map" include("reference_map.jl")
    @safetestset "Straight cylinder" include("maps/straight_cylinder.jl")
    @safetestset "Cylindrical map" include("maps/cylindrical.jl")
    @safetestset "G-frame" include("maps/g_frame.jl")
    @safetestset "Conformance" include("conformance.jl")
    @safetestset "Aqua" include("quality/aqua.jl")
    @safetestset "ExplicitImports" include("quality/explicit_imports.jl")
end
if "doctests" in GROUPS
    @safetestset "Doctests" include("quality/doctests.jl")
end
