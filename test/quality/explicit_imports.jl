using ExplicitImports
using CoordinateMaps
using Test
import ForwardDiff      # loads the extension

const NON_PUBLIC_QUALIFIED = (
    :jacobian,          # ForwardDiff
    :map_violations    # CoordinateMaps, used by its own extension
)

test_explicit_imports(CoordinateMaps;
    all_qualified_accesses_are_public = (; ignore = NON_PUBLIC_QUALIFIED))

const EXT = Base.get_extension(CoordinateMaps, :CoordinateMapsForwardDiffExt)
@test EXT isa Module
test_explicit_imports(EXT;
    all_qualified_accesses_are_public = (; ignore = NON_PUBLIC_QUALIFIED))
