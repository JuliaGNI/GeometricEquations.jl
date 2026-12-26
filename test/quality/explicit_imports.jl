using ExplicitImports
using GeometricEquations
using Test

const NON_PUBLIC_IMPORTS = (
    :Callable,              # Base
    :AbstractStateVariable  # GeometricBase
)

const NON_PUBLIC_QUALIFIED = (
    :AbstractCartesianIndex, # Base
    :BitInteger,             # Base
    :unalias                 # Base
)

# Stale explicit imports, imports and qualified accesses through non-owning modules,
# non-public imports and qualified accesses outside the allowlists above, and
# self-qualified accesses.
test_explicit_imports(
    GeometricEquations;
    # the package relies on `using GeometricBase` (and `Parameters`, `Random` in `Tests`)
    no_implicit_imports = false,
    all_explicit_imports_are_public = (; ignore = NON_PUBLIC_IMPORTS),
    all_qualified_accesses_are_public = (; ignore = NON_PUBLIC_QUALIFIED)
)
