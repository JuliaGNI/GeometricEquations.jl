```@meta
CurrentModule = GeometricEquations
```

# Geometric Equation Problems

```@docs
GeometricProblem
EquationProblem
```

The number of time steps of a problem, `ntime(problem)`, follows one counting rule, which is
public but not exported:

```@docs
GeometricEquations.ntimesteps
```


## Ordinary Differential Equation Problems

- [`ODEProblem`](@ref)
- [`PODEProblem`](@ref)
- [`HODEProblem`](@ref)
- [`IODEProblem`](@ref)
- [`LODEProblem`](@ref)
- [`SODEProblem`](@ref)
- [`PoissonODEProblem`](@ref)
- [`MetriplecticODEProblem`](@ref)

```@docs
ODEProblem
PODEProblem
HODEProblem
IODEProblem
LODEProblem
SODEProblem
PoissonODEProblem
MetriplecticODEProblem
```


## Differential Algebraic Equation Problems

- [`DAEProblem`](@ref)
- [`PDAEProblem`](@ref)
- [`HDAEProblem`](@ref)
- [`IDAEProblem`](@ref)
- [`LDAEProblem`](@ref)

```@docs
DAEProblem
PDAEProblem
HDAEProblem
IDAEProblem
LDAEProblem
```


## Stochastic Differential Equation Problems

- [`SDEProblem`](@ref)
- [`PSDEProblem`](@ref)
- [`SPSDEProblem`](@ref)

```@docs
SDEProblem
PSDEProblem
SPSDEProblem
```


## Discrete Equation Problems

- [`DELEProblem`](@ref)

```@docs
DELEProblem
```
