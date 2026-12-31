# GeometricEquations

[![Stable Docs](https://img.shields.io/badge/docs-stable-blue.svg)](https://JuliaGNI.github.io/GeometricEquations.jl/stable)
[![Latest Docs](https://img.shields.io/badge/docs-latest-blue.svg)](https://JuliaGNI.github.io/GeometricEquations.jl/latest)
[![License](https://img.shields.io/badge/license-MIT-blue.svg)](LICENSE.md)
[![Build Status](https://github.com/JuliaGNI/GeometricEquations.jl/actions/workflows/CI.yml/badge.svg)](https://github.com/JuliaGNI/GeometricEquations.jl/actions/workflows/CI.yml)
[![Coverage](https://codecov.io/gh/JuliaGNI/GeometricEquations.jl/branch/main/graph/badge.svg)](https://codecov.io/gh/JuliaGNI/GeometricEquations.jl)

*GeometricEquations.jl* defines structured equation, initial-value problem, and ensemble types for ordinary differential equations (ODEs), differential-algebraic equations (DAEs), stochastic differential equations (SDEs), and discrete Euler–Lagrange equations (DELEs). Each equation encapsulates vector fields, constraints, and geometric structure—such as Hamiltonians, Lagrangians, Poisson or metric brackets, entropy, invariants, periodicity, and parameter types—while problem and ensemble types pair an equation with a time span, time step, initial conditions, and parameters. The package serves as the problem specification layer for [GeometricIntegrators.jl](https://github.com/JuliaGNI/GeometricIntegrators.jl) and related JuliaGNI packages.

## Installation

*GeometricEquations.jl* requires Julia 1.12 or later. Install it from the Julia REPL:

```julia
using Pkg
Pkg.add("GeometricEquations")
```

## Overview

The package separates equation definitions from simulation data:

- **Equations** (`GeometricEquation`) store vector fields, constraints, structural functions, optional invariants, parameter types, and periodicity.
- **Problems** (`EquationProblem`, `SubstepProblem`) combine an equation with a time span, a time step, initial conditions, and optional parameters.
- **Ensembles** (`EnsembleProblem`) combine an equation with multiple sets of initial conditions or parameters, and support indexing and iteration over individual `EquationProblem` instances.

### Equation Hierarchy

Concrete equation types derive from `GeometricEquation` (via family abstract types such as `AbstractEquationODE`, `AbstractEquationPODE`, `AbstractEquationDAE`, `AbstractEquationPDAE`, `AbstractEquationSDE`, and `AbstractEquationPSDE`):

| Family | Concrete Equation Types | Problem Types | Ensemble Types |
| :--- | :--- | :--- | :--- |
| Ordinary differential equations | `ODE`, `IODE`, `PODE`, `HODE`, `LODE`, `SODE`, `PoissonODE`, `MetriplecticODE` | `ODEProblem`, `IODEProblem`, `PODEProblem`, `HODEProblem`, `LODEProblem`, `SODEProblem`, `PoissonODEProblem`, `MetriplecticODEProblem` | `ODEEnsemble`, `IODEEnsemble`, `PODEEnsemble`, `HODEEnsemble`, `LODEEnsemble`, `SODEEnsemble`, `PoissonODEEnsemble`, `MetriplecticODEEnsemble` |
| Differential-algebraic equations | `DAE`, `IDAE`, `PDAE`, `HDAE`, `LDAE` | `DAEProblem`, `IDAEProblem`, `PDAEProblem`, `HDAEProblem`, `LDAEProblem` | `DAEEnsemble`, `IDAEEnsemble`, `PDAEEnsemble`, `HDAEEnsemble`, `LDAEEnsemble` |
| Stochastic differential equations (Stratonovich) | `SDE`, `PSDE`, `SPSDE` | `SDEProblem`, `PSDEProblem`, `SPSDEProblem` | `SDEEnsemble`, `PSDEEnsemble`, `SPSDEEnsemble` |
| Discrete Euler–Lagrange equations | `DELE` | `DELEProblem` | `DELEEnsemble` |

Shared-interface problem union aliases (`AbstractProblemODE`, `AbstractProblemPODE`, `AbstractProblemIODE`, `AbstractProblemHODE`, `AbstractProblemLODE`, `AbstractProblemDAE`, `AbstractProblemPDAE`, `AbstractProblemIDAE`, `AbstractProblemSDE`, `AbstractProblemPSDE`, `AbstractProblemSPSDE`, and `AbstractProblemDELE`) group problem types for method dispatch, and `SubstepProblem` represents an individual substep of a split `SODEProblem`.

### Stochastic Processes

Stochastic equations represent Stratonovich systems driven by an `AbstractStochasticProcess`:

- `WienerProcess` describes an $m$-dimensional Wiener process whose increments are drawn by the integrator.
- `GridProcess` prescribes fixed increments for reproducible runs, method comparisons, and deterministic-limit checks.

The `noise` and `noisedims` accessors retrieve the driving process and its dimension from an equation or problem.

### Traits, Accessors, and State Wrappers

Query equation and problem structure with trait functions:

- `hasvectorfield`, `hassolution`, `hasinitialguess`, `hasprimary`, `hassecondary`
- `hasinvariants`, `hasparameters`, `hasperiodicity`
- `hashamiltonian`, `haslagrangian`, `haspoisson`, `hasmetric`, `hasentropy`, `isconstantbracket`, `isconstantmetric`

Inspect problem and equation data with `equation`, `functions`, `solutions`, `initialguess`, `invariants`, `parameters`, `periodicity`, `timespan`, `timestep`, `initialstate`, `initial_conditions`, `ntime`, and `nsamples`, and populate a state's vector fields in place with `compute_vectorfields!`. State and algebraic variables use `StateVariable` and `AlgebraicVariable`, and absent optional metadata uses the sentinel types `NullInvariants`, `NullParameters`, and `NullPeriodicity`.

## Quick Start

Define a canonical Hamiltonian harmonic oscillator, $\dot{q} = p$ and $\dot{p} = -\omega^2 q$, with Hamiltonian $H(q, p) = \frac{1}{2}(p^2 + \omega^2 q^2)$, as an `HODEProblem`:

```julia
using GeometricEquations

function v(v, t, q, p, params)
    v[1] = p[1]
end

function f(f, t, q, p, params)
    f[1] = -params.ω^2 * q[1]
end

hamiltonian(t, q, p, params) = (p[1]^2 + params.ω^2 * q[1]^2) / 2

prob = HODEProblem(
    v, f, hamiltonian,
    (0.0, 10.0), 0.1,
    [1.0], [0.0];
    parameters = (ω = 1.0,)
)

hashamiltonian(prob)  # true
ntime(prob)           # 100
```

To study multiple initial conditions with the same equation and parameters, construct an `HODEEnsemble`:

```julia
q₀ = [[1.0], [0.5], [0.25]]
p₀ = [[0.0], [0.0], [0.0]]

ens = HODEEnsemble(
    v, f, hamiltonian,
    (0.0, 10.0), 0.1,
    q₀, p₀;
    parameters = (ω = 1.0,)
)

nsamples(ens)         # 3
```

## Documentation and Ecosystem

Full manuals are hosted at [Stable Documentation](https://JuliaGNI.github.io/GeometricEquations.jl/stable) and [Latest Documentation](https://JuliaGNI.github.io/GeometricEquations.jl/latest), with dedicated sections covering:

- [Equations](https://JuliaGNI.github.io/GeometricEquations.jl/stable/equations/)
- [Problems](https://JuliaGNI.github.io/GeometricEquations.jl/stable/problems/)
- [Ensembles](https://JuliaGNI.github.io/GeometricEquations.jl/stable/ensembles/)
- [Stochastic Equations](https://JuliaGNI.github.io/GeometricEquations.jl/stable/stochastic/)
- [API Index](https://JuliaGNI.github.io/GeometricEquations.jl/stable/reference/)

*GeometricEquations.jl* works alongside other JuliaGNI packages:

- [GeometricBase.jl](https://github.com/JuliaGNI/GeometricBase.jl): shared abstract types and interface functions.
- [GeometricIntegrators.jl](https://github.com/JuliaGNI/GeometricIntegrators.jl): structure-preserving numerical integrators for ODE, DAE, and DELE problems.
- [StochasticIntegrators.jl](https://github.com/JuliaGNI/StochasticIntegrators.jl): structure-preserving integrators for Stratonovich SDE, PSDE, and SPSDE problems.
- [GeometricProblems.jl](https://github.com/JuliaGNI/GeometricProblems.jl): predefined benchmark equations, problems, and ensembles.
- [EulerLagrange.jl](https://github.com/JuliaGNI/EulerLagrange.jl): symbolic derivation and code generation of equations from action principles.

## Contributing

Contributions are welcome. See [CONTRIBUTING.md](CONTRIBUTING.md) for git hook setup and usage.
