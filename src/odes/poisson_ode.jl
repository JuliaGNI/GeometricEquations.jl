const BracketInput = Union{Callable, AbstractMatrix}
const OptionalBracketInput = Union{Nothing, Callable, AbstractMatrix}
const _Timespan = Union{Tuple, Number, AbstractArray}

struct _DefaultInitialGuess end
const _DEFAULT_VBAR = _DefaultInitialGuess()

struct _ConstantBracketAction{MT <: AbstractMatrix} <: Function
    matrix::MT

    function _ConstantBracketAction(S::AbstractMatrix)
        Base.require_one_based_indexing(S)
        size(S, 1) == size(S, 2) ||
            throw(ArgumentError("constant bracket matrix must be square, got size $(size(S))"))
        all(isfinite, S) ||
            throw(ArgumentError("constant bracket matrix entries must be finite"))
        M = copy(S)
        new{typeof(M)}(M)
    end
end

function (A::_ConstantBracketAction)(out::AbstractVector, t, q, g::AbstractVector, params)
    Base.require_one_based_indexing(out, g)
    n = size(A.matrix, 1)
    length(g) == n ||
        throw(DimensionMismatch("constant bracket input vector g has length $(length(g)), expected $n"))
    length(out) == n ||
        throw(DimensionMismatch("constant bracket output vector out has length $(length(out)), expected $n"))
    g_u = Base.unalias(out, g)
    fill!(out, zero(eltype(out)))
    S = A.matrix
    @inbounds for j in 1:n
        gj = g_u[j]
        for i in 1:n
            out[i] += S[i, j] * gj
        end
    end
    return out
end

Base.:(==)(a::_ConstantBracketAction, b::_ConstantBracketAction) = a.matrix == b.matrix
function Base.hash(a::_ConstantBracketAction, h::UInt)
    hash(a.matrix, hash(:_ConstantBracketAction, h))
end

function _wrap_bracket(
        B::AbstractMatrix, flag::Union{Nothing, Bool},
        name::AbstractString, flagname::AbstractString)
    flag === false &&
        throw(ArgumentError("$flagname cannot be false when $name is a constant AbstractMatrix"))
    return _ConstantBracketAction(B), true
end

function _wrap_bracket(
        B::Callable, flag::Union{Nothing, Bool},
        ::AbstractString, ::AbstractString)
    return B, something(flag, false)
end

function _wrap_bracket(
        ::Nothing, flag::Union{Nothing, Bool},
        name::AbstractString, flagname::AbstractString)
    flag === true &&
        throw(ArgumentError("$flagname cannot be true when $name is nothing"))
    return nothing, false
end

struct _PoissonVectorField{PType <: Callable, GType <: Callable} <: Function
    poisson::PType
    ∇H::GType
end

function (f::_PoissonVectorField)(v, t, q, params)
    T = promote_type(eltype(v), eltype(q))
    g = fill!(similar(v, T), zero(T))
    f.∇H(g, t, q, params)
    f.poisson(v, t, q, g, params)
    return v
end

function Base.:(==)(a::_PoissonVectorField, b::_PoissonVectorField)
    a.poisson == b.poisson && a.∇H == b.∇H
end
function Base.hash(a::_PoissonVectorField, h::UInt)
    hash(a.poisson, hash(a.∇H, hash(:_PoissonVectorField, h)))
end

const poisson_ode_equations = raw"""
A Poisson ordinary differential equation defines a non-canonical Hamiltonian system of the form
```math
\dot{q}(t) = P(t, q(t)) \nabla H(t, q(t)) ,
```
where ``P(t, q)`` is a skew-symmetric Poisson structure operator and ``H(t, q)`` is the Hamiltonian.
"""

const poisson_ode_functions = raw"""
The callbacks follow the `GeometricEquations` convention with output first and `params` last:
```julia
function poisson(out, t, q, g, params)
    # compute out = P(t, q, params) * g
end

function hamiltonian(t, q, params)
    return ...
end
```
Optional callbacks, when supplied, have the interfaces:
```julia
∇H(g, t, q, params)
v(v, t, q, params)
v̄(v, t, q, params)
hessian(H, t, q, params)
poisson_directional(out, t, q, g, dq, params)
jacobian(J, t, q, params)
```
When `v` is omitted and `∇H` is supplied, a default vector field `v!` is derived that computes
`∇H` into a freshly allocated temporary gradient vector and applies `poisson`. Performance-sensitive
callers that require zero allocations in `v!` can supply `v` explicitly.
"""

@doc """
`PoissonODE`: Non-Canonical Hamiltonian (Poisson) Ordinary Differential Equation

$(poisson_ode_equations)

### Parameters

* `constP::Bool`: `true` when the Poisson structure `P` is constant (state-independent), exposed via `isconstantbracket`
* `pType <: Callable`: type of `poisson`
* `hamType <: Callable`: type of `hamiltonian`
* `gradType <: OptionalCallable`: type of `∇H`
* `vType <: OptionalCallable`: type of `v`
* `v̄Type <: OptionalCallable`: type of `v̄`
* `hessType <: OptionalCallable`: type of `hessian`
* `pdirType <: OptionalCallable`: type of `poisson_directional`
* `jacType <: OptionalCallable`: type of `jacobian`
* `invType <: OptionalInvariants`: invariants type
* `parType <: OptionalParameters`: parameters type
* `perType <: OptionalPeriodicity`: periodicity type

### Fields

* `poisson`: matrix-free action `poisson(out, t, q, g, params)` computing ``P(t, q) g`` (or constant-matrix wrapper)
* `hamiltonian`: function computing the Hamiltonian ``H(t, q, \\text{params})``
* `∇H`: optional in-place gradient of the Hamiltonian
* `v`: optional in-place vector field (auto-derived from `poisson` and `∇H` when `v === nothing` and `∇H !== nothing`)
* `v̄`: optional initial-guess vector field (defaults to `v`)
* `hessian`: optional in-place Hessian of ``H``
* `poisson_directional`: optional directional derivative of ``P(t, q) g`` with respect to ``q`` along ``\\delta q``
* `jacobian`: optional in-place Jacobian of ``v``
* `invariants`: functions for the computation of invariants, either a `NamedTuple` or `NullInvariants`
* `parameters`: type constraints for parameters, either a `NamedTuple` or `NullParameters`
* `periodicity`: periodicity of the state vector `q`, either a 2-tuple of `AbstractArray`s or `NullPeriodicity`

### Constructors

```julia
PoissonODE(poisson, hamiltonian;
    ∇H = nothing, v = nothing, v̄ = v,
    hessian = nothing, poisson_directional = nothing, jacobian = nothing,
    constant_bracket = nothing,
    invariants = NullInvariants(), parameters = NullParameters(), periodicity = NullPeriodicity())
PoissonODE(S::AbstractMatrix, hamiltonian; kwargs...)
```
`constant_bracket` defaults to `false` for a callable `poisson` and `true` for a constant square
finite `AbstractMatrix` `S`, which is copied into an internal callable action.

### Function Definitions

$(poisson_ode_functions)
"""
struct PoissonODE{
    constP,
    pType <: Callable,
    hamType <: Callable,
    gradType <: OptionalCallable,
    vType <: OptionalCallable,
    v̄Type <: OptionalCallable,
    hessType <: OptionalCallable,
    pdirType <: OptionalCallable,
    jacType <: OptionalCallable,
    invType <: OptionalInvariants,
    parType <: OptionalParameters,
    perType <: OptionalPeriodicity
} <: AbstractEquationODE{invType, parType, perType}
    poisson::pType
    hamiltonian::hamType
    ∇H::gradType
    v::vType
    v̄::v̄Type
    hessian::hessType
    poisson_directional::pdirType
    jacobian::jacType
    invariants::invType
    parameters::parType
    periodicity::perType

    function PoissonODE(
            constP::Bool, poisson, hamiltonian, ∇H, v, v̄,
            hessian, poisson_directional, jacobian,
            invariants, parameters, periodicity)
        _periodicity = promote_periodicity(periodicity)
        new{
            constP, typeof(poisson), typeof(hamiltonian), typeof(∇H),
            typeof(v), typeof(v̄), typeof(hessian), typeof(poisson_directional),
            typeof(jacobian), typeof(invariants), typeof(parameters), typeof(_periodicity)
        }(
            poisson, hamiltonian, ∇H, v, v̄,
            hessian, poisson_directional, jacobian,
            invariants, parameters, _periodicity)
    end
end

function PoissonODE(
        poisson::BracketInput, hamiltonian::Callable;
        ∇H::OptionalCallable = nothing,
        v::OptionalCallable = nothing,
        v̄::Union{_DefaultInitialGuess, OptionalCallable} = _DEFAULT_VBAR,
        hessian::OptionalCallable = nothing,
        poisson_directional::OptionalCallable = nothing,
        jacobian::OptionalCallable = nothing,
        constant_bracket::Union{Nothing, Bool} = nothing,
        invariants::OptionalInvariants = NullInvariants(),
        parameters::OptionalParameters = NullParameters(),
        periodicity::OptionalPeriodicity = NullPeriodicity())
    _poisson, constP = _wrap_bracket(
        poisson, constant_bracket, "poisson", "constant_bracket")
    _v = v === nothing && ∇H !== nothing ? _PoissonVectorField(_poisson, ∇H) : v
    _v̄ = v̄ isa _DefaultInitialGuess ? _v : v̄
    PoissonODE(
        constP, _poisson, hamiltonian, ∇H, _v, _v̄,
        hessian, poisson_directional, jacobian,
        invariants, parameters, periodicity)
end

function Base.:(==)(e1::PoissonODE, e2::PoissonODE)
    isconstantbracket(e1) == isconstantbracket(e2) &&
        e1.poisson == e2.poisson &&
        e1.hamiltonian == e2.hamiltonian &&
        e1.∇H == e2.∇H &&
        e1.v == e2.v &&
        e1.v̄ == e2.v̄ &&
        e1.hessian == e2.hessian &&
        e1.poisson_directional == e2.poisson_directional &&
        e1.jacobian == e2.jacobian &&
        e1.invariants == e2.invariants &&
        e1.parameters == e2.parameters &&
        e1.periodicity == e2.periodicity
end

function Base.hash(e::PoissonODE, h::UInt)
    h = hash(:PoissonODE, h)
    h = hash(isconstantbracket(e), h)
    h = hash(e.poisson, h)
    h = hash(e.hamiltonian, h)
    h = hash(e.∇H, h)
    h = hash(e.v, h)
    h = hash(e.v̄, h)
    h = hash(e.hessian, h)
    h = hash(e.poisson_directional, h)
    h = hash(e.jacobian, h)
    h = hash(e.invariants, h)
    h = hash(e.parameters, h)
    return hash(e.periodicity, h)
end

GeometricBase.invariants(equation::PoissonODE) = equation.invariants
GeometricBase.parameters(equation::PoissonODE) = equation.parameters
GeometricBase.periodicity(equation::PoissonODE) = equation.periodicity

haspoisson(::PoissonODE) = true
hashamiltonian(::PoissonODE) = true
isconstantbracket(::PoissonODE{constP}) where {constP} = constP

function hasvectorfield(::PoissonODE{
        constP, pType, hamType, gradType, <:Callable}) where {
        constP, pType, hamType, gradType}
    true
end
function hasvectorfield(::PoissonODE{
        constP, pType, hamType, gradType, <:Nothing}) where {
        constP, pType, hamType, gradType}
    false
end

function hasinitialguess(::PoissonODE{
        constP, pType, hamType, gradType, vType,
        <:Callable}) where {
        constP, pType, hamType, gradType, vType}
    true
end
function hasinitialguess(::PoissonODE{
        constP, pType, hamType, gradType, vType,
        <:Nothing}) where {
        constP, pType, hamType, gradType, vType}
    false
end

function Base.show(io::IO, equation::PoissonODE)
    print(io, "Poisson Ordinary Differential Equation (PoissonODE)", "\n")
    print(io, "\n")
    print(io, " Poisson bracket: P = ", equation.poisson,
        " (constant = ", isconstantbracket(equation), ")\n")
    print(io, " Hamiltonian: H = ", equation.hamiltonian, "\n")
    if hasvectorfield(equation)
        print(io, " Vector field: v = ", equation.v, "\n")
    end
    print(io, "\n")
    print(io, " Invariants: \n")
    print(io, "   ", invariants(equation))
end

function initialstate(
        equ::PoissonODE, t::InitialTime, ics::NamedTuple, params::OptionalParameters)
    (q = _statevariable(ics.q, periodicity(equ)),)
end

function initialstate(equ::PoissonODE, q₀::InitialState)
    initialstate(equ, (q = q₀,))
end

function initialstate(equ::PoissonODE, q₀::InitialStateVector)
    [initialstate(equ, q) for q in q₀]
end

function check_initial_conditions(::PoissonODE, ics::NamedTuple)
    haskey(ics, :q) || return false
    typeof(ics.q) <: StateVariable || return false
    return true
end

function check_methods(equ::PoissonODE, timespan, ics, params)
    vf = vectorfield(ics.q)
    t0 = timespan[begin]
    applicable(equ.poisson, vf, t0, ics.q, ics.q, params) || return false
    applicable(equ.hamiltonian, t0, ics.q, params) || return false
    equ.∇H === nothing || applicable(equ.∇H, vf, t0, ics.q, params) || return false
    equ.v === nothing || applicable(equ.v, vf, t0, ics.q, params) || return false
    equ.v̄ === nothing || applicable(equ.v̄, vf, t0, ics.q, params) || return false
    if equ.hessian !== nothing || equ.jacobian !== nothing
        mat = Matrix{eltype(ics.q)}(undef, length(ics.q), length(ics.q))
        equ.hessian === nothing || applicable(equ.hessian, mat, t0, ics.q, params) ||
            return false
        equ.jacobian === nothing || applicable(equ.jacobian, mat, t0, ics.q, params) ||
            return false
    end
    equ.poisson_directional === nothing ||
        applicable(equ.poisson_directional, vf, t0, ics.q, ics.q, ics.q, params) ||
        return false
    return true
end

function GeometricBase.datatype(equ::PoissonODE, ics::NamedTuple)
    @assert check_initial_conditions(equ, ics)
    return eltype(ics.q)
end

function GeometricBase.arrtype(equ::PoissonODE, ics::NamedTuple)
    @assert check_initial_conditions(equ, ics)
    typeof(ics.q)
end

_get_poisson(equ::PoissonODE, params) = (out, t, q, g) -> equ.poisson(out, t, q, g, params)
_get_h(equ::PoissonODE, params) = (t, q) -> equ.hamiltonian(t, q, params)
_get_∇H(equ::PoissonODE, params) = (g, t, q) -> equ.∇H(g, t, q, params)
_get_v(equ::PoissonODE, params) = (v, t, q) -> equ.v(v, t, q, params)
_get_v̄(equ::PoissonODE, params) = (v, t, q) -> equ.v̄(v, t, q, params)
_get_hessian(equ::PoissonODE, params) = (H, t, q) -> equ.hessian(H, t, q, params)
function _get_poisson_directional(equ::PoissonODE, params)
    (out, t, q, g, dq) -> equ.poisson_directional(out, t, q, g, dq, params)
end
_get_jacobian(equ::PoissonODE, params) = (J, t, q) -> equ.jacobian(J, t, q, params)
_get_invariant(::PoissonODE, inv, params) = (t, q) -> inv(t, q, params)

function _functions(equ::PoissonODE)
    (
        poisson = equ.poisson,
        h = equ.hamiltonian,
        ∇H = equ.∇H,
        v = equ.v,
        hessian = equ.hessian,
        poisson_directional = equ.poisson_directional,
        jacobian = equ.jacobian
    )
end

function _functions(equ::PoissonODE, params::OptionalParameters)
    (
        poisson = _get_poisson(equ, params),
        h = _get_h(equ, params),
        ∇H = equ.∇H === nothing ? nothing : _get_∇H(equ, params),
        v = equ.v === nothing ? nothing : _get_v(equ, params),
        hessian = equ.hessian === nothing ? nothing : _get_hessian(equ, params),
        poisson_directional = equ.poisson_directional === nothing ? nothing :
                              _get_poisson_directional(equ, params),
        jacobian = equ.jacobian === nothing ? nothing : _get_jacobian(equ, params)
    )
end

GeometricBase.functions(equ::PoissonODE) = _functions(equ)

function GeometricBase.functions(equ::PoissonODE, params::OptionalParameters)
    @assert check_parameters(equ, params)
    return _functions(equ, params)
end

_initialguess(equ::PoissonODE) = (v = equ.v̄,)
_initialguess(equ::PoissonODE, params::OptionalParameters) = (v = _get_v̄(equ, params),)

@doc """
`PoissonODEProblem`: Poisson Ordinary Differential Equation Problem

$(poisson_ode_equations)

The dynamical variable ``q`` with initial condition ``q_{0}`` takes values in ``\\mathbb{R}^{d}``.

### Constructors

```julia
PoissonODEProblem(poisson, hamiltonian, timespan, timestep, ics; kwargs...)
PoissonODEProblem(poisson, hamiltonian, timespan, timestep, q₀::StateVariable; kwargs...)
PoissonODEProblem(poisson, hamiltonian, timespan, timestep, q₀::AbstractArray; kwargs...)
PoissonODEProblem(S::AbstractMatrix, hamiltonian, timespan, timestep, ics...; kwargs...)
```
where `poisson` is a matrix-free bracket action or a constant square finite `AbstractMatrix`,
`hamiltonian` computes the Hamiltonian ``H``, `timespan` is the time interval `(t₀, t₁)`,
`timestep` is the step size, and `ics` / `q₀` specify the initial condition.

For optional keyword arguments (`∇H`, `v`, `v̄`, `hessian`, `poisson_directional`, `jacobian`,
`constant_bracket`, `invariants`, `parameters`, `periodicity`) see [`PoissonODE`](@ref).

### Function Definitions

$(poisson_ode_functions)
"""
const PoissonODEProblem = EquationProblem{PoissonODE}

function PoissonODEProblem(
        poisson::BracketInput, hamiltonian::Callable,
        timespan::_Timespan, timestep::Real, ics...;
        ∇H::OptionalCallable = nothing,
        v::OptionalCallable = nothing,
        v̄::Union{_DefaultInitialGuess, OptionalCallable} = _DEFAULT_VBAR,
        hessian::OptionalCallable = nothing,
        poisson_directional::OptionalCallable = nothing,
        jacobian::OptionalCallable = nothing,
        constant_bracket::Union{Nothing, Bool} = nothing,
        invariants::OptionalInvariants = NullInvariants(),
        parameters::OptionalParameters = NullParameters(),
        periodicity::OptionalPeriodicity = NullPeriodicity())
    equ = PoissonODE(
        poisson, hamiltonian;
        ∇H, v, v̄, hessian, poisson_directional, jacobian,
        constant_bracket, invariants,
        parameters = parameter_types(parameters),
        periodicity)
    EquationProblem(equ, timespan, timestep, initialstate(equ, ics...), parameters)
end

GeometricBase.periodicity(prob::PoissonODEProblem) = (q = periodicity(equation(prob)),)

function compute_vectorfields!(state::State, prob::PoissonODEProblem)
    hasinitialguess(prob) ||
        throw(ArgumentError("PoissonODEProblem has no initial guess vector field v̄"))
    initialguess(prob).v(state.q̇, state.t, state.q, parameters(prob))
end

@doc """
`PoissonODEEnsemble`: Poisson Ordinary Differential Equation Ensemble

$(poisson_ode_equations)

The dynamical variable ``q`` takes values in ``\\mathbb{R}^{d}``.

### Constructors

```julia
PoissonODEEnsemble(poisson, hamiltonian, timespan, timestep, ics::AbstractVector{<:NamedTuple}; kwargs...)
PoissonODEEnsemble(poisson, hamiltonian, timespan, timestep, q₀::AbstractVector{<:StateVariable}; kwargs...)
PoissonODEEnsemble(poisson, hamiltonian, timespan, timestep, q₀::AbstractVector{<:AbstractArray}; kwargs...)
PoissonODEEnsemble(S::AbstractMatrix, hamiltonian, timespan, timestep, ics...; kwargs...)
```
For optional keyword arguments see [`PoissonODE`](@ref) and [`EnsembleProblem`](@ref GeometricEquations.EnsembleProblem).
"""
const PoissonODEEnsemble = EnsembleProblem{PoissonODE}

function PoissonODEEnsemble(
        poisson::BracketInput, hamiltonian::Callable,
        timespan::_Timespan, timestep::Real, ics...;
        ∇H::OptionalCallable = nothing,
        v::OptionalCallable = nothing,
        v̄::Union{_DefaultInitialGuess, OptionalCallable} = _DEFAULT_VBAR,
        hessian::OptionalCallable = nothing,
        poisson_directional::OptionalCallable = nothing,
        jacobian::OptionalCallable = nothing,
        constant_bracket::Union{Nothing, Bool} = nothing,
        invariants::OptionalInvariants = NullInvariants(),
        parameters = NullParameters(),
        periodicity::OptionalPeriodicity = NullPeriodicity())
    equ = PoissonODE(
        poisson, hamiltonian;
        ∇H, v, v̄, hessian, poisson_directional, jacobian,
        constant_bracket, invariants,
        parameters = parameter_types(parameters),
        periodicity)
    EnsembleProblem(equ, timespan, timestep, initialstate(equ, ics...), parameters)
end
