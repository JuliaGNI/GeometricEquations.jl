struct _MetriplecticVectorField{
    PType <: OptionalCallable,
    MType <: Callable,
    GHType <: OptionalCallable,
    GSType <: Callable
} <: Function
    poisson::PType
    metric::MType
    ∇H::GHType
    ∇S::GSType
end

function (f::_MetriplecticVectorField{Nothing})(v, t, q, params)
    T = promote_type(eltype(v), eltype(q))
    g = fill!(similar(v, T), zero(T))
    f.∇S(g, t, q, params)
    if _might_alias(v, q)
        vm = fill!(similar(v, T), zero(T))
        f.metric(vm, t, q, g, params)
        v .= vm
    else
        f.metric(v, t, q, g, params)
    end
    return v
end

function (f::_MetriplecticVectorField)(v, t, q, params)
    T = promote_type(eltype(v), eltype(q))
    g = fill!(similar(v, T), zero(T))
    vp = fill!(similar(v, T), zero(T))
    vm = fill!(similar(v, T), zero(T))
    f.∇H(g, t, q, params)
    f.poisson(vp, t, q, g, params)
    fill!(g, zero(T))
    f.∇S(g, t, q, params)
    f.metric(vm, t, q, g, params)
    v .= vp .+ vm
    return v
end

function Base.:(==)(a::_MetriplecticVectorField, b::_MetriplecticVectorField)
    a.poisson == b.poisson && a.metric == b.metric && a.∇H == b.∇H && a.∇S == b.∇S
end

function Base.isequal(a::_MetriplecticVectorField, b::_MetriplecticVectorField)
    isequal(a.poisson, b.poisson) &&
        isequal(a.metric, b.metric) &&
        isequal(a.∇H, b.∇H) &&
        isequal(a.∇S, b.∇S)
end

function Base.hash(a::_MetriplecticVectorField, h::UInt)
    hash(a.poisson, hash(a.metric, hash(a.∇H, hash(a.∇S, hash(:_MetriplecticVectorField, h)))))
end

const metriplectic_ode_equations = raw"""
A metriplectic ordinary differential equation defines a coupled conservative-dissipative system
in the standard Morrison sign convention:
```math
\dot{q}(t) = P(t, q(t)) \nabla H(t, q(t)) + G(t, q(t)) \nabla S(t, q(t)) ,
```
where ``P(t, q)`` is a skew-symmetric Poisson structure operator, ``H(t, q)`` is the Hamiltonian,
``G(t, q)`` is a symmetric positive semidefinite metric operator, and ``S(t, q)`` is the entropy.
For purely dissipative gradient flows, ``P`` and ``H`` may both be omitted (`nothing`), reducing
the system to ``\dot{q}(t) = G(t, q(t)) \nabla S(t, q(t))``.
"""

const metriplectic_ode_functions = raw"""
The callbacks follow the `GeometricEquations` convention with output first and `params` last:
```julia
function poisson(out, t, q, g, params)
    # compute out = P(t, q, params) * g
end

function metric(out, t, q, g, params)
    # compute out = G(t, q, params) * g
end

function hamiltonian(t, q, params)
    return ...
end

function entropy(t, q, params)
    return ...
end
```
Optional callbacks, when supplied, have the interfaces:
```julia
∇H(g, t, q, params)
∇S(g, t, q, params)
v(v, t, q, params)
v̄(v, t, q, params)
hessian_H(H, t, q, params)
hessian_S(S, t, q, params)
poisson_directional(out, t, q, g, dq, params)
metric_directional(out, t, q, g, dq, params)
jacobian(J, t, q, params)
```
When `v` is omitted and every present generating potential has its gradient supplied (`∇S` always,
and `∇H` when `poisson !== nothing`), a default vector field `v` is derived that allocates
temporary scratch vectors per call. Performance-sensitive callers that require zero allocations
in `v` can supply `v` explicitly.
"""

@doc """
`MetriplecticODE`: Metriplectic Ordinary Differential Equation

$(metriplectic_ode_equations)

### Parameters

* `constP::Bool`: `true` when the Poisson structure `P` is present and constant, exposed via `isconstantbracket`
* `constG::Bool`: `true` when the metric operator `G` is constant, exposed via `isconstantmetric`
* `pType <: OptionalCallable`: type of `poisson`
* `mType <: Callable`: type of `metric`
* `hamType <: OptionalCallable`: type of `hamiltonian`
* `entType <: Callable`: type of `entropy`
* `gradHType <: OptionalCallable`: type of `∇H`
* `gradSType <: OptionalCallable`: type of `∇S`
* `vType <: OptionalCallable`: type of `v`
* `v̄Type <: OptionalCallable`: type of `v̄`
* `hessHType <: OptionalCallable`: type of `hessian_H`
* `hessSType <: OptionalCallable`: type of `hessian_S`
* `pdirType <: OptionalCallable`: type of `poisson_directional`
* `mdirType <: OptionalCallable`: type of `metric_directional`
* `jacType <: OptionalCallable`: type of `jacobian`
* `invType <: OptionalInvariants`: invariants type
* `parType <: OptionalParameters`: parameters type
* `perType <: OptionalPeriodicity`: periodicity type

### Fields

* `poisson`: optional matrix-free action `poisson(out, t, q, g, params)` or constant-matrix wrapper (`nothing` for purely dissipative systems)
* `metric`: matrix-free action `metric(out, t, q, g, params)` or constant-matrix wrapper
* `hamiltonian`: optional Hamiltonian ``H(t, q, \\text{params})`` (`nothing` for purely dissipative systems)
* `entropy`: entropy ``S(t, q, \\text{params})``
* `∇H`, `∇S`: optional in-place gradients of ``H`` and ``S``
* `v`: optional in-place vector field (auto-derived when omitted and all present gradients are supplied)
* `v̄`: optional initial-guess vector field (defaults to the effective `v`, including auto-derived `v`, when omitted; pass `v̄ = nothing` to disable)
* `hessian_H`, `hessian_S`: optional in-place Hessians of ``H`` and ``S``
* `poisson_directional`, `metric_directional`: optional directional derivatives of ``P(t, q) g`` and ``G(t, q) g`` with respect to ``q`` along ``\\delta q``
* `jacobian`: optional in-place Jacobian of ``v``
* `invariants`, `parameters`, `periodicity`: standard `GeometricEquation` fields

### Constructors

```julia
MetriplecticODE(poisson, metric, hamiltonian, entropy;
    ∇H = nothing, ∇S = nothing, v = nothing, v̄ = ...,
    hessian_H = nothing, hessian_S = nothing,
    poisson_directional = nothing, metric_directional = nothing, jacobian = nothing,
    constant_bracket = nothing, constant_metric = nothing,
    invariants = NullInvariants(), parameters = NullParameters(), periodicity = NullPeriodicity())

MetriplecticODE(metric, entropy; kwargs...)
```
When `v̄` is omitted, it defaults to the effective vector field `v` (including the auto-derived
vector field when `v === nothing` and all present gradients are supplied); pass `v̄ = nothing` to
omit the initial guess. Either `poisson` and `hamiltonian` are both provided, or both are `nothing`
(purely dissipative mode, also accessible via the 2-argument convenience constructor). Constant
square finite `AbstractMatrix` brackets are copied and wrapped automatically.

### Function Definitions

$(metriplectic_ode_functions)
"""
struct MetriplecticODE{
    constP, constG,
    pType <: OptionalCallable,
    mType <: Callable,
    hamType <: OptionalCallable,
    entType <: Callable,
    gradHType <: OptionalCallable,
    gradSType <: OptionalCallable,
    vType <: OptionalCallable,
    v̄Type <: OptionalCallable,
    hessHType <: OptionalCallable,
    hessSType <: OptionalCallable,
    pdirType <: OptionalCallable,
    mdirType <: OptionalCallable,
    jacType <: OptionalCallable,
    invType <: OptionalInvariants,
    parType <: OptionalParameters,
    perType <: OptionalPeriodicity
} <: AbstractEquationODE{invType, parType, perType}
    poisson::pType
    metric::mType
    hamiltonian::hamType
    entropy::entType
    ∇H::gradHType
    ∇S::gradSType
    v::vType
    v̄::v̄Type
    hessian_H::hessHType
    hessian_S::hessSType
    poisson_directional::pdirType
    metric_directional::mdirType
    jacobian::jacType
    invariants::invType
    parameters::parType
    periodicity::perType

    function MetriplecticODE(
            constP::Bool, constG::Bool,
            poisson, metric, hamiltonian, entropy,
            ∇H, ∇S, v, v̄,
            hessian_H, hessian_S, poisson_directional, metric_directional, jacobian,
            invariants, parameters, periodicity)
        (poisson === nothing) == (hamiltonian === nothing) ||
            throw(ArgumentError("poisson and hamiltonian must either both be provided or both be nothing"))
        if poisson === nothing
            ∇H === nothing ||
                throw(ArgumentError("∇H cannot be provided when poisson and hamiltonian are nothing"))
            hessian_H === nothing ||
                throw(ArgumentError("hessian_H cannot be provided when poisson and hamiltonian are nothing"))
            poisson_directional === nothing ||
                throw(ArgumentError("poisson_directional cannot be provided when poisson and hamiltonian are nothing"))
            constP &&
                throw(ArgumentError("constant_bracket cannot be true when poisson is nothing"))
        end
        _periodicity = promote_periodicity(periodicity)
        new{
            constP, constG,
            typeof(poisson), typeof(metric), typeof(hamiltonian), typeof(entropy),
            typeof(∇H), typeof(∇S), typeof(v), typeof(v̄),
            typeof(hessian_H), typeof(hessian_S),
            typeof(poisson_directional), typeof(metric_directional), typeof(jacobian),
            typeof(invariants), typeof(parameters), typeof(_periodicity)
        }(
            poisson, metric, hamiltonian, entropy,
            ∇H, ∇S, v, v̄,
            hessian_H, hessian_S, poisson_directional, metric_directional, jacobian,
            invariants, parameters, _periodicity)
    end
end

function MetriplecticODE(
        poisson::OptionalBracketInput,
        metric::BracketInput,
        hamiltonian::OptionalCallable,
        entropy::Callable;
        ∇H::OptionalCallable = nothing,
        ∇S::OptionalCallable = nothing,
        v::OptionalCallable = nothing,
        v̄::Union{_DefaultInitialGuess, OptionalCallable} = _DEFAULT_VBAR,
        hessian_H::OptionalCallable = nothing,
        hessian_S::OptionalCallable = nothing,
        poisson_directional::OptionalCallable = nothing,
        metric_directional::OptionalCallable = nothing,
        jacobian::OptionalCallable = nothing,
        constant_bracket::Union{Nothing, Bool} = nothing,
        constant_metric::Union{Nothing, Bool} = nothing,
        invariants::OptionalInvariants = NullInvariants(),
        parameters::OptionalParameters = NullParameters(),
        periodicity = NullPeriodicity())
    _poisson, constP = _wrap_bracket(
        poisson, constant_bracket, "poisson", "constant_bracket")
    _metric, constG = _wrap_bracket(
        metric, constant_metric, "metric", "constant_metric")
    _v = if v !== nothing
        v
    elseif _poisson === nothing && ∇S !== nothing
        _MetriplecticVectorField(nothing, _metric, nothing, ∇S)
    elseif _poisson !== nothing && ∇H !== nothing && ∇S !== nothing
        _MetriplecticVectorField(_poisson, _metric, ∇H, ∇S)
    else
        nothing
    end
    _v̄ = v̄ isa _DefaultInitialGuess ? _v : v̄
    MetriplecticODE(
        constP, constG,
        _poisson, _metric, hamiltonian, entropy,
        ∇H, ∇S, _v, _v̄,
        hessian_H, hessian_S, poisson_directional, metric_directional, jacobian,
        invariants, parameters, periodicity)
end

function MetriplecticODE(
        metric::BracketInput,
        entropy::Callable;
        ∇S::OptionalCallable = nothing,
        v::OptionalCallable = nothing,
        v̄::Union{_DefaultInitialGuess, OptionalCallable} = _DEFAULT_VBAR,
        hessian_S::OptionalCallable = nothing,
        metric_directional::OptionalCallable = nothing,
        jacobian::OptionalCallable = nothing,
        constant_metric::Union{Nothing, Bool} = nothing,
        invariants::OptionalInvariants = NullInvariants(),
        parameters::OptionalParameters = NullParameters(),
        periodicity = NullPeriodicity())
    MetriplecticODE(
        nothing, metric, nothing, entropy;
        ∇S, v, v̄, hessian_S, metric_directional, jacobian,
        constant_metric, invariants, parameters, periodicity)
end

function Base.:(==)(e1::MetriplecticODE, e2::MetriplecticODE)
    isconstantbracket(e1) == isconstantbracket(e2) &&
        isconstantmetric(e1) == isconstantmetric(e2) &&
        e1.poisson == e2.poisson &&
        e1.metric == e2.metric &&
        e1.hamiltonian == e2.hamiltonian &&
        e1.entropy == e2.entropy &&
        e1.∇H == e2.∇H &&
        e1.∇S == e2.∇S &&
        e1.v == e2.v &&
        e1.v̄ == e2.v̄ &&
        e1.hessian_H == e2.hessian_H &&
        e1.hessian_S == e2.hessian_S &&
        e1.poisson_directional == e2.poisson_directional &&
        e1.metric_directional == e2.metric_directional &&
        e1.jacobian == e2.jacobian &&
        e1.invariants == e2.invariants &&
        e1.parameters == e2.parameters &&
        e1.periodicity == e2.periodicity
end

function Base.isequal(e1::MetriplecticODE, e2::MetriplecticODE)
    isequal(isconstantbracket(e1), isconstantbracket(e2)) &&
        isequal(isconstantmetric(e1), isconstantmetric(e2)) &&
        isequal(e1.poisson, e2.poisson) &&
        isequal(e1.metric, e2.metric) &&
        isequal(e1.hamiltonian, e2.hamiltonian) &&
        isequal(e1.entropy, e2.entropy) &&
        isequal(e1.∇H, e2.∇H) &&
        isequal(e1.∇S, e2.∇S) &&
        isequal(e1.v, e2.v) &&
        isequal(e1.v̄, e2.v̄) &&
        isequal(e1.hessian_H, e2.hessian_H) &&
        isequal(e1.hessian_S, e2.hessian_S) &&
        isequal(e1.poisson_directional, e2.poisson_directional) &&
        isequal(e1.metric_directional, e2.metric_directional) &&
        isequal(e1.jacobian, e2.jacobian) &&
        isequal(e1.invariants, e2.invariants) &&
        isequal(e1.parameters, e2.parameters) &&
        isequal(e1.periodicity, e2.periodicity)
end

function Base.hash(e::MetriplecticODE, h::UInt)
    h = hash(:MetriplecticODE, h)
    h = hash(isconstantbracket(e), h)
    h = hash(isconstantmetric(e), h)
    h = hash(e.poisson, h)
    h = hash(e.metric, h)
    h = hash(e.hamiltonian, h)
    h = hash(e.entropy, h)
    h = hash(e.∇H, h)
    h = hash(e.∇S, h)
    h = hash(e.v, h)
    h = hash(e.v̄, h)
    h = hash(e.hessian_H, h)
    h = hash(e.hessian_S, h)
    h = hash(e.poisson_directional, h)
    h = hash(e.metric_directional, h)
    h = hash(e.jacobian, h)
    h = hash(e.invariants, h)
    h = hash(e.parameters, h)
    return hash(e.periodicity, h)
end

GeometricBase.invariants(equation::MetriplecticODE) = equation.invariants
GeometricBase.parameters(equation::MetriplecticODE) = equation.parameters
GeometricBase.periodicity(equation::MetriplecticODE) = equation.periodicity

hasmetric(::MetriplecticODE) = true
hasentropy(::MetriplecticODE) = true

haspoisson(::MetriplecticODE{constP, constG, <:Callable}) where {constP, constG} = true
haspoisson(::MetriplecticODE{constP, constG, <:Nothing}) where {constP, constG} = false

function hashamiltonian(::MetriplecticODE{
        constP, constG, pType, mType, <:Callable}) where {constP, constG, pType, mType}
    true
end
function hashamiltonian(::MetriplecticODE{
        constP, constG, pType, mType, <:Nothing}) where {constP, constG, pType, mType}
    false
end

function isconstantbracket(::MetriplecticODE{
        constP, constG, <:Callable}) where {constP, constG}
    constP
end
function isconstantbracket(::MetriplecticODE{
        constP, constG, <:Nothing}) where {constP, constG}
    false
end

isconstantmetric(::MetriplecticODE{constP, constG}) where {constP, constG} = constG

function hasvectorfield(::MetriplecticODE{
        constP, constG, pType, mType, hamType, entType,
        gradHType, gradSType,
        <:Callable}) where {
        constP, constG, pType, mType, hamType, entType, gradHType, gradSType}
    true
end
function hasvectorfield(::MetriplecticODE{
        constP, constG, pType, mType, hamType, entType,
        gradHType, gradSType,
        <:Nothing}) where {
        constP, constG, pType, mType, hamType, entType, gradHType, gradSType}
    false
end

function hasinitialguess(::MetriplecticODE{
        constP, constG, pType, mType, hamType, entType,
        gradHType, gradSType,
        vType,
        <:Callable}) where {
        constP, constG, pType, mType, hamType, entType, gradHType, gradSType, vType}
    true
end
function hasinitialguess(::MetriplecticODE{
        constP, constG, pType, mType, hamType, entType,
        gradHType, gradSType,
        vType,
        <:Nothing}) where {
        constP, constG, pType, mType, hamType, entType, gradHType, gradSType, vType}
    false
end

function Base.show(io::IO, equation::MetriplecticODE)
    print(io, "Metriplectic Ordinary Differential Equation (MetriplecticODE)", "\n")
    print(io, "\n")
    if haspoisson(equation)
        print(io, " Poisson bracket: P = ", equation.poisson,
            " (constant = ", isconstantbracket(equation), ")\n")
        print(io, " Hamiltonian: H = ", equation.hamiltonian, "\n")
    end
    print(io, " Metric bracket: G = ", equation.metric,
        " (constant = ", isconstantmetric(equation), ")\n")
    print(io, " Entropy: S = ", equation.entropy, "\n")
    if hasvectorfield(equation)
        print(io, " Vector field: v = ", equation.v, "\n")
    end
    print(io, "\n")
    print(io, " Invariants: \n")
    print(io, "   ", invariants(equation))
end

function check_methods(equ::MetriplecticODE, timespan, ics, params)
    if equ.poisson isa _ConstantBracketAction &&
       size(equ.poisson.matrix, 1) != length(ics.q)
        return false
    end
    if equ.metric isa _ConstantBracketAction &&
       size(equ.metric.matrix, 1) != length(ics.q)
        return false
    end
    vf = vectorfield(ics.q)
    t0 = timespan[begin]
    equ.poisson === nothing ||
        applicable(equ.poisson, vf, t0, ics.q, ics.q, params) || return false
    applicable(equ.metric, vf, t0, ics.q, ics.q, params) || return false
    equ.hamiltonian === nothing ||
        applicable(equ.hamiltonian, t0, ics.q, params) || return false
    applicable(equ.entropy, t0, ics.q, params) || return false
    equ.∇H === nothing || applicable(equ.∇H, vf, t0, ics.q, params) || return false
    equ.∇S === nothing || applicable(equ.∇S, vf, t0, ics.q, params) || return false
    equ.v === nothing || applicable(equ.v, vf, t0, ics.q, params) || return false
    equ.v̄ === nothing || applicable(equ.v̄, vf, t0, ics.q, params) || return false
    if equ.hessian_H !== nothing || equ.hessian_S !== nothing || equ.jacobian !== nothing
        mat = Matrix{eltype(ics.q)}(undef, 0, 0)
        equ.hessian_H === nothing ||
            applicable(equ.hessian_H, mat, t0, ics.q, params) || return false
        equ.hessian_S === nothing ||
            applicable(equ.hessian_S, mat, t0, ics.q, params) || return false
        equ.jacobian === nothing ||
            applicable(equ.jacobian, mat, t0, ics.q, params) || return false
    end
    equ.poisson_directional === nothing ||
        applicable(equ.poisson_directional, vf, t0, ics.q, ics.q, ics.q, params) ||
        return false
    equ.metric_directional === nothing ||
        applicable(equ.metric_directional, vf, t0, ics.q, ics.q, ics.q, params) ||
        return false
    return true
end

function _get_metric(equ::MetriplecticODE, params)
    (out, t, q, g) -> equ.metric(out, t, q, g, params)
end
_get_s(equ::MetriplecticODE, params) = (t, q) -> equ.entropy(t, q, params)
_get_∇S(equ::MetriplecticODE, params) = (g, t, q) -> equ.∇S(g, t, q, params)
_get_hessian_H(equ::MetriplecticODE, params) = (H, t, q) -> equ.hessian_H(H, t, q, params)
_get_hessian_S(equ::MetriplecticODE, params) = (S, t, q) -> equ.hessian_S(S, t, q, params)
function _get_metric_directional(equ::MetriplecticODE, params)
    (out, t, q, g, dq) -> equ.metric_directional(out, t, q, g, dq, params)
end

function _functions(equ::MetriplecticODE)
    (
        poisson = equ.poisson,
        metric = equ.metric,
        h = equ.hamiltonian,
        s = equ.entropy,
        ∇H = equ.∇H,
        ∇S = equ.∇S,
        v = equ.v,
        hessian_H = equ.hessian_H,
        hessian_S = equ.hessian_S,
        poisson_directional = equ.poisson_directional,
        metric_directional = equ.metric_directional,
        jacobian = equ.jacobian
    )
end

function _functions(equ::MetriplecticODE, params::OptionalParameters)
    (
        poisson = equ.poisson === nothing ? nothing : _get_poisson(equ, params),
        metric = _get_metric(equ, params),
        h = equ.hamiltonian === nothing ? nothing : _get_h(equ, params),
        s = _get_s(equ, params),
        ∇H = equ.∇H === nothing ? nothing : _get_∇H(equ, params),
        ∇S = equ.∇S === nothing ? nothing : _get_∇S(equ, params),
        v = equ.v === nothing ? nothing : _get_v(equ, params),
        hessian_H = equ.hessian_H === nothing ? nothing : _get_hessian_H(equ, params),
        hessian_S = equ.hessian_S === nothing ? nothing : _get_hessian_S(equ, params),
        poisson_directional = equ.poisson_directional === nothing ? nothing :
                              _get_poisson_directional(equ, params),
        metric_directional = equ.metric_directional === nothing ? nothing :
                             _get_metric_directional(equ, params),
        jacobian = equ.jacobian === nothing ? nothing : _get_jacobian(equ, params)
    )
end

GeometricBase.functions(equ::MetriplecticODE) = _functions(equ)

function GeometricBase.functions(equ::MetriplecticODE, params::OptionalParameters)
    @assert check_parameters(equ, params)
    return _functions(equ, params)
end

@doc """
`MetriplecticODEProblem`: Metriplectic Ordinary Differential Equation Problem

$(metriplectic_ode_equations)

The dynamical variable ``q`` with initial condition ``q_{0}`` takes values in ``\\mathbb{R}^{d}``.

### Constructors

```julia
MetriplecticODEProblem(poisson, metric, hamiltonian, entropy, timespan, timestep, ics...; kwargs...)
MetriplecticODEProblem(metric, entropy, timespan, timestep, ics...; kwargs...)
```
where `poisson` (optional) and `metric` are matrix-free bracket actions or constant square finite
`AbstractMatrix` instances, `hamiltonian` (optional) and `entropy` compute ``H`` and ``S``,
`timespan` is the time interval `(t₀, t₁)`, `timestep` is the step size, and `ics...` specify
the initial condition (`NamedTuple`, `StateVariable`, or `AbstractArray`).

For optional keyword arguments see [`MetriplecticODE`](@ref).

### Function Definitions

$(metriplectic_ode_functions)
"""
const MetriplecticODEProblem = EquationProblem{MetriplecticODE}

function MetriplecticODEProblem(
        poisson::OptionalBracketInput,
        metric::BracketInput,
        hamiltonian::OptionalCallable,
        entropy::Callable,
        timespan::_Timespan, timestep::Real, ics...;
        ∇H::OptionalCallable = nothing,
        ∇S::OptionalCallable = nothing,
        v::OptionalCallable = nothing,
        v̄::Union{_DefaultInitialGuess, OptionalCallable} = _DEFAULT_VBAR,
        hessian_H::OptionalCallable = nothing,
        hessian_S::OptionalCallable = nothing,
        poisson_directional::OptionalCallable = nothing,
        metric_directional::OptionalCallable = nothing,
        jacobian::OptionalCallable = nothing,
        constant_bracket::Union{Nothing, Bool} = nothing,
        constant_metric::Union{Nothing, Bool} = nothing,
        invariants::OptionalInvariants = NullInvariants(),
        parameters::OptionalParameters = NullParameters(),
        periodicity = NullPeriodicity())
    equ = MetriplecticODE(
        poisson, metric, hamiltonian, entropy;
        ∇H, ∇S, v, v̄,
        hessian_H, hessian_S, poisson_directional, metric_directional, jacobian,
        constant_bracket, constant_metric, invariants,
        parameters = parameter_types(parameters),
        periodicity)
    EquationProblem(equ, timespan, timestep, initialstate(equ, ics...), parameters)
end

function MetriplecticODEProblem(
        metric::BracketInput,
        entropy::Callable,
        timespan::_Timespan, timestep::Real, ics...;
        ∇S::OptionalCallable = nothing,
        v::OptionalCallable = nothing,
        v̄::Union{_DefaultInitialGuess, OptionalCallable} = _DEFAULT_VBAR,
        hessian_S::OptionalCallable = nothing,
        metric_directional::OptionalCallable = nothing,
        jacobian::OptionalCallable = nothing,
        constant_metric::Union{Nothing, Bool} = nothing,
        invariants::OptionalInvariants = NullInvariants(),
        parameters::OptionalParameters = NullParameters(),
        periodicity = NullPeriodicity())
    MetriplecticODEProblem(
        nothing, metric, nothing, entropy, timespan, timestep, ics...;
        ∇S, v, v̄, hessian_S, metric_directional, jacobian,
        constant_metric, invariants, parameters, periodicity)
end

@doc """
`MetriplecticODEEnsemble`: Metriplectic Ordinary Differential Equation Ensemble

$(metriplectic_ode_equations)

The dynamical variable ``q`` takes values in ``\\mathbb{R}^{d}``.

### Constructors

```julia
MetriplecticODEEnsemble(poisson, metric, hamiltonian, entropy, timespan, timestep, ics...; kwargs...)
MetriplecticODEEnsemble(metric, entropy, timespan, timestep, ics...; kwargs...)
```
For optional keyword arguments see [`MetriplecticODE`](@ref) and [`EnsembleProblem`](@ref GeometricEquations.EnsembleProblem).
"""
const MetriplecticODEEnsemble = EnsembleProblem{MetriplecticODE}

function MetriplecticODEEnsemble(
        poisson::OptionalBracketInput,
        metric::BracketInput,
        hamiltonian::OptionalCallable,
        entropy::Callable,
        timespan::_Timespan, timestep::Real, ics...;
        ∇H::OptionalCallable = nothing,
        ∇S::OptionalCallable = nothing,
        v::OptionalCallable = nothing,
        v̄::Union{_DefaultInitialGuess, OptionalCallable} = _DEFAULT_VBAR,
        hessian_H::OptionalCallable = nothing,
        hessian_S::OptionalCallable = nothing,
        poisson_directional::OptionalCallable = nothing,
        metric_directional::OptionalCallable = nothing,
        jacobian::OptionalCallable = nothing,
        constant_bracket::Union{Nothing, Bool} = nothing,
        constant_metric::Union{Nothing, Bool} = nothing,
        invariants::OptionalInvariants = NullInvariants(),
        parameters = NullParameters(),
        periodicity = NullPeriodicity())
    equ = MetriplecticODE(
        poisson, metric, hamiltonian, entropy;
        ∇H, ∇S, v, v̄,
        hessian_H, hessian_S, poisson_directional, metric_directional, jacobian,
        constant_bracket, constant_metric, invariants,
        parameters = parameter_types(parameters),
        periodicity)
    EnsembleProblem(equ, timespan, timestep, initialstate(equ, ics...), parameters)
end

function MetriplecticODEEnsemble(
        metric::BracketInput,
        entropy::Callable,
        timespan::_Timespan, timestep::Real, ics...;
        ∇S::OptionalCallable = nothing,
        v::OptionalCallable = nothing,
        v̄::Union{_DefaultInitialGuess, OptionalCallable} = _DEFAULT_VBAR,
        hessian_S::OptionalCallable = nothing,
        metric_directional::OptionalCallable = nothing,
        jacobian::OptionalCallable = nothing,
        constant_metric::Union{Nothing, Bool} = nothing,
        invariants::OptionalInvariants = NullInvariants(),
        parameters = NullParameters(),
        periodicity = NullPeriodicity())
    MetriplecticODEEnsemble(
        nothing, metric, nothing, entropy, timespan, timestep, ics...;
        ∇S, v, v̄, hessian_S, metric_directional, jacobian,
        constant_metric, invariants, parameters, periodicity)
end

# Shared protocol methods for PoissonODE and MetriplecticODE

const _PoissonOrMetriplecticODE = Union{PoissonODE, MetriplecticODE}
const _PoissonOrMetriplecticProblem = Union{PoissonODEProblem, MetriplecticODEProblem}

function initialstate(
        equ::_PoissonOrMetriplecticODE, t::InitialTime,
        ics::NamedTuple, params::OptionalParameters)
    (q = _statevariable(ics.q, periodicity(equ)),)
end

function initialstate(equ::_PoissonOrMetriplecticODE, q₀::InitialState)
    initialstate(equ, (q = q₀,))
end

function initialstate(equ::_PoissonOrMetriplecticODE, q₀::InitialStateVector)
    [initialstate(equ, q) for q in q₀]
end

function check_initial_conditions(::_PoissonOrMetriplecticODE, ics::NamedTuple)
    haskey(ics, :q) || return false
    typeof(ics.q) <: StateVariable || return false
    return true
end

function GeometricBase.datatype(equ::_PoissonOrMetriplecticODE, ics::NamedTuple)
    @assert check_initial_conditions(equ, ics)
    return eltype(ics.q)
end

function GeometricBase.arrtype(equ::_PoissonOrMetriplecticODE, ics::NamedTuple)
    @assert check_initial_conditions(equ, ics)
    typeof(ics.q)
end

function _get_poisson(equ::_PoissonOrMetriplecticODE, params)
    (out, t, q, g) -> equ.poisson(out, t, q, g, params)
end
_get_h(equ::_PoissonOrMetriplecticODE, params) = (t, q) -> equ.hamiltonian(t, q, params)
_get_∇H(equ::_PoissonOrMetriplecticODE, params) = (g, t, q) -> equ.∇H(g, t, q, params)
_get_v(equ::_PoissonOrMetriplecticODE, params) = (v, t, q) -> equ.v(v, t, q, params)
_get_v̄(equ::_PoissonOrMetriplecticODE, params) = (v, t, q) -> equ.v̄(v, t, q, params)
function _get_poisson_directional(equ::_PoissonOrMetriplecticODE, params)
    (out, t, q, g, dq) -> equ.poisson_directional(out, t, q, g, dq, params)
end
function _get_jacobian(equ::_PoissonOrMetriplecticODE, params)
    (J, t, q) -> equ.jacobian(J, t, q, params)
end
_get_invariant(::_PoissonOrMetriplecticODE, inv, params) = (t, q) -> inv(t, q, params)

_initialguess(equ::_PoissonOrMetriplecticODE) = (v = equ.v̄,)
function _initialguess(equ::_PoissonOrMetriplecticODE, params::OptionalParameters)
    (v = _get_v̄(equ, params),)
end

function GeometricBase.periodicity(prob::_PoissonOrMetriplecticProblem)
    (q = periodicity(equation(prob)),)
end

function compute_vectorfields!(state::State, prob::_PoissonOrMetriplecticProblem)
    hasinitialguess(prob) ||
        throw(ArgumentError("$(nameof(equtype(prob)))Problem has no initial guess vector field v̄"))
    initialguess(prob).v(state.q̇, state.t, state.q, parameters(prob))
end
