using GeometricEquations
using GeometricEquations: check_methods
using Test

struct ZeroBasedMatrix{T} <: AbstractMatrix{T}
    data::Matrix{T}
end

Base.size(A::ZeroBasedMatrix) = size(A.data)
Base.axes(A::ZeroBasedMatrix) = (0:(size(A.data, 1) - 1), 0:(size(A.data, 2) - 1))
Base.getindex(A::ZeroBasedMatrix, i::Int, j::Int) = A.data[i + 1, j + 1]

struct ZeroBasedVector{T} <: AbstractVector{T}
    data::Vector{T}
end

Base.size(v::ZeroBasedVector) = size(v.data)
Base.axes(v::ZeroBasedVector) = (0:(length(v.data) - 1),)
Base.getindex(v::ZeroBasedVector, i::Int) = v.data[i + 1]
Base.setindex!(v::ZeroBasedVector, x, i::Int) = (v.data[i + 1] = x)

# Non-canonical Lotka-Volterra Poisson bracket P(t, q) = (1 + c*t) * q1 * q2 * [0 1; -1 0]
function lv_poisson(out, t, q, g, params)
    scale = (one(eltype(q)) + eltype(q)(0.25) * t) * q[1] * q[2]
    out[1] = scale * g[2]
    out[2] = -scale * g[1]
    return out
end

function lv_poisson_params(out, t, q, g, params)
    scale = (one(eltype(q)) + params.c * t) * q[1] * q[2]
    out[1] = scale * g[2]
    out[2] = -scale * g[1]
    return out
end

function lv_hamiltonian(t, q, params)
    T = eltype(q)
    return T(1.7) * q[1] - T(0.9) * log(q[1]) + T(1.3) * q[2] - T(0.6) * log(q[2])
end

function lv_hamiltonian_params(t, q, params)
    return params.a * q[1] - params.b * log(q[1]) + params.d * q[2] - params.e * log(q[2])
end

function lv_gradH(g, t, q, params)
    T = eltype(q)
    g[1] = T(1.7) - T(0.9) / q[1]
    g[2] = T(1.3) - T(0.6) / q[2]
    return g
end

function lv_gradH_params(g, t, q, params)
    g[1] = params.a - params.b / q[1]
    g[2] = params.d - params.e / q[2]
    return g
end

function lv_hessian(H, t, q, params)
    T = eltype(q)
    H[1, 1] = T(0.9) / q[1]^2
    H[1, 2] = zero(T)
    H[2, 1] = zero(T)
    H[2, 2] = T(0.6) / q[2]^2
    return H
end

function lv_hessian_params(H, t, q, params)
    T = eltype(q)
    H[1, 1] = params.b / q[1]^2
    H[1, 2] = zero(T)
    H[2, 1] = zero(T)
    H[2, 2] = params.e / q[2]^2
    return H
end

function lv_poisson_directional(out, t, q, g, dq, params)
    dscale = (one(eltype(q)) + eltype(q)(0.25) * t) * (dq[1] * q[2] + q[1] * dq[2])
    out[1] = dscale * g[2]
    out[2] = -dscale * g[1]
    return out
end

function lv_poisson_directional_params(out, t, q, g, dq, params)
    dscale = (one(eltype(q)) + params.c * t) * (dq[1] * q[2] + q[1] * dq[2])
    out[1] = dscale * g[2]
    out[2] = -dscale * g[1]
    return out
end

function lv_jacobian(J, t, q, params)
    T = eltype(q)
    f = one(T) + T(0.25) * t
    J[1, 1] = f * (T(1.3) * q[2] - T(0.6))
    J[1, 2] = f * T(1.3) * q[1]
    J[2, 1] = -f * T(1.7) * q[2]
    J[2, 2] = -f * (T(1.7) * q[1] - T(0.9))
    return J
end

function lv_jacobian_params(J, t, q, params)
    f = one(eltype(q)) + params.c * t
    J[1, 1] = f * (params.d * q[2] - params.e)
    J[1, 2] = f * params.d * q[1]
    J[2, 1] = -f * params.a * q[2]
    J[2, 2] = -f * (params.a * q[1] - params.b)
    return J
end

function lv_explicit_v(v, t, q, params)
    T = eltype(q)
    f = one(T) + T(0.25) * t
    v[1] = f * q[1] * (T(1.3) * q[2] - T(0.6))
    v[2] = -f * q[2] * (T(1.7) * q[1] - T(0.9))
    return v
end

function lv_custom_vbar(v, t, q, params)
    v[1] = 2 * q[1]
    v[2] = -3 * q[2]
    return v
end

function lv_casimir(t, q, params)
    return q[1] + q[2]
end

@testset "$(rpad("PoissonODE Exports and Hierarchy", 80))" begin
    for sym in (
        :PoissonODE, :PoissonODEProblem, :PoissonODEEnsemble,
        :MetriplecticODE, :MetriplecticODEProblem, :MetriplecticODEEnsemble,
        :haspoisson, :hasmetric, :hasentropy, :isconstantbracket
    )
        @test Base.isexported(GeometricEquations, sym)
    end

    @test PoissonODE <: AbstractEquationODE
    @test MetriplecticODE <: AbstractEquationODE
    @test !(PoissonODEProblem <: AbstractProblemODE)
    @test !(MetriplecticODEProblem <: AbstractProblemODE)

    # Existing equations keep false for all new traits
    ode = ODE((v, t, q, p) -> (v .= q))
    @test !haspoisson(ode)
    @test !hasmetric(ode)
    @test !hasentropy(ode)
    @test !isconstantbracket(ode)

    ode_prob = ODEProblem((v, t, q, p) -> (v .= q), (0.0, 1.0), 0.1, [1.0, 2.0])
    @test !haspoisson(ode_prob)
    @test !hasmetric(ode_prob)
    @test !hasentropy(ode_prob)
    @test !isconstantbracket(ode_prob)
end

@testset "$(rpad("PoissonODE Gradient-Free Mode and functions Contract", 80))" begin
    equ = PoissonODE(lv_poisson, lv_hamiltonian)
    prob = PoissonODEProblem(lv_poisson, lv_hamiltonian, (0.0, 1.0), 0.1, [1.5, 2.3])

    @test equation(prob) == equ
    @test equtype(prob) === PoissonODE
    @test haspoisson(equ) === true
    @test hashamiltonian(equ) === true
    @test hasmetric(equ) === false
    @test hasentropy(equ) === false
    @test isconstantbracket(equ) === false
    @test hasvectorfield(equ) === false
    @test hasinitialguess(equ) === false
    @test hassolution(equ) === false
    @test !hasinvariants(equ)
    @test !hasparameters(equ)
    @test !hasperiodicity(equ)

    # Problem forwards all traits identically
    @test haspoisson(prob) === true
    @test hashamiltonian(prob) === true
    @test hasmetric(prob) === false
    @test hasentropy(prob) === false
    @test isconstantbracket(prob) === false
    @test hasvectorfield(prob) === false
    @test hasinitialguess(prob) === false

    # functions(equ) and functions(prob) must NOT fall back to NamedTuple()
    f_equ = functions(equ)
    f_prob = functions(prob)
    @test !isempty(f_equ)
    @test f_equ == f_prob
    @test f_equ.poisson === lv_poisson
    @test f_equ.h === lv_hamiltonian
    @test f_equ.∇H === nothing
    @test f_equ.v === nothing
    @test f_equ.hessian === nothing
    @test f_equ.poisson_directional === nothing
    @test f_equ.jacobian === nothing
    @test initialguess(equ) == NamedTuple()
    @test initialguess(prob) == NamedTuple()
    @test solutions(equ) == NamedTuple()

    # 2-arg functions(equ, params) wraps active callbacks and preserves nothing
    f_bound = functions(equ, NullParameters())
    out = zeros(2)
    f_bound.poisson(out, 0.4, [1.5, 2.3], [0.7, -1.1])
    expected_out = zeros(2)
    lv_poisson(expected_out, 0.4, [1.5, 2.3], [0.7, -1.1], NullParameters())
    @test out == expected_out
    @test f_bound.h(0.4, [1.5, 2.3]) == lv_hamiltonian(0.4, [1.5, 2.3], NullParameters())
    @test f_bound.∇H === nothing
    @test f_bound.v === nothing
    @test f_bound.hessian === nothing
    @test f_bound.poisson_directional === nothing
    @test f_bound.jacobian === nothing

    # Wrong parameters refused by functions(equ, params)
    @test_throws r"^AssertionError: check_parameters" functions(equ, (c = 1.0,))

    # Guarded refusal of compute_vectorfields! and convert(ODEProblem, prob)
    st = initialstate(prob)
    @test_throws r"^ArgumentError: PoissonODEProblem has no initial guess" compute_vectorfields!(
        st, prob)
    @test_throws r"^ArgumentError: cannot convert PoissonODEProblem without vector field" convert(
        ODEProblem, prob)

    # show works cleanly
    s = sprint(show, equ)
    @test occursin("Poisson", s)
end

@testset "$(rpad("PoissonODE Auto-Derived Vector Field and Precisions", 80))" begin
    equ = PoissonODE(lv_poisson, lv_hamiltonian; ∇H = lv_gradH)

    @test hasvectorfield(equ) === true
    @test hasinitialguess(equ) === true
    @test isconstantbracket(equ) === false
    @test functions(equ).∇H === lv_gradH
    @test functions(equ).v !== nothing
    @test initialguess(equ).v == functions(equ).v

    # Explicit v̄ = nothing overrides default v̄ = v
    equ_no_ig = PoissonODE(lv_poisson, lv_hamiltonian; ∇H = lv_gradH, v̄ = nothing)
    @test hasvectorfield(equ_no_ig) === true
    @test hasinitialguess(equ_no_ig) === false
    @test initialguess(equ_no_ig) == NamedTuple()

    # Explicit v and custom v̄
    equ_explicit = PoissonODE(
        lv_poisson, lv_hamiltonian; v = lv_explicit_v, v̄ = lv_custom_vbar)
    @test hasvectorfield(equ_explicit) === true
    @test hasinitialguess(equ_explicit) === true
    @test functions(equ_explicit).v === lv_explicit_v
    @test initialguess(equ_explicit).v === lv_custom_vbar

    # Precision sweep: Float32, Float64, BigFloat (including StateVariable and periodic StateVariable)
    for T in (Float32, Float64, BigFloat)
        q0 = T[1.7, 2.3]
        t = T(0.4)
        prob = PoissonODEProblem(
            lv_poisson, lv_hamiltonian, (zero(T), one(T)), T(0.1), q0; ∇H = lv_gradH)
        @test datatype(prob) === T
        @test timetype(prob) === T

        v_derived = zeros(T, 2)
        v_ref = zeros(T, 2)
        functions(prob).v(v_derived, t, q0, NullParameters())
        lv_explicit_v(v_ref, t, q0, NullParameters())
        @test eltype(v_derived) === T
        @test isapprox(v_derived, v_ref; rtol = 8 * eps(T))

        # Test with StateVariable and compute_vectorfields!
        st = initialstate(prob)
        compute_vectorfields!(st, prob)
        v_ref0 = zeros(T, 2)
        lv_explicit_v(v_ref0, zero(T), q0, NullParameters())
        @test isapprox(collect(st.q̇), v_ref0; rtol = 8 * eps(T))

        # Periodic StateVariable inside derived v
        per = (T[0, 0], T[10, 10])
        sv_per = StateVariable(q0, per)
        v_per = zeros(T, 2)
        functions(prob).v(v_per, t, sv_per, NullParameters())
        @test isapprox(v_per, v_ref; rtol = 8 * eps(T))
    end

    # convert(ODEProblem, prob) succeeds when hasvectorfield
    params = (c = 0.35, a = 1.7, b = 0.9, d = 1.3, e = 0.6)
    per = ([0.0, 0.0], [10.0, 10.0])
    invs = (casimir = lv_casimir,)
    prob = PoissonODEProblem(
        lv_poisson_params, lv_hamiltonian_params, (0.0, 2.0), 0.05, [1.5, 2.1];
        ∇H = lv_gradH_params, parameters = params, periodicity = per, invariants = invs)
    ode_prob = convert(ODEProblem, prob)
    @test ode_prob isa ODEProblem
    @test timespan(ode_prob) == timespan(prob)
    @test timestep(ode_prob) == timestep(prob)
    @test initial_conditions(ode_prob) == initial_conditions(prob)
    @test parameters(ode_prob) == parameters(prob)
    @test periodicity(ode_prob) == periodicity(prob)
    @test invariants(ode_prob) == invariants(prob)

    v1 = zeros(2)
    v2 = zeros(2)
    functions(prob).v(v1, 0.5, [1.5, 2.1], params)
    functions(ode_prob).v(v2, 0.5, [1.5, 2.1], params)
    @test v1 == v2
end

@testset "$(rpad("PoissonODE Constant Matrix Bracket, Aliasing, and Equality", 80))" begin
    S_orig = [0.0 1.5; -1.5 0.0]
    S = copy(S_orig)
    equ = PoissonODE(S, lv_hamiltonian; ∇H = lv_gradH)
    prob = PoissonODEProblem(S, lv_hamiltonian, (0.0, 1.0), 0.1, [1.5, 2.3]; ∇H = lv_gradH)

    @test isconstantbracket(equ) === true
    @test isconstantbracket(prob) === true
    @test haspoisson(equ) === true
    @test hashamiltonian(equ) === true
    @test hasvectorfield(equ) === true
    @test hasinitialguess(equ) === true

    # Mutating caller's matrix S must NOT alter wrapped constant bracket
    S[1, 2] = 999.0
    S[2, 1] = -999.0
    g = [2.4, -3.7]
    out = zeros(2)
    functions(equ).poisson(out, 0.0, [1.5, 2.3], g, NullParameters())
    @test isapprox(out, S_orig * g; rtol = 8 * eps(Float64))

    # Matrix-free bracket with constant_bracket = true vs false
    equ_const_fn = PoissonODE(lv_poisson, lv_hamiltonian; constant_bracket = true)
    equ_var_fn = PoissonODE(lv_poisson, lv_hamiltonian; constant_bracket = false)
    @test isconstantbracket(equ_const_fn) === true
    @test isconstantbracket(equ_var_fn) === false
    @test equ_const_fn != equ_var_fn

    # Contradictory constant_bracket = false with constant matrix refused
    @test_throws r"^ArgumentError: constant_bracket cannot be false" PoissonODE(
        S_orig, lv_hamiltonian; constant_bracket = false)

    # Aliasing safety: out === g and overlapping views
    S3 = [0.4 2.5 -0.7; -2.5 0.3 1.8; 0.7 -1.8 -0.6]
    equ3 = PoissonODE(S3, (t, q, p) -> sum(abs2, q) / 2)
    p3 = functions(equ3).poisson

    g_alias = [1.3, -2.7, 4.1]
    expected3 = S3 * copy(g_alias)
    p3(g_alias, 0.0, g_alias, g_alias, NullParameters())
    @test isapprox(g_alias, expected3; rtol = 8 * eps(Float64))

    # StateVariable aliasing out === g
    sv_alias = StateVariable([1.3, -2.7, 4.1])
    p3(sv_alias, 0.0, sv_alias, sv_alias, NullParameters())
    @test isapprox(collect(sv_alias), expected3; rtol = 8 * eps(Float64))

    # Overlapping views: out = @view buf[2:3], g = @view buf[1:2] and reversed
    S2 = [1.2 2.5; -1.7 0.8]
    equ2 = PoissonODE(S2, lv_hamiltonian)
    p2 = functions(equ2).poisson

    buf1 = [1.3, -2.7, 4.1]
    expected_v1 = S2 * buf1[1:2]
    p2(@view(buf1[2:3]), 0.0, [1.0, 2.0], @view(buf1[1:2]), NullParameters())
    @test isapprox(buf1[2:3], expected_v1; rtol = 8 * eps(Float64))

    buf2 = [1.3, -2.7, 4.1]
    expected_v2 = S2 * buf2[2:3]
    p2(@view(buf2[1:2]), 0.0, [1.0, 2.0], @view(buf2[2:3]), NullParameters())
    @test isapprox(buf2[1:2], expected_v2; rtol = 8 * eps(Float64))

    # Equality and hash agree for independently constructed constant-matrix equations & problems
    equ_a = PoissonODE(copy(S_orig), lv_hamiltonian; ∇H = lv_gradH)
    equ_b = PoissonODE(copy(S_orig), lv_hamiltonian; ∇H = lv_gradH)
    equ_c = PoissonODE(2 * S_orig, lv_hamiltonian; ∇H = lv_gradH)
    @test equ_a == equ_b
    @test hash(equ_a) == hash(equ_b)
    @test equ_a != equ_c

    prob_a = PoissonODEProblem(
        copy(S_orig), lv_hamiltonian, (0.0, 1.0), 0.1, [1.5, 2.3]; ∇H = lv_gradH)
    prob_b = PoissonODEProblem(
        copy(S_orig), lv_hamiltonian, (0.0, 1.0), 0.1, [1.5, 2.3]; ∇H = lv_gradH)
    @test prob_a == prob_b

    # Mixed precision and hostile numeric scales on constant bracket
    for T in (Float32, Float64, BigFloat)
        ST = T[0 1.5; -1.5 0]
        equ_T = PoissonODE(ST, lv_hamiltonian; ∇H = lv_gradH)
        qT = T[1.7, 2.3]
        vT = zeros(T, 2)
        gT = zeros(T, 2)
        lv_gradH(gT, zero(T), qT, NullParameters())
        functions(equ_T).v(vT, zero(T), qT, NullParameters())
        @test eltype(vT) === T
        @test isapprox(vT, ST * gT; rtol = 8 * eps(T))

        for k in -8:4:8
            s = T(10)^k
            gs = T[s * T(1.3), -s * T(2.1)]
            out_s = zeros(T, 2)
            functions(equ_T).poisson(out_s, zero(T), qT, gs, NullParameters())
            @test all(isfinite, out_s)
            @test isapprox(out_s, ST * gs; rtol = 8 * eps(T))
        end

        for special in (zero(T), -zero(T), nextfloat(zero(T)), floatmin(T), eps(T), one(T))
            gs = T[special, -special]
            out_s = zeros(T, 2)
            functions(equ_T).poisson(out_s, zero(T), qT, gs, NullParameters())
            @test all(isfinite, out_s)
            @test isapprox(out_s, ST * gs; rtol = 8 * eps(T))
        end
    end
end

@testset "$(rpad("PoissonODE Optional Analytic Hooks and Parameters", 80))" begin
    params = (c = 0.35, a = 1.7, b = 0.9, d = 1.3, e = 0.6)
    ptypes = (c = Float64, a = Float64, b = Float64, d = Float64, e = Float64)
    invs = (casimir = lv_casimir,)
    per = ([0.0, 0.0], [10.0, 10.0])

    equ = PoissonODE(
        lv_poisson_params, lv_hamiltonian_params;
        ∇H = lv_gradH_params,
        v̄ = lv_custom_vbar,
        hessian = lv_hessian_params,
        poisson_directional = lv_poisson_directional_params,
        jacobian = lv_jacobian_params,
        invariants = invs,
        parameters = ptypes,
        periodicity = per
    )

    @test hasinvariants(equ)
    @test hasparameters(equ)
    @test hasperiodicity(equ)
    @test getperiodicity(equ) == BitArray([true, true])

    f = functions(equ)
    @test f.hessian === lv_hessian_params
    @test f.poisson_directional === lv_poisson_directional_params
    @test f.jacobian === lv_jacobian_params

    fb = functions(equ, params)
    q = [1.5, 2.3]
    g = [0.7, -1.1]
    dq = [0.2, -0.5]
    t = 0.4

    H1, H2 = zeros(2, 2), zeros(2, 2)
    fb.hessian(H1, t, q)
    lv_hessian_params(H2, t, q, params)
    @test H1 == H2

    d1, d2 = zeros(2), zeros(2)
    fb.poisson_directional(d1, t, q, g, dq)
    lv_poisson_directional_params(d2, t, q, g, dq, params)
    @test d1 == d2

    J1, J2 = zeros(2, 2), zeros(2, 2)
    fb.jacobian(J1, t, q)
    lv_jacobian_params(J2, t, q, params)
    @test J1 == J2

    invs_bound = invariants(equ, params)
    @test invs_bound.casimir(t, q) == lv_casimir(t, q, params)

    prob = PoissonODEProblem(
        lv_poisson_params, lv_hamiltonian_params, (0.0, 1.0), 0.1, q;
        ∇H = lv_gradH_params,
        v̄ = lv_custom_vbar,
        hessian = lv_hessian_params,
        poisson_directional = lv_poisson_directional_params,
        jacobian = lv_jacobian_params,
        invariants = invs,
        parameters = params,
        periodicity = per
    )
    @test periodicity(prob) == (q = per,)
    @test parameters(prob) == params
    @test functions(prob).hessian === lv_hessian_params
    @test functions(prob).poisson_directional === lv_poisson_directional_params
    @test functions(prob).jacobian === lv_jacobian_params
    @test initialguess(prob).v === lv_custom_vbar
end

@testset "$(rpad("PoissonODE Validation, Edge Cases, and check_methods", 80))" begin
    # Constant-matrix validation
    @test_throws r"^ArgumentError: constant bracket matrix must be square" PoissonODE(
        ones(2, 3), lv_hamiltonian)
    @test_throws r"^ArgumentError: constant bracket matrix must be square" PoissonODE(
        ones(3, 2), lv_hamiltonian)
    @test_throws r"^ArgumentError: constant bracket matrix entries must be finite" PoissonODE(
        [0.0 NaN; 0.0 0.0], lv_hamiltonian)
    @test_throws r"^ArgumentError: constant bracket matrix entries must be finite" PoissonODE(
        [0.0 Inf; 0.0 0.0], lv_hamiltonian)
    @test_throws r"^ArgumentError: constant bracket matrix entries must be finite" PoissonODE(
        [0.0 -Inf; 0.0 0.0], lv_hamiltonian)
    @test_throws r"^ArgumentError: offset arrays are not supported" PoissonODE(
        ZeroBasedMatrix([0.0 1.0; -1.0 0.0]), lv_hamiltonian)

    # Wrong vector lengths in _ConstantBracketAction throw DimensionMismatch without mutating out
    equ2 = PoissonODE([0.0 1.5; -1.5 0.0], lv_hamiltonian)
    p2 = functions(equ2).poisson

    out_sentinel = [7.0, 8.0]
    @test_throws r"^DimensionMismatch: constant bracket input vector g has length 3, expected 2" p2(
        out_sentinel, 0.0, [1.0, 2.0], [1.0, 2.0, 3.0], NullParameters())
    @test out_sentinel == [7.0, 8.0]

    out_short = [9.0]
    @test_throws r"^DimensionMismatch: constant bracket output vector out has length 1, expected 2" p2(
        out_short, 0.0, [1.0, 2.0], [1.0, 2.0], NullParameters())
    @test out_short == [9.0]

    # Non-1-based vectors refused
    @test_throws r"^ArgumentError: offset arrays are not supported" p2(
        ZeroBasedVector([0.0, 0.0]), 0.0, [1.0, 2.0], [1.0, 2.0], NullParameters())
    @test_throws r"^ArgumentError: offset arrays are not supported" p2(
        zeros(2), 0.0, [1.0, 2.0], ZeroBasedVector([1.0, 2.0]), NullParameters())

    # Empty 0-element and 1-element constant brackets succeed
    equ0 = PoissonODE(zeros(0, 0), (t, q, p) -> 0.0; ∇H = (g, t, q, p) -> g)
    out0 = Float64[]
    functions(equ0).poisson(out0, 0.0, Float64[], Float64[], NullParameters())
    @test isempty(out0)
    prob0 = PoissonODEProblem(
        zeros(0, 0), (t, q, p) -> 0.0, (0.0, 1.0), 0.1, Float64[]; ∇H = (g, t, q, p) -> g)
    @test datatype(prob0) === Float64

    equ1 = PoissonODE(fill(2.5, 1, 1), (t, q, p) -> q[1]^2 / 2; ∇H = (
        g, t, q, p) -> (g[1] = q[1]))
    out1 = zeros(1)
    functions(equ1).poisson(out1, 0.0, [3.0], [3.0], NullParameters())
    @test out1 == [7.5]
    v1 = zeros(1)
    functions(equ1).v(v1, 0.0, [3.0], NullParameters())
    @test v1 == [7.5]

    # check_methods enforcement for every required and optional callback
    bad_p(out, t, q, g) = out
    bad_h(t, q) = 0.0
    bad_g(g, t, q) = g
    bad_v(v, t, q) = v
    bad_vbar(v, t, q) = v
    bad_hess(H, t, q) = H
    bad_pdir(out, t, q, g, dq) = out
    bad_jac(J, t, q) = J

    ics = (q = StateVariable([1.5, 2.3]),)
    ts = (0.0, 1.0)
    np = NullParameters()

    @test !check_methods(PoissonODE(bad_p, lv_hamiltonian), ts, ics, np)
    @test_throws r"^AssertionError: check_methods" PoissonODEProblem(
        bad_p, lv_hamiltonian, ts, 0.1, [1.5, 2.3])

    @test !check_methods(PoissonODE(lv_poisson, bad_h), ts, ics, np)
    @test_throws r"^AssertionError: check_methods" PoissonODEProblem(
        lv_poisson, bad_h, ts, 0.1, [1.5, 2.3])

    @test !check_methods(PoissonODE(lv_poisson, lv_hamiltonian; ∇H = bad_g), ts, ics, np)
    @test_throws r"^AssertionError: check_methods" PoissonODEProblem(
        lv_poisson, lv_hamiltonian, ts, 0.1, [1.5, 2.3]; ∇H = bad_g)

    @test !check_methods(PoissonODE(lv_poisson, lv_hamiltonian; v = bad_v), ts, ics, np)
    @test_throws r"^AssertionError: check_methods" PoissonODEProblem(
        lv_poisson, lv_hamiltonian, ts, 0.1, [1.5, 2.3]; v = bad_v)

    @test !check_methods(PoissonODE(lv_poisson, lv_hamiltonian; v̄ = bad_vbar), ts, ics, np)
    @test_throws r"^AssertionError: check_methods" PoissonODEProblem(
        lv_poisson, lv_hamiltonian, ts, 0.1, [1.5, 2.3]; v̄ = bad_vbar)

    @test !check_methods(PoissonODE(lv_poisson, lv_hamiltonian; hessian = bad_hess), ts, ics, np)
    @test_throws r"^AssertionError: check_methods" PoissonODEProblem(
        lv_poisson, lv_hamiltonian, ts, 0.1, [1.5, 2.3]; hessian = bad_hess)

    @test !check_methods(
        PoissonODE(lv_poisson, lv_hamiltonian; poisson_directional = bad_pdir), ts, ics, np)
    @test_throws r"^AssertionError: check_methods" PoissonODEProblem(
        lv_poisson, lv_hamiltonian, ts, 0.1, [1.5, 2.3]; poisson_directional = bad_pdir)

    @test !check_methods(PoissonODE(lv_poisson, lv_hamiltonian; jacobian = bad_jac), ts, ics, np)
    @test_throws r"^AssertionError: check_methods" PoissonODEProblem(
        lv_poisson, lv_hamiltonian, ts, 0.1, [1.5, 2.3]; jacobian = bad_jac)
end

@testset "$(rpad("PoissonODEProblem and PoissonODEEnsemble", 80))" begin
    q1 = [1.5, 2.3]
    q2 = [2.1, 0.9]
    ics_tpl = [(q = StateVariable(q1),), (q = StateVariable(q2),)]
    ics_sva = [StateVariable(q1), StateVariable(q2)]
    ics_arr = [q1, q2]

    ens = PoissonODEEnsemble(
        lv_poisson, lv_hamiltonian, (0.0, 1.0), 0.1, ics_tpl; ∇H = lv_gradH)
    @test ens isa PoissonODEEnsemble
    @test equtype(ens) === PoissonODE
    @test nsamples(ens) == 2
    @test haspoisson(ens) === true
    @test hashamiltonian(ens) === true
    @test !isconstantbracket(ens)
    @test ens == PoissonODEEnsemble(
        lv_poisson, lv_hamiltonian, (0.0, 1.0), 0.1, ics_sva; ∇H = lv_gradH)
    @test ens == PoissonODEEnsemble(
        lv_poisson, lv_hamiltonian, (0.0, 1.0), 0.1, ics_arr; ∇H = lv_gradH)
    @test problem(ens, 1) ==
          PoissonODEProblem(lv_poisson, lv_hamiltonian, (0.0, 1.0), 0.1, q1; ∇H = lv_gradH)
    @test problem(ens, 2) ==
          PoissonODEProblem(lv_poisson, lv_hamiltonian, (0.0, 1.0), 0.1, q2; ∇H = lv_gradH)

    # Constant-matrix ensemble
    S = [0.0 1.5; -1.5 0.0]
    ens_c = PoissonODEEnsemble(S, lv_hamiltonian, (0.0, 1.0), 0.1, ics_arr; ∇H = lv_gradH)
    @test isconstantbracket(ens_c) === true
    @test length(collect(ens_c)) == 2
end
