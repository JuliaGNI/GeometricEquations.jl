using GeometricBase: VectorfieldVariable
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

function lv_hessian_params(H, t, q, params)
    T = eltype(q)
    H[1, 1] = params.b / q[1]^2
    H[1, 2] = zero(T)
    H[2, 1] = zero(T)
    H[2, 2] = params.e / q[2]^2
    return H
end

function lv_poisson_directional_params(out, t, q, g, dq, params)
    dscale = (one(eltype(q)) + params.c * t) * (dq[1] * q[2] + q[1] * dq[2])
    out[1] = dscale * g[2]
    out[2] = -dscale * g[1]
    return out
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

function lv_custom_vbar_params(v, t, q, params)
    v[1] = params.a * q[1]
    v[2] = -params.d * q[2]
    return v
end

function lv_casimir(t, q, params)
    return q[1] + q[2]
end

@testset "$(rpad("PoissonODE Exports and Hierarchy", 80))" begin
    for sym in (
        :PoissonODE, :PoissonODEProblem, :PoissonODEEnsemble,
        :MetriplecticODE, :MetriplecticODEProblem, :MetriplecticODEEnsemble,
        :haspoisson, :hasmetric, :hasentropy, :isconstantbracket, :isconstantmetric
    )
        @test Base.isexported(GeometricEquations, sym)
        @test sym in names(GeometricEquations)
    end
    @test !isdefined(GeometricEquations, :_isconstantmetric)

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
    @test isconstantmetric(ode) === false

    ode_prob = ODEProblem((v, t, q, p) -> (v .= q), (0.0, 1.0), 0.1, [1.0, 2.0])
    @test !haspoisson(ode_prob)
    @test !hasmetric(ode_prob)
    @test !hasentropy(ode_prob)
    @test !isconstantbracket(ode_prob)
    @test isconstantmetric(ode_prob) === false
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
    @test isconstantmetric(equ) === false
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
    @test isconstantmetric(prob) === false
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

    # compute_vectorfields! refuses when v !== nothing && v̄ === nothing, while convert succeeds
    prob_no_ig = PoissonODEProblem(
        lv_poisson, lv_hamiltonian, (0.0, 1.0), 0.1, [1.5, 2.3];
        ∇H = lv_gradH, v̄ = nothing)
    st_no_ig = initialstate(prob_no_ig)
    @test_throws r"^ArgumentError: PoissonODEProblem has no initial guess" compute_vectorfields!(
        st_no_ig, prob_no_ig)
    ode_no_ig = convert(ODEProblem, prob_no_ig)
    @test ode_no_ig isa ODEProblem
    @test !hasinitialguess(ode_no_ig)

    # Explicit v overrides auto-derived v even when ∇H is also supplied
    equ_override = PoissonODE(
        lv_poisson, lv_hamiltonian; ∇H = lv_gradH, v = lv_explicit_v)
    @test functions(equ_override).v === lv_explicit_v
    @test functions(equ_override).∇H === lv_gradH
    @test initialguess(equ_override).v === lv_explicit_v

    # v̄-only (v === nothing, v̄ !== nothing): convert refuses, compute_vectorfields! succeeds
    prob_vbar_only = PoissonODEProblem(
        lv_poisson, lv_hamiltonian, (0.0, 1.0), 0.1, [1.5, 2.3]; v̄ = lv_custom_vbar)
    @test !hasvectorfield(prob_vbar_only)
    @test hasinitialguess(prob_vbar_only)
    @test_throws r"^ArgumentError: cannot convert PoissonODEProblem without vector field" convert(
        ODEProblem, prob_vbar_only)
    st_vbar = initialstate(prob_vbar_only)
    compute_vectorfields!(st_vbar, prob_vbar_only)
    ref_vbar = zeros(2)
    lv_custom_vbar(ref_vbar, 0.0, [1.5, 2.3], NullParameters())
    @test collect(st_vbar.q̇) == ref_vbar

    # Derived v aliasing safety: v(q, t, q, params) on state-dependent bracket reading q[1] for out[2]
    function p_reads_q1(out, t, q, g, params)
        out[1] = (one(eltype(q)) + q[1] * q[2]) * g[2]
        out[2] = -(one(eltype(q)) + q[1] * q[2]) * g[1]
        return out
    end
    equ_al = PoissonODE(p_reads_q1, lv_hamiltonian; ∇H = lv_gradH)
    q_alias = [1.7, 2.3]
    v_ref_alias = zeros(2)
    functions(equ_al).v(v_ref_alias, 0.4, q_alias, NullParameters())
    functions(equ_al).v(q_alias, 0.4, q_alias, NullParameters())
    @test isapprox(q_alias, v_ref_alias; rtol = 8 * eps(Float64))

    sv_q_alias = StateVariable([1.7, 2.3])
    functions(equ_al).v(sv_q_alias, 0.4, sv_q_alias, NullParameters())
    @test isapprox(collect(sv_q_alias), v_ref_alias; rtol = 8 * eps(Float64))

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
    @test isconstantmetric(equ) === false
    @test isconstantmetric(prob) === false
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

    # StateVariable aliasing out === g and cross-wrapper aliasing
    sv_alias = StateVariable([1.3, -2.7, 4.1])
    p3(sv_alias, 0.0, sv_alias, sv_alias, NullParameters())
    @test isapprox(collect(sv_alias), expected3; rtol = 8 * eps(Float64))

    # out = buf, g = StateVariable(buf)
    buf_a = [1.3, -2.7, 4.1]
    sv_a = StateVariable(buf_a)
    p3(buf_a, 0.0, buf_a, sv_a, NullParameters())
    @test isapprox(buf_a, expected3; rtol = 8 * eps(Float64))

    # out = StateVariable(buf), g = buf
    buf_b = [1.3, -2.7, 4.1]
    sv_b = StateVariable(buf_b)
    p3(sv_b, 0.0, sv_b, buf_b, NullParameters())
    @test isapprox(collect(sv_b), expected3; rtol = 8 * eps(Float64))

    # Two distinct StateVariable wrappers over the same backing Vector
    buf_c = [1.3, -2.7, 4.1]
    sv_c1 = StateVariable(buf_c)
    sv_c2 = StateVariable(buf_c)
    p3(sv_c1, 0.0, sv_c1, sv_c2, NullParameters())
    @test isapprox(collect(sv_c1), expected3; rtol = 8 * eps(Float64))

    # Overlapping views: @view(buf[...]) vs @view(buf[...]) and cross-StateVariable views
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

    buf3 = [1.3, -2.7, 4.1]
    sv3 = StateVariable(buf3)
    p2(@view(sv3[2:3]), 0.0, [1.0, 2.0], @view(buf3[1:2]), NullParameters())
    @test isapprox(collect(sv3[2:3]), expected_v1; rtol = 8 * eps(Float64))

    buf4 = [1.3, -2.7, 4.1]
    sv4 = StateVariable(buf4)
    p2(@view(buf4[2:3]), 0.0, [1.0, 2.0], @view(sv4[1:2]), NullParameters())
    @test isapprox(buf4[2:3], expected_v1; rtol = 8 * eps(Float64))

    # Overlapping StateVariable(@view ...) wrappers
    z3 = fill(-Inf, 3)
    p3_inf = fill(Inf, 3)
    buf5 = [1.3, -2.7, 4.1]
    sv5_out = StateVariable(
        @view(buf5[2:3]), (@view(z3[2:3]), @view(p3_inf[2:3])), falses(2))
    sv5_g = StateVariable(
        @view(buf5[1:2]), (@view(z3[1:2]), @view(p3_inf[1:2])), falses(2))
    p2(sv5_out, 0.0, [1.0, 2.0], sv5_g, NullParameters())
    @test isapprox(collect(sv5_out), expected_v1; rtol = 8 * eps(Float64))

    # Reshaped array sharing Memory wrapped in StateVariable
    S4 = [0.1 1.2 -0.3 0.5; -1.2 0.2 0.7 -0.4; 0.3 -0.7 0.0 1.1; -0.5 0.4 -1.1 0.3]
    p4 = functions(PoissonODE(S4, (t, q, p) -> sum(abs2, q) / 2)).poisson
    buf_rs = [1.1, -2.3, 0.7, 3.5]
    expected_rs = S4 * copy(buf_rs)
    sv_rs1 = StateVariable(buf_rs)
    sv_rs2 = StateVariable(reshape(reshape(buf_rs, 2, 2), 4))
    p4(sv_rs1, 0.0, sv_rs1, sv_rs2, NullParameters())
    @test isapprox(collect(sv_rs1), expected_rs; rtol = 8 * eps(Float64))

    # Equality, isequal, and hash contract (including 0.0 vs -0.0)
    equ_a = PoissonODE(copy(S_orig), lv_hamiltonian; ∇H = lv_gradH)
    equ_b = PoissonODE(copy(S_orig), lv_hamiltonian; ∇H = lv_gradH)
    equ_c = PoissonODE(2 * S_orig, lv_hamiltonian; ∇H = lv_gradH)
    @test equ_a == equ_b
    @test isequal(equ_a, equ_b)
    @test hash(equ_a) == hash(equ_b)
    @test equ_a != equ_c
    @test !isequal(equ_a, equ_c)

    equ_pos = PoissonODE([0.0 1.5; -1.5 0.0], lv_hamiltonian; ∇H = lv_gradH)
    equ_neg = PoissonODE([-0.0 1.5; -1.5 -0.0], lv_hamiltonian; ∇H = lv_gradH)
    @test equ_pos == equ_neg
    @test !isequal(equ_pos, equ_neg)
    @test !isequal(functions(equ_pos).poisson, functions(equ_neg).poisson)
    @test !isequal(functions(equ_pos).v, functions(equ_neg).v)
    d_eq = Dict(equ_pos => :pos, equ_neg => :neg)
    @test d_eq[equ_pos] === :pos
    @test d_eq[equ_neg] === :neg

    equ_pos_gf = PoissonODE([0.0 1.5; -1.5 0.0], lv_hamiltonian)
    equ_neg_gf = PoissonODE([-0.0 1.5; -1.5 -0.0], lv_hamiltonian)
    @test equ_pos_gf == equ_neg_gf
    @test !isequal(equ_pos_gf, equ_neg_gf)

    prob_a = PoissonODEProblem(
        copy(S_orig), lv_hamiltonian, (0.0, 1.0), 0.1, [1.5, 2.3]; ∇H = lv_gradH)
    prob_b = PoissonODEProblem(
        copy(S_orig), lv_hamiltonian, (0.0, 1.0), 0.1, [1.5, 2.3]; ∇H = lv_gradH)
    @test prob_a == prob_b

    # Mixed-precision accumulation in _ConstantBracketAction (no premature narrowing or overflow)
    S_mix1 = Float64[1.0 1.0 1.0; 0.0 1.0 0.0; 0.0 0.0 1.0]
    p_mix1 = functions(PoissonODE(S_mix1, (t, q, p) -> 0.0)).poisson
    g_mix1 = Float64[1e8, 1.0, -1e8]
    out_mix1 = zeros(Float32, 3)
    p_mix1(out_mix1, 0.0, g_mix1, g_mix1, NullParameters())
    @test out_mix1 == Float32[1.0, 1.0, -1.0f8]

    S_mix2 = Float64[1.0 1.0 -1.0; 0.0 0.0 0.0; 0.0 0.0 0.0]
    p_mix2 = functions(PoissonODE(S_mix2, (t, q, p) -> 0.0)).poisson
    g_mix2 = Float32[1e8, 1.0, 1e8]
    out_mix2 = zeros(Float32, 3)
    p_mix2(out_mix2, 0.0, g_mix2, g_mix2, NullParameters())
    @test out_mix2 == Float32[1.0, 0.0, 0.0]

    S_mix3 = Float64[1e20 -1e20; 0.0 0.0]
    p_mix3 = functions(PoissonODE(S_mix3, (t, q, p) -> 0.0)).poisson
    g_mix3 = Float32[1e20, 1e20]
    out_mix3 = zeros(Float32, 2)
    p_mix3(out_mix3, 0.0, g_mix3, g_mix3, NullParameters())
    @test all(isfinite, out_mix3)
    @test out_mix3 == Float32[0.0, 0.0]

    S_wide = Float32[1.0f20 1.0f20; 0 0]
    p_wide = functions(PoissonODE(S_wide, (t, q, p) -> 0.0)).poisson
    g_wide = Float32[1.0f20, 1.0f20]
    out_wide = zeros(Float64, 2)
    p_wide(out_wide, 0.0, g_wide, g_wide, NullParameters())
    @test all(isfinite, out_wide)
    @test isapprox(out_wide, Float64.(S_wide) * Float64.(g_wide); rtol = 8 * eps(Float64))

    # Concrete wider accumulator preserves S * g signed-zero semantics and avoids pre-promotion wraparound
    for (TS, Tg, Tout) in (
        (Float64, Float32, Float32),
        (BigFloat, Float64, Float64),
        (BigFloat, Float32, Float32)
    )
        S_sz = TS[-zero(TS) -zero(TS); zero(TS) zero(TS)]
        p_sz = functions(PoissonODE(S_sz, (t, q, p) -> 0.0)).poisson
        g_sz = Tg[one(Tg), one(Tg)]
        out_sz = zeros(Tout, 2)
        p_sz(out_sz, 0.0, g_sz, g_sz, NullParameters())
        @test out_sz == zeros(Tout, 2)
        @test !signbit(out_sz[1])
        @test signbit(out_sz[1]) === signbit((S_sz * g_sz)[1])
    end

    S_sz1 = Float64[-0.0;;]
    p_sz1 = functions(PoissonODE(S_sz1, (t, q, p) -> 0.0)).poisson
    g_sz1 = Float32[1.0f0]
    out_sz1 = zeros(Float32, 1)
    p_sz1(out_sz1, 0.0, g_sz1, g_sz1, NullParameters())
    @test out_sz1 == Float32[0.0]
    @test !signbit(out_sz1[1])
    @test signbit(out_sz1[1]) === signbit((S_sz1 * g_sz1)[1])

    S_wrap = Complex{Int8}[100 + 0im 0; 0 0]
    p_wrap = functions(PoissonODE(S_wrap, (t, q, p) -> 0.0)).poisson
    g_wrap = Int8[2, 0]
    out_wrap = zeros(Float32, 2)
    p_wrap(out_wrap, 0.0, g_wrap, g_wrap, NullParameters())
    @test out_wrap == Float32[200.0, 0.0]

    # Abstract-eltype numeric Matrix{Any} bracket succeeds and preserves wider-output promotion
    S_any = Matrix{Any}([0.0 1.5; -1.5 0.0])
    p_any = functions(PoissonODE(S_any, lv_hamiltonian)).poisson
    out_any = zeros(2)
    p_any(out_any, 0.0, [1.0, 2.0], [2.0, -4.0], NullParameters())
    @test out_any == [-6.0, -3.0]

    out_any_abs = Vector{Any}(undef, 2)
    p_any(out_any_abs, 0.0, [1.0, 2.0], [2.0, -4.0], NullParameters())
    @test out_any_abs == [-6.0, -3.0]

    S_any_wide = Matrix{Any}(Float32[0 1.0f20; -1.0f20 0])
    p_any_wide = functions(PoissonODE(S_any_wide, (t, q, p) -> 0.0)).poisson
    g_any_wide = Float32[1.0f20, 1.0f20]
    out_any_wide = zeros(Float64, 2)
    p_any_wide(out_any_wide, 0.0, g_any_wide, g_any_wide, NullParameters())
    @test all(isfinite, out_any_wide)
    @test isapprox(
        out_any_wide, Float64.(Float32[0 1.0f20; -1.0f20 0]) * Float64.(g_any_wide);
        rtol = 8 * eps(Float64))

    S_any_wrap = Matrix{Any}(Complex{Int8}[100 + 0im 0; 0 0])
    p_any_wrap = functions(PoissonODE(S_any_wrap, (t, q, p) -> 0.0)).poisson
    out_any_wrap = zeros(Float32, 2)
    p_any_wrap(out_any_wrap, 0.0, Int8[2, 0], Int8[2, 0], NullParameters())
    @test out_any_wrap == Float32[200.0, 0.0]

    S_any_sz = Matrix{Any}(Float64[-0.0 -0.0; 0.0 0.0])
    p_any_sz = functions(PoissonODE(S_any_sz, (t, q, p) -> 0.0)).poisson
    out_any_sz = zeros(Float32, 2)
    p_any_sz(
        out_any_sz, 0.0, Float32[1.0f0, 1.0f0], Float32[1.0f0, 1.0f0], NullParameters())
    @test out_any_sz == Float32[0.0, 0.0]
    @test !signbit(out_any_sz[1])

    # Non-aliased constant bracket action allocates zero bytes for non-Vector AbstractVectors.
    # Skipped where a run forces --check-bounds=yes or code coverage.
    if Base.JLOptions().check_bounds == 0 && Base.JLOptions().code_coverage == 0
        function _min_allocated(f::F, args...; n::Int = 5) where {F}
            f(args...)
            best = typemax(Int)
            for _ in 1:n
                b = @allocated f(args...)
                b < best && (best = b)
            end
            return best
        end
        sink = Ref{Any}()
        @test _min_allocated(() -> (sink[] = Vector{Float64}(undef, 4))) > 0  # positive control
        S_alloc = [0.0 1.5; -1.5 0.0]
        p_alloc = functions(PoissonODE(S_alloc, lv_hamiltonian)).poisson
        q_sv = StateVariable([1.5, 2.3])
        g_sv = StateVariable([0.7, -1.1])
        out_sv = StateVariable(zeros(2))
        out_vf = VectorfieldVariable(zeros(2))
        g_vf = VectorfieldVariable([0.7, -1.1])
        buf_g = [0.0, 0.7, -1.1, 0.0]
        buf_out = zeros(4)
        g_view = @view buf_g[2:3]
        out_view = @view buf_out[2:3]
        np_alloc = NullParameters()
        @test _min_allocated(p_alloc, out_sv, 0.0, q_sv, g_sv, np_alloc) == 0
        @test _min_allocated(p_alloc, out_vf, 0.0, q_sv, g_sv, np_alloc) == 0
        @test _min_allocated(p_alloc, out_vf, 0.0, q_sv, g_vf, np_alloc) == 0
        @test _min_allocated(p_alloc, out_view, 0.0, q_sv, g_view, np_alloc) == 0
    end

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

        # Near floatmax(T) with sub-unit bracket stays finite
        ST_half = T[0 0.5; -0.5 0]
        p_half = functions(PoissonODE(ST_half, lv_hamiltonian)).poisson
        for extreme in (floatmax(T) / 2, floatmax(T))
            gs = T[extreme, -extreme]
            out_e = zeros(T, 2)
            p_half(out_e, zero(T), qT, gs, NullParameters())
            @test all(isfinite, out_e)
            @test isapprox(out_e, ST_half * gs; rtol = 8 * eps(T))
        end

        # Non-finite g entries propagate without crashing
        for bad in (T(Inf), -T(Inf), T(NaN))
            out_b = zeros(T, 2)
            p_half(out_b, zero(T), qT, T[bad, zero(T)], NullParameters())
            @test !all(isfinite, out_b)
        end
    end
end

@testset "$(rpad("PoissonODE Optional Analytic Hooks and Parameters", 80))" begin
    params = (c = 0.35, a = 1.7, b = 0.9, d = 1.3, e = 0.6)
    params2 = (c = 0.85, a = 2.4, b = 0.4, d = 0.8, e = 1.1)
    ptypes = (c = Float64, a = Float64, b = Float64, d = Float64, e = Float64)
    invs = (casimir = lv_casimir,)
    per = ([0.0, 0.0], [10.0, 10.0])

    equ = PoissonODE(
        lv_poisson_params, lv_hamiltonian_params;
        ∇H = lv_gradH_params,
        v̄ = lv_custom_vbar_params,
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
    fb2 = functions(equ, params2)
    q = [1.5, 2.3]
    g = [0.7, -1.1]
    dq = [0.2, -0.5]
    t = 0.4

    # Verify every callback in functions(equ, params) and initialguess(equ, params) forwards params
    p1, p2_ref, p_alt = zeros(2), zeros(2), zeros(2)
    fb.poisson(p1, t, q, g)
    lv_poisson_params(p2_ref, t, q, g, params)
    fb2.poisson(p_alt, t, q, g)
    @test p1 == p2_ref
    @test p1 != p_alt

    @test fb.h(t, q) == lv_hamiltonian_params(t, q, params)
    @test fb.h(t, q) != fb2.h(t, q)

    g1, g2_ref, g_alt = zeros(2), zeros(2), zeros(2)
    fb.∇H(g1, t, q)
    lv_gradH_params(g2_ref, t, q, params)
    fb2.∇H(g_alt, t, q)
    @test g1 == g2_ref
    @test g1 != g_alt

    v1, v2_ref, v_alt = zeros(2), zeros(2), zeros(2)
    fb.v(v1, t, q)
    f.v(v2_ref, t, q, params)
    fb2.v(v_alt, t, q)
    @test v1 == v2_ref
    @test v1 != v_alt

    vb1, vb2_ref, vb_alt = zeros(2), zeros(2), zeros(2)
    initialguess(equ, params).v(vb1, t, q)
    lv_custom_vbar_params(vb2_ref, t, q, params)
    initialguess(equ, params2).v(vb_alt, t, q)
    @test vb1 == vb2_ref
    @test vb1 != vb_alt

    H1, H2, H_alt = zeros(2, 2), zeros(2, 2), zeros(2, 2)
    fb.hessian(H1, t, q)
    lv_hessian_params(H2, t, q, params)
    fb2.hessian(H_alt, t, q)
    @test H1 == H2
    @test H1 != H_alt

    d1, d2, d_alt = zeros(2), zeros(2), zeros(2)
    fb.poisson_directional(d1, t, q, g, dq)
    lv_poisson_directional_params(d2, t, q, g, dq, params)
    fb2.poisson_directional(d_alt, t, q, g, dq)
    @test d1 == d2
    @test d1 != d_alt

    J1, J2, J_alt = zeros(2, 2), zeros(2, 2), zeros(2, 2)
    fb.jacobian(J1, t, q)
    lv_jacobian_params(J2, t, q, params)
    fb2.jacobian(J_alt, t, q)
    @test J1 == J2
    @test J1 != J_alt

    invs_bound = invariants(equ, params)
    @test invs_bound.casimir(t, q) == lv_casimir(t, q, params)

    prob = PoissonODEProblem(
        lv_poisson_params, lv_hamiltonian_params, (0.0, 1.0), 0.1, q;
        ∇H = lv_gradH_params,
        v̄ = lv_custom_vbar_params,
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
    @test initialguess(prob).v === lv_custom_vbar_params

    # Mixed-type periodicity matches ODE / promote_periodicity
    per_mixed = ([0, 0], [10.0, 10.0])
    ode_mixed = ODE(lv_explicit_v; periodicity = per_mixed)
    equ_mixed = PoissonODE(lv_poisson, lv_hamiltonian; periodicity = per_mixed)
    prob_mixed = PoissonODEProblem(
        lv_poisson, lv_hamiltonian, (0.0, 1.0), 0.1, q; periodicity = per_mixed)
    ens_mixed = PoissonODEEnsemble(
        lv_poisson, lv_hamiltonian, (0.0, 1.0), 0.1, [q, q]; periodicity = per_mixed)
    @test hasperiodicity(equ_mixed)
    @test periodicity(equ_mixed) == periodicity(ode_mixed)
    @test periodicity(prob_mixed) == (q = periodicity(ode_mixed),)
    @test periodicity(equation(ens_mixed)) == periodicity(ode_mixed)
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
    @test_throws r"^ArgumentError: constant bracket matrix entries must be finite" PoissonODE(
        Matrix{Any}([0.0 missing; 0.0 0.0]), lv_hamiltonian)
    @test_throws r"^ArgumentError: constant bracket matrix entries must be finite" PoissonODE(
        Matrix{Any}([0.0 nothing; 0.0 0.0]), lv_hamiltonian)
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

    # Constant-matrix dimension mismatch rejected by check_methods
    @test !check_methods(
        PoissonODE([0.0 1.5; -1.5 0.0], lv_hamiltonian), ts, (q = StateVariable([
            1.0, 2.0, 3.0]),), np)
    @test_throws r"^AssertionError: check_methods" PoissonODEProblem(
        [0.0 1.5; -1.5 0.0], lv_hamiltonian, ts, 0.1, [1.0, 2.0, 3.0])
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
    @test isconstantmetric(ens) === false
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
    @test isconstantmetric(ens_c) === false
    @test length(collect(ens_c)) == 2

    # Ensemble with per-sample parameters vector
    p_vec = [
        (c = 0.25, a = 1.7, b = 0.9, d = 1.3, e = 0.6),
        (c = 0.55, a = 2.1, b = 0.7, d = 1.1, e = 0.8)
    ]
    ens_p = PoissonODEEnsemble(
        lv_poisson_params, lv_hamiltonian_params, (0.0, 1.0), 0.1, ics_arr;
        ∇H = lv_gradH_params, parameters = p_vec)
    @test nsamples(ens_p) == 2
    @test parameters(problem(ens_p, 1)) == p_vec[1]
    @test parameters(problem(ens_p, 2)) == p_vec[2]
end
