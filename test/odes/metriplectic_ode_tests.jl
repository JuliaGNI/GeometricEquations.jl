using GeometricEquations
using GeometricEquations: check_methods
using Test

struct ZeroBasedMatM{T} <: AbstractMatrix{T}
    data::Matrix{T}
end

Base.size(A::ZeroBasedMatM) = size(A.data)
Base.axes(A::ZeroBasedMatM) = (0:(size(A.data, 1) - 1), 0:(size(A.data, 2) - 1))
Base.getindex(A::ZeroBasedMatM, i::Int, j::Int) = A.data[i + 1, j + 1]

# Non-trivial 3D metriplectic system (asymmetric, nonlinear, time-dependent):
# P(t, q) * g = (1 + 0.3 * t) * (q × g)
# G(t, q) * g = (1 + 0.2 * t) * (g * (q⋅q) - q * (q⋅g)) * 0.5  (symmetric PSD projection)
# H(t, q) = 0.5 * (1.7 * q1^2 + 2.3 * q2^2 + 3.1 * q3^2)
# S(t, q) = 0.5 * (0.8 * q1^2 + 1.4 * q2^2 + 2.6 * q3^2)
function mp_poisson(out, t, q, g, params)
    T = eltype(q)
    f = one(T) + T(0.3) * t
    out[1] = f * (q[2] * g[3] - q[3] * g[2])
    out[2] = f * (q[3] * g[1] - q[1] * g[3])
    out[3] = f * (q[1] * g[2] - q[2] * g[1])
    return out
end

function mp_metric(out, t, q, g, params)
    T = eltype(q)
    f = T(0.5) * (one(T) + T(0.2) * t)
    qq = q[1]^2 + q[2]^2 + q[3]^2
    qg = q[1] * g[1] + q[2] * g[2] + q[3] * g[3]
    out[1] = f * (qq * g[1] - qg * q[1])
    out[2] = f * (qq * g[2] - qg * q[2])
    out[3] = f * (qq * g[3] - qg * q[3])
    return out
end

function mp_hamiltonian(t, q, params)
    T = eltype(q)
    return T(0.5) * (T(1.7) * q[1]^2 + T(2.3) * q[2]^2 + T(3.1) * q[3]^2)
end

function mp_entropy(t, q, params)
    T = eltype(q)
    return T(0.5) * (T(0.8) * q[1]^2 + T(1.4) * q[2]^2 + T(2.6) * q[3]^2)
end

function mp_gradH(g, t, q, params)
    T = eltype(q)
    g[1] = T(1.7) * q[1]
    g[2] = T(2.3) * q[2]
    g[3] = T(3.1) * q[3]
    return g
end

function mp_gradS(g, t, q, params)
    T = eltype(q)
    g[1] = T(0.8) * q[1]
    g[2] = T(1.4) * q[2]
    g[3] = T(2.6) * q[3]
    return g
end

function mp_hessH(H, t, q, params)
    T = eltype(q)
    fill!(H, zero(T))
    H[1, 1] = T(1.7)
    H[2, 2] = T(2.3)
    H[3, 3] = T(3.1)
    return H
end

function mp_hessS(S, t, q, params)
    T = eltype(q)
    fill!(S, zero(T))
    S[1, 1] = T(0.8)
    S[2, 2] = T(1.4)
    S[3, 3] = T(2.6)
    return S
end

function mp_pdir(out, t, q, g, dq, params)
    T = eltype(q)
    f = one(T) + T(0.3) * t
    out[1] = f * (dq[2] * g[3] - dq[3] * g[2])
    out[2] = f * (dq[3] * g[1] - dq[1] * g[3])
    out[3] = f * (dq[1] * g[2] - dq[2] * g[1])
    return out
end

function mp_mdir(out, t, q, g, dq, params)
    T = eltype(q)
    f = T(0.5) * (one(T) + T(0.2) * t)
    dqq = 2 * (q[1] * dq[1] + q[2] * dq[2] + q[3] * dq[3])
    qg = q[1] * g[1] + q[2] * g[2] + q[3] * g[3]
    dqg = dq[1] * g[1] + dq[2] * g[2] + dq[3] * g[3]
    out[1] = f * (dqq * g[1] - dqg * q[1] - qg * dq[1])
    out[2] = f * (dqq * g[2] - dqg * q[2] - qg * dq[2])
    out[3] = f * (dqq * g[3] - dqg * q[3] - qg * dq[3])
    return out
end

function mp_jac(J, t, q, params)
    T = eltype(q)
    fill!(J, zero(T))
    J[1, 1] = T(1.0)
    J[2, 2] = T(2.0)
    J[3, 3] = T(3.0)
    return J
end

function mp_metric_params(out, t, q, g, params)
    out .= params.γ .* g
    return out
end

function mp_entropy_params(t, q, params)
    return params.α * sum(abs2, q) / 2
end

function mp_gradS_params(g, t, q, params)
    g .= params.α .* q
    return g
end

function mp_invariant(t, q, params)
    return q[1]^2 + q[2]^2 + q[3]^2
end

@testset "$(rpad("MetriplecticODE Full System and Morrison Sign Convention", 80))" begin
    equ = MetriplecticODE(
        mp_poisson, mp_metric, mp_hamiltonian, mp_entropy;
        ∇H = mp_gradH, ∇S = mp_gradS)
    prob = MetriplecticODEProblem(
        mp_poisson, mp_metric, mp_hamiltonian, mp_entropy,
        (0.0, 1.0), 0.1, [1.2, -0.7, 2.1];
        ∇H = mp_gradH, ∇S = mp_gradS)

    @test equation(prob) == equ
    @test equtype(prob) === MetriplecticODE
    @test haspoisson(equ) === true
    @test hashamiltonian(equ) === true
    @test hasmetric(equ) === true
    @test hasentropy(equ) === true
    @test isconstantbracket(equ) === false
    @test hasvectorfield(equ) === true
    @test hasinitialguess(equ) === true
    @test hassolution(equ) === false

    # Forwarded on MetriplecticODEProblem
    @test haspoisson(prob) === true
    @test hashamiltonian(prob) === true
    @test hasmetric(prob) === true
    @test hasentropy(prob) === true
    @test isconstantbracket(prob) === false
    @test hasvectorfield(prob) === true
    @test hasinitialguess(prob) === true

    # Verify Morrison sign convention: v = P * ∇H + G * ∇S
    for T in (Float32, Float64, BigFloat)
        q = T[1.2, -0.7, 2.1]
        t = T(0.45)
        prob_T = MetriplecticODEProblem(
            mp_poisson, mp_metric, mp_hamiltonian, mp_entropy,
            (zero(T), one(T)), T(0.1), q;
            ∇H = mp_gradH, ∇S = mp_gradS)
        @test datatype(prob_T) === T
        @test timetype(prob_T) === T

        gH = zeros(T, 3)
        gS = zeros(T, 3)
        vp = zeros(T, 3)
        vm = zeros(T, 3)
        mp_gradH(gH, t, q, NullParameters())
        mp_gradS(gS, t, q, NullParameters())
        mp_poisson(vp, t, q, gH, NullParameters())
        mp_metric(vm, t, q, gS, NullParameters())

        # Both terms must be nonzero so sign flip + vs - is strictly distinguishable
        @test any(!iszero, vp)
        @test any(!iszero, vm)

        v_derived = zeros(T, 3)
        functions(prob_T).v(v_derived, t, q, NullParameters())
        @test eltype(v_derived) === T
        @test isapprox(v_derived, vp .+ vm; rtol = 8 * eps(T))
        @test !isapprox(v_derived, vp .- vm; rtol = T(1e-2))

        # compute_vectorfields! works and matches
        st = initialstate(prob_T)
        compute_vectorfields!(st, prob_T)
        v_ref0 = zeros(T, 3)
        functions(prob_T).v(v_ref0, zero(T), q, NullParameters())
        @test isapprox(collect(st.q̇), v_ref0; rtol = 8 * eps(T))
    end

    # Constant matrix P and constant matrix G
    S_const = [0.0 1.2 -0.5; -1.2 0.0 0.8; 0.5 -0.8 0.0]
    G_const = [1.5 0.2 0.0; 0.2 2.1 -0.3; 0.0 -0.3 0.9]
    equ_cc = MetriplecticODE(
        copy(S_const), copy(G_const), mp_hamiltonian, mp_entropy;
        ∇H = mp_gradH, ∇S = mp_gradS)
    equ_cc2 = MetriplecticODE(
        copy(S_const), copy(G_const), mp_hamiltonian, mp_entropy;
        ∇H = mp_gradH, ∇S = mp_gradS)
    @test isconstantbracket(equ_cc) === true
    @test equ_cc == equ_cc2
    @test hash(equ_cc) == hash(equ_cc2)

    q = [1.2, -0.7, 2.1]
    gH = zeros(3)
    gS = zeros(3)
    mp_gradH(gH, 0.0, q, NullParameters())
    mp_gradS(gS, 0.0, q, NullParameters())
    v_cc = zeros(3)
    functions(equ_cc).v(v_cc, 0.0, q, NullParameters())
    @test isapprox(v_cc, S_const * gH .+ G_const * gS; rtol = 8 * eps(Float64))

    # Omitting either ∇H or ∇S in full mode disables auto-derived v, but preserves functions
    equ_no_gH = MetriplecticODE(
        mp_poisson, mp_metric, mp_hamiltonian, mp_entropy; ∇S = mp_gradS)
    equ_no_gS = MetriplecticODE(
        mp_poisson, mp_metric, mp_hamiltonian, mp_entropy; ∇H = mp_gradH)
    equ_no_g = MetriplecticODE(mp_poisson, mp_metric, mp_hamiltonian, mp_entropy)

    for eq_i in (equ_no_gH, equ_no_gS, equ_no_g)
        @test hasvectorfield(eq_i) === false
        @test hasinitialguess(eq_i) === false
        f_i = functions(eq_i)
        @test !isempty(f_i)
        @test f_i.poisson === mp_poisson
        @test f_i.metric === mp_metric
        @test f_i.h === mp_hamiltonian
        @test f_i.s === mp_entropy
        @test f_i.v === nothing
    end

    # show works cleanly
    @test occursin("Metriplectic", sprint(show, equ))
end

@testset "$(rpad("MetriplecticODE Purely Dissipative Mode", 80))" begin
    # 2-arg convenience and 4-arg nothing form agree
    equ2 = MetriplecticODE(mp_metric, mp_entropy; ∇S = mp_gradS)
    equ4 = MetriplecticODE(nothing, mp_metric, nothing, mp_entropy; ∇S = mp_gradS)
    @test equ2 == equ4
    @test hash(equ2) == hash(equ4)

    @test haspoisson(equ2) === false
    @test hashamiltonian(equ2) === false
    @test isconstantbracket(equ2) === false
    @test hasmetric(equ2) === true
    @test hasentropy(equ2) === true
    @test hasvectorfield(equ2) === true
    @test hasinitialguess(equ2) === true

    prob2 = MetriplecticODEProblem(
        mp_metric, mp_entropy, (0.0, 1.0), 0.1, [1.2, -0.7, 2.1]; ∇S = mp_gradS)
    prob4 = MetriplecticODEProblem(
        nothing, mp_metric, nothing, mp_entropy, (0.0, 1.0), 0.1, [1.2, -0.7, 2.1];
        ∇S = mp_gradS)
    @test prob2 == prob4
    @test haspoisson(prob2) === false
    @test hashamiltonian(prob2) === false
    @test isconstantbracket(prob2) === false
    @test hasmetric(prob2) === true
    @test hasentropy(prob2) === true

    # Derived v equals G * ∇S in Float32, Float64, BigFloat
    for T in (Float32, Float64, BigFloat)
        q = T[1.2, -0.7, 2.1]
        t = T(0.3)
        gS = zeros(T, 3)
        vm = zeros(T, 3)
        mp_gradS(gS, t, q, NullParameters())
        mp_metric(vm, t, q, gS, NullParameters())
        v_d = zeros(T, 3)
        functions(equ2).v(v_d, t, q, NullParameters())
        @test eltype(v_d) === T
        @test isapprox(v_d, vm; rtol = 8 * eps(T))
    end

    # Purely dissipative with constant matrix G
    G_const = [1.5 0.2 0.0; 0.2 2.1 -0.3; 0.0 -0.3 0.9]
    G_copy = copy(G_const)
    equ_gc = MetriplecticODE(G_copy, mp_entropy; ∇S = mp_gradS)
    G_copy[1, 1] = 999.0
    @test haspoisson(equ_gc) === false
    @test hashamiltonian(equ_gc) === false
    @test isconstantbracket(equ_gc) === false
    @test hasmetric(equ_gc) === true
    @test hasentropy(equ_gc) === true
    q = [1.2, -0.7, 2.1]
    gS = zeros(3)
    mp_gradS(gS, 0.0, q, NullParameters())
    v_gc = zeros(3)
    functions(equ_gc).v(v_gc, 0.0, q, NullParameters())
    @test isapprox(v_gc, G_const * gS; rtol = 8 * eps(Float64))

    # Purely dissipative gradient-free mode still exposes functions
    equ_gf = MetriplecticODE(mp_metric, mp_entropy)
    prob_gf = MetriplecticODEProblem(
        mp_metric, mp_entropy, (0.0, 1.0), 0.1, [1.2, -0.7, 2.1])
    @test haspoisson(equ_gf) === false
    @test hashamiltonian(equ_gf) === false
    @test hasmetric(equ_gf) === true
    @test hasentropy(equ_gf) === true
    @test hasvectorfield(equ_gf) === false
    @test hasinitialguess(equ_gf) === false

    f_gf = functions(equ_gf)
    @test !isempty(f_gf)
    @test f_gf == functions(prob_gf)
    @test f_gf.poisson === nothing
    @test f_gf.metric === mp_metric
    @test f_gf.h === nothing
    @test f_gf.s === mp_entropy
    @test f_gf.∇H === nothing
    @test f_gf.∇S === nothing
    @test f_gf.v === nothing

    fb_gf = functions(equ_gf, NullParameters())
    @test fb_gf.poisson === nothing
    @test fb_gf.h === nothing
    @test fb_gf.s(0.0, q) == mp_entropy(0.0, q, NullParameters())
    out_m = zeros(3)
    fb_gf.metric(out_m, 0.0, q, gS)
    ref_m = zeros(3)
    mp_metric(ref_m, 0.0, q, gS, NullParameters())
    @test out_m == ref_m

    # Guarded refusal of convert(ODEProblem, prob) and compute_vectorfields!
    st = initialstate(prob_gf)
    @test_throws r"^ArgumentError: MetriplecticODEProblem has no initial guess" compute_vectorfields!(
        st, prob_gf)
    @test_throws r"^ArgumentError: cannot convert MetriplecticODEProblem without vector field" convert(
        ODEProblem, prob_gf)
end

@testset "$(rpad("MetriplecticODE Paired Validation, Hooks, Conversion, and check_methods", 80))" begin
    # Paired validation
    @test_throws r"^ArgumentError: poisson and hamiltonian must either both be provided or both be nothing" MetriplecticODE(
        mp_poisson, mp_metric, nothing, mp_entropy)
    @test_throws r"^ArgumentError: poisson and hamiltonian must either both be provided or both be nothing" MetriplecticODE(
        nothing, mp_metric, mp_hamiltonian, mp_entropy)
    @test_throws r"^ArgumentError: ∇H cannot be provided when poisson and hamiltonian are nothing" MetriplecticODE(
        nothing, mp_metric, nothing, mp_entropy; ∇H = mp_gradH)
    @test_throws r"^ArgumentError: hessian_H cannot be provided when poisson and hamiltonian are nothing" MetriplecticODE(
        nothing, mp_metric, nothing, mp_entropy; hessian_H = mp_hessH)
    @test_throws r"^ArgumentError: poisson_directional cannot be provided when poisson and hamiltonian are nothing" MetriplecticODE(
        nothing, mp_metric, nothing, mp_entropy; poisson_directional = mp_pdir)
    @test_throws r"^ArgumentError: constant_bracket cannot be true when poisson is nothing" MetriplecticODE(
        nothing, mp_metric, nothing, mp_entropy; constant_bracket = true)

    # Constant matrix validation on metric and poisson
    @test_throws r"^ArgumentError: constant bracket matrix must be square" MetriplecticODE(
        ones(2, 3), mp_entropy)
    @test_throws r"^ArgumentError: constant bracket matrix entries must be finite" MetriplecticODE(
        [1.0 NaN; 0.0 1.0], mp_entropy)
    @test_throws r"^ArgumentError: constant bracket matrix entries must be finite" MetriplecticODE(
        [1.0 Inf; 0.0 1.0], mp_entropy)
    @test_throws r"^ArgumentError: offset arrays are not supported" MetriplecticODE(
        ZeroBasedMatM([1.0 0.0; 0.0 1.0]), mp_entropy)
    @test_throws r"^ArgumentError: constant_metric cannot be false" MetriplecticODE(
        [1.0 0.0; 0.0 1.0], mp_entropy; constant_metric = false)
    @test_throws r"^ArgumentError: constant_bracket cannot be false" MetriplecticODE(
        [0.0 1.0; -1.0 0.0], mp_metric, mp_hamiltonian, mp_entropy;
        constant_bracket = false)

    # All optional analytic hooks stored and exposed
    equ_hooks = MetriplecticODE(
        mp_poisson, mp_metric, mp_hamiltonian, mp_entropy;
        ∇H = mp_gradH, ∇S = mp_gradS,
        hessian_H = mp_hessH, hessian_S = mp_hessS,
        poisson_directional = mp_pdir, metric_directional = mp_mdir,
        jacobian = mp_jac)
    fh = functions(equ_hooks)
    @test fh.hessian_H === mp_hessH
    @test fh.hessian_S === mp_hessS
    @test fh.poisson_directional === mp_pdir
    @test fh.metric_directional === mp_mdir
    @test fh.jacobian === mp_jac

    fhb = functions(equ_hooks, NullParameters())
    q = [1.2, -0.7, 2.1]
    g = [0.5, -0.3, 0.9]
    dq = [0.1, 0.2, -0.15]
    t = 0.4

    HH1, HH2 = zeros(3, 3), zeros(3, 3)
    fhb.hessian_H(HH1, t, q)
    mp_hessH(HH2, t, q, NullParameters())
    @test HH1 == HH2

    HS1, HS2 = zeros(3, 3), zeros(3, 3)
    fhb.hessian_S(HS1, t, q)
    mp_hessS(HS2, t, q, NullParameters())
    @test HS1 == HS2

    pd1, pd2 = zeros(3), zeros(3)
    fhb.poisson_directional(pd1, t, q, g, dq)
    mp_pdir(pd2, t, q, g, dq, NullParameters())
    @test pd1 == pd2

    md1, md2 = zeros(3), zeros(3)
    fhb.metric_directional(md1, t, q, g, dq)
    mp_mdir(md2, t, q, g, dq, NullParameters())
    @test md1 == md2

    J1, J2 = zeros(3, 3), zeros(3, 3)
    fhb.jacobian(J1, t, q)
    mp_jac(J2, t, q, NullParameters())
    @test J1 == J2

    # Conversion to ODEProblem with parameters, periodicity, invariants
    params = (γ = 0.7, α = 1.9)
    per = ([-5.0, -5.0, -5.0], [5.0, 5.0, 5.0])
    invs = (norm2 = mp_invariant,)
    prob_p = MetriplecticODEProblem(
        mp_metric_params, mp_entropy_params, (0.0, 1.0), 0.1, q;
        ∇S = mp_gradS_params, parameters = params, periodicity = per, invariants = invs)
    @test hasinvariants(prob_p)
    @test hasparameters(prob_p)
    @test hasperiodicity(prob_p)
    @test periodicity(prob_p) == (q = per,)
    @test invariants(equation(prob_p), params).norm2(0.0, q) == mp_invariant(0.0, q, params)

    ode_p = convert(ODEProblem, prob_p)
    @test ode_p isa ODEProblem
    @test parameters(ode_p) == params
    @test periodicity(ode_p) == (q = per,)
    @test invariants(ode_p) == invs
    v1, v2 = zeros(3), zeros(3)
    functions(prob_p).v(v1, 0.2, q, params)
    functions(ode_p).v(v2, 0.2, q, params)
    @test v1 == v2

    # check_methods enforcement for MetriplecticODE callbacks
    bad_p(out, t, q, g) = out
    bad_m(out, t, q, g) = out
    bad_h(t, q) = 0.0
    bad_s(t, q) = 0.0
    bad_g(g, t, q) = g
    bad_v(v, t, q) = v
    bad_mat(M, t, q) = M
    bad_dir(out, t, q, g, dq) = out

    ics = (q = StateVariable(q),)
    ts = (0.0, 1.0)
    np = NullParameters()

    @test !check_methods(MetriplecticODE(bad_p, mp_metric, mp_hamiltonian, mp_entropy), ts, ics, np)
    @test !check_methods(MetriplecticODE(mp_poisson, bad_m, mp_hamiltonian, mp_entropy), ts, ics, np)
    @test !check_methods(MetriplecticODE(mp_poisson, mp_metric, bad_h, mp_entropy), ts, ics, np)
    @test !check_methods(MetriplecticODE(mp_poisson, mp_metric, mp_hamiltonian, bad_s), ts, ics, np)
    @test !check_methods(
        MetriplecticODE(mp_poisson, mp_metric, mp_hamiltonian, mp_entropy; ∇H = bad_g), ts, ics, np)
    @test !check_methods(
        MetriplecticODE(mp_poisson, mp_metric, mp_hamiltonian, mp_entropy; ∇S = bad_g), ts, ics, np)
    @test !check_methods(
        MetriplecticODE(mp_poisson, mp_metric, mp_hamiltonian, mp_entropy; v = bad_v), ts, ics, np)
    @test !check_methods(
        MetriplecticODE(mp_poisson, mp_metric, mp_hamiltonian, mp_entropy; v̄ = bad_v), ts, ics, np)
    @test !check_methods(
        MetriplecticODE(
            mp_poisson, mp_metric, mp_hamiltonian, mp_entropy; hessian_H = bad_mat),
        ts, ics, np)
    @test !check_methods(
        MetriplecticODE(
            mp_poisson, mp_metric, mp_hamiltonian, mp_entropy; hessian_S = bad_mat),
        ts, ics, np)
    @test !check_methods(
        MetriplecticODE(mp_poisson, mp_metric, mp_hamiltonian, mp_entropy;
            poisson_directional = bad_dir),
        ts, ics, np)
    @test !check_methods(
        MetriplecticODE(mp_poisson, mp_metric, mp_hamiltonian, mp_entropy;
            metric_directional = bad_dir),
        ts, ics, np)
    @test !check_methods(
        MetriplecticODE(
            mp_poisson, mp_metric, mp_hamiltonian, mp_entropy; jacobian = bad_mat),
        ts, ics, np)
    @test_throws r"^AssertionError: check_methods" MetriplecticODEProblem(
        bad_m, mp_entropy, ts, 0.1, q)

    # Ensemble tests (4-arg and 2-arg)
    q1 = [1.2, -0.7, 2.1]
    q2 = [-0.5, 1.4, 0.8]
    ens_full = MetriplecticODEEnsemble(
        mp_poisson, mp_metric, mp_hamiltonian, mp_entropy, (0.0, 1.0), 0.1, [q1, q2];
        ∇H = mp_gradH, ∇S = mp_gradS)
    @test ens_full isa MetriplecticODEEnsemble
    @test equtype(ens_full) === MetriplecticODE
    @test nsamples(ens_full) == 2
    @test haspoisson(ens_full) === true
    @test hasmetric(ens_full) === true

    ens_diss = MetriplecticODEEnsemble(
        mp_metric, mp_entropy, (0.0, 1.0), 0.1, [q1, q2]; ∇S = mp_gradS)
    @test ens_diss isa MetriplecticODEEnsemble
    @test nsamples(ens_diss) == 2
    @test haspoisson(ens_diss) === false
    @test hasmetric(ens_diss) === true
    @test problem(ens_diss, 1) ==
          MetriplecticODEProblem(mp_metric, mp_entropy, (0.0, 1.0), 0.1, q1; ∇S = mp_gradS)
end
