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

function mp_pdir(out, t, q, g, dq, params)
    T = eltype(q)
    f = one(T) + T(0.3) * t
    out[1] = f * (dq[2] * g[3] - dq[3] * g[2])
    out[2] = f * (dq[3] * g[1] - dq[1] * g[3])
    out[3] = f * (dq[1] * g[2] - dq[2] * g[1])
    return out
end

function mp_poisson_params(out, t, q, g, params)
    f = one(eltype(q)) + params.cp * t
    out[1] = f * (q[2] * g[3] - q[3] * g[2])
    out[2] = f * (q[3] * g[1] - q[1] * g[3])
    out[3] = f * (q[1] * g[2] - q[2] * g[1])
    return out
end

function mp_metric_params(out, t, q, g, params)
    scale = params.γ * (one(eltype(q)) + sum(abs2, q))
    out .= scale .* g
    return out
end

function mp_hamiltonian_params(t, q, params)
    return params.β * (q[1]^2 + 2 * q[2]^2 + 3 * q[3]^2) / 2
end

function mp_entropy_params(t, q, params)
    return params.α * sum(abs2, q) / 2
end

function mp_gradH_params(g, t, q, params)
    g[1] = params.β * q[1]
    g[2] = 2 * params.β * q[2]
    g[3] = 3 * params.β * q[3]
    return g
end

function mp_gradS_params(g, t, q, params)
    g .= params.α .* q
    return g
end

function mp_hessH_params(H, t, q, params)
    fill!(H, zero(eltype(H)))
    H[1, 1] = params.β
    H[2, 2] = 2 * params.β
    H[3, 3] = 3 * params.β
    return H
end

function mp_hessS_params(S, t, q, params)
    fill!(S, zero(eltype(S)))
    S[1, 1] = params.α
    S[2, 2] = params.α
    S[3, 3] = params.α
    return S
end

function mp_pdir_params(out, t, q, g, dq, params)
    f = one(eltype(q)) + params.cp * t
    out[1] = f * (dq[2] * g[3] - dq[3] * g[2])
    out[2] = f * (dq[3] * g[1] - dq[1] * g[3])
    out[3] = f * (dq[1] * g[2] - dq[2] * g[1])
    return out
end

function mp_mdir_params(out, t, q, g, dq, params)
    dscale = 2 * params.γ * (q[1] * dq[1] + q[2] * dq[2] + q[3] * dq[3])
    out .= dscale .* g
    return out
end

function mp_jac_params(J, t, q, params)
    T = eltype(q)
    f = (one(T) + params.cp * t) * params.β
    s = params.γ * params.α
    r2 = one(T) + sum(abs2, q)
    J[1, 1] = s * (r2 + 2 * q[1] * q[1])
    J[1, 2] = f * q[3] + 2 * s * q[1] * q[2]
    J[1, 3] = f * q[2] + 2 * s * q[1] * q[3]
    J[2, 1] = -2 * f * q[3] + 2 * s * q[2] * q[1]
    J[2, 2] = s * (r2 + 2 * q[2] * q[2])
    J[2, 3] = -2 * f * q[1] + 2 * s * q[2] * q[3]
    J[3, 1] = f * q[2] + 2 * s * q[3] * q[1]
    J[3, 2] = f * q[1] + 2 * s * q[3] * q[2]
    J[3, 3] = s * (r2 + 2 * q[3] * q[3])
    return J
end

function mp_vbar_params(v, t, q, params)
    v .= params.α .* q .+ params.β
    return v
end

function mp_custom_vbar(v, t, q, params)
    v[1] = 2 * q[1]
    v[2] = -q[2]
    v[3] = 3 * q[3]
    return v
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
    @test isconstantmetric(equ) === false
    @test hasvectorfield(equ) === true
    @test hasinitialguess(equ) === true
    @test hassolution(equ) === false

    # Forwarded on MetriplecticODEProblem
    @test haspoisson(prob) === true
    @test hashamiltonian(prob) === true
    @test hasmetric(prob) === true
    @test hasentropy(prob) === true
    @test isconstantbracket(prob) === false
    @test isconstantmetric(prob) === false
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
    @test isconstantmetric(equ_cc) === true
    @test equ_cc == equ_cc2
    @test isequal(equ_cc, equ_cc2)
    @test hash(equ_cc) == hash(equ_cc2)

    prob_cc = MetriplecticODEProblem(
        copy(S_const), copy(G_const), mp_hamiltonian, mp_entropy,
        (0.0, 1.0), 0.1, [1.2, -0.7, 2.1];
        ∇H = mp_gradH, ∇S = mp_gradS)
    @test isconstantbracket(prob_cc) === true
    @test isconstantmetric(prob_cc) === true

    # constant_metric = true vs false and constant_bracket = true vs false distinguish equality
    equ_cm_t = MetriplecticODE(mp_metric, mp_entropy; constant_metric = true)
    equ_cm_f = MetriplecticODE(mp_metric, mp_entropy; constant_metric = false)
    @test isconstantmetric(equ_cm_t) === true
    @test isconstantmetric(equ_cm_f) === false
    @test equ_cm_t != equ_cm_f
    @test !isequal(equ_cm_t, equ_cm_f)
    @test hash(equ_cm_t) != hash(equ_cm_f)

    equ_full_cm_t = MetriplecticODE(
        mp_poisson, mp_metric, mp_hamiltonian, mp_entropy; constant_metric = true)
    equ_full_cm_f = MetriplecticODE(
        mp_poisson, mp_metric, mp_hamiltonian, mp_entropy; constant_metric = false)
    @test isconstantmetric(equ_full_cm_t) === true
    @test isconstantbracket(equ_full_cm_t) === false
    @test isconstantmetric(equ_full_cm_f) === false
    @test equ_full_cm_t != equ_full_cm_f

    prob_full_cm_t = MetriplecticODEProblem(
        mp_poisson, mp_metric, mp_hamiltonian, mp_entropy,
        (0.0, 1.0), 0.1, [1.2, -0.7, 2.1]; constant_metric = true)
    prob_full_cm_f = MetriplecticODEProblem(
        mp_poisson, mp_metric, mp_hamiltonian, mp_entropy,
        (0.0, 1.0), 0.1, [1.2, -0.7, 2.1]; constant_metric = false)
    @test isconstantmetric(prob_full_cm_t) === true
    @test isconstantbracket(prob_full_cm_t) === false
    @test isconstantmetric(prob_full_cm_f) === false

    equ_cb_t = MetriplecticODE(
        mp_poisson, mp_metric, mp_hamiltonian, mp_entropy; constant_bracket = true)
    equ_cb_f = MetriplecticODE(
        mp_poisson, mp_metric, mp_hamiltonian, mp_entropy; constant_bracket = false)
    @test isconstantbracket(equ_cb_t) === true
    @test isconstantmetric(equ_cb_t) === false
    @test isconstantbracket(equ_cb_f) === false
    @test isconstantmetric(equ_cb_f) === false
    @test equ_cb_t != equ_cb_f
    @test !isequal(equ_cb_t, equ_cb_f)

    # isequal / hash / Dict contract for 0.0 vs -0.0 constant brackets
    em_pos = MetriplecticODE([0.0 1.0; 1.0 0.0], mp_entropy; ∇S = mp_gradS)
    em_neg = MetriplecticODE([-0.0 1.0; 1.0 -0.0], mp_entropy; ∇S = mp_gradS)
    @test em_pos == em_neg
    @test !isequal(em_pos, em_neg)
    @test !isequal(functions(em_pos).v, functions(em_neg).v)
    d_em = Dict(em_pos => :pos, em_neg => :neg)
    @test d_em[em_pos] === :pos
    @test d_em[em_neg] === :neg

    em_pos_gf = MetriplecticODE([0.0 1.0; 1.0 0.0], mp_entropy)
    em_neg_gf = MetriplecticODE([-0.0 1.0; 1.0 -0.0], mp_entropy)
    @test em_pos_gf == em_neg_gf
    @test !isequal(em_pos_gf, em_neg_gf)

    em_p_pos = MetriplecticODE(
        [0.0 1.0; -1.0 0.0], [1.0 0.0; 0.0 1.0], mp_hamiltonian, mp_entropy;
        ∇H = mp_gradH, ∇S = mp_gradS)
    em_p_neg = MetriplecticODE(
        [-0.0 1.0; -1.0 -0.0], [1.0 0.0; 0.0 1.0], mp_hamiltonian, mp_entropy;
        ∇H = mp_gradH, ∇S = mp_gradS)
    @test em_p_pos == em_p_neg
    @test !isequal(em_p_pos, em_p_neg)
    d_emp = Dict(em_p_pos => :pos, em_p_neg => :neg)
    @test d_emp[em_p_pos] === :pos
    @test d_emp[em_p_neg] === :neg

    # Constant-matrix aliasing on MetriplecticODE (out === g, views, cross-wrapper StateVariable)
    m_cc = functions(equ_cc).metric
    g_al = [1.2, -0.7, 2.1]
    ref_g = G_const * copy(g_al)
    m_cc(g_al, 0.0, g_al, g_al, NullParameters())
    @test isapprox(g_al, ref_g; rtol = 8 * eps(Float64))

    buf_m = [1.2, -0.7, 2.1]
    sv_m1 = StateVariable(buf_m)
    sv_m2 = StateVariable(buf_m)
    m_cc(sv_m1, 0.0, sv_m1, sv_m2, NullParameters())
    @test isapprox(collect(sv_m1), ref_g; rtol = 8 * eps(Float64))

    G2 = [1.5 0.4; 0.4 2.1]
    m2 = functions(MetriplecticODE(G2, mp_entropy)).metric
    buf_mv = [1.3, -2.7, 4.1]
    ref_mv = G2 * buf_mv[1:2]
    sv_mv = StateVariable(buf_mv)
    m2(@view(sv_mv[2:3]), 0.0, [1.0, 2.0], @view(buf_mv[1:2]), NullParameters())
    @test isapprox(collect(sv_mv[2:3]), ref_mv; rtol = 8 * eps(Float64))

    # Derived v aliasing safety on full MetriplecticODE: v(q, t, q, params)
    q_al_full = [1.2, -0.7, 2.1]
    v_ref_full = zeros(3)
    functions(equ).v(v_ref_full, 0.45, q_al_full, NullParameters())
    functions(equ).v(q_al_full, 0.45, q_al_full, NullParameters())
    @test isapprox(q_al_full, v_ref_full; rtol = 8 * eps(Float64))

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

    # show works cleanly and displays constant metric status
    s_var = sprint(show, equ)
    s_const = sprint(show, equ_cc)
    @test occursin("Metriplectic", s_var)
    @test occursin(r"Metric bracket:.*\(constant = false\)", s_var)
    @test occursin(r"Metric bracket:.*\(constant = true\)", s_const)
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
    @test isconstantmetric(equ2) === false
    @test isconstantmetric(equ4) === false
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
    @test isconstantmetric(prob2) === false
    @test isconstantmetric(prob4) === false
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

    # Derived v aliasing safety on purely dissipative MetriplecticODE reading q[1] for out[2]
    function m_reads_q1(out, t, q, g, params)
        out[1] = (one(eltype(q)) + q[1]^2) * g[1] + q[1] * q[2] * g[2]
        out[2] = q[1] * q[2] * g[1] + (one(eltype(q)) + q[2]^2) * g[2]
        out[3] = (one(eltype(q)) + q[1]^2 + q[3]^2) * g[3]
        return out
    end
    equ_diss_al = MetriplecticODE(m_reads_q1, mp_entropy; ∇S = mp_gradS)
    q_al_diss = [1.2, -0.7, 2.1]
    v_ref_diss = zeros(3)
    functions(equ_diss_al).v(v_ref_diss, 0.3, q_al_diss, NullParameters())
    functions(equ_diss_al).v(q_al_diss, 0.3, q_al_diss, NullParameters())
    @test isapprox(q_al_diss, v_ref_diss; rtol = 8 * eps(Float64))

    sv_al_diss = StateVariable([1.2, -0.7, 2.1])
    functions(equ_diss_al).v(sv_al_diss, 0.3, sv_al_diss, NullParameters())
    @test isapprox(collect(sv_al_diss), v_ref_diss; rtol = 8 * eps(Float64))

    # Purely dissipative with constant matrix G
    G_const = [1.5 0.2 0.0; 0.2 2.1 -0.3; 0.0 -0.3 0.9]
    G_copy = copy(G_const)
    equ_gc = MetriplecticODE(G_copy, mp_entropy; ∇S = mp_gradS)
    G_copy[1, 1] = 999.0
    @test haspoisson(equ_gc) === false
    @test hashamiltonian(equ_gc) === false
    @test isconstantbracket(equ_gc) === false
    @test isconstantmetric(equ_gc) === true
    @test hasmetric(equ_gc) === true
    @test hasentropy(equ_gc) === true
    prob_gc = MetriplecticODEProblem(
        copy(G_const), mp_entropy, (0.0, 1.0), 0.1, [1.2, -0.7, 2.1]; ∇S = mp_gradS)
    @test isconstantbracket(prob_gc) === false
    @test isconstantmetric(prob_gc) === true

    prob_diss_cm_t = MetriplecticODEProblem(
        mp_metric, mp_entropy, (0.0, 1.0), 0.1, [1.2, -0.7, 2.1]; constant_metric = true)
    prob_diss_cm_f = MetriplecticODEProblem(
        mp_metric, mp_entropy, (0.0, 1.0), 0.1, [1.2, -0.7, 2.1]; constant_metric = false)
    @test isconstantbracket(prob_diss_cm_t) === false
    @test isconstantmetric(prob_diss_cm_t) === true
    @test isconstantmetric(prob_diss_cm_f) === false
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
    @test f_gf.hessian_H === nothing
    @test f_gf.hessian_S === nothing
    @test f_gf.poisson_directional === nothing
    @test f_gf.metric_directional === nothing
    @test f_gf.jacobian === nothing

    fb_gf = functions(equ_gf, NullParameters())
    @test fb_gf.poisson === nothing
    @test fb_gf.h === nothing
    @test fb_gf.∇H === nothing
    @test fb_gf.∇S === nothing
    @test fb_gf.v === nothing
    @test fb_gf.hessian_H === nothing
    @test fb_gf.hessian_S === nothing
    @test fb_gf.poisson_directional === nothing
    @test fb_gf.metric_directional === nothing
    @test fb_gf.jacobian === nothing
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

    # v !== nothing && v̄ === nothing: compute_vectorfields! refuses, convert succeeds
    prob_m_no_ig = MetriplecticODEProblem(
        mp_metric, mp_entropy, (0.0, 1.0), 0.1, q; ∇S = mp_gradS, v̄ = nothing)
    st_m_no_ig = initialstate(prob_m_no_ig)
    @test_throws r"^ArgumentError: MetriplecticODEProblem has no initial guess" compute_vectorfields!(
        st_m_no_ig, prob_m_no_ig)
    ode_m_no_ig = convert(ODEProblem, prob_m_no_ig)
    @test ode_m_no_ig isa ODEProblem
    @test !hasinitialguess(ode_m_no_ig)

    # v === nothing && v̄ !== nothing: convert refuses, compute_vectorfields! succeeds
    prob_m_vbar = MetriplecticODEProblem(
        mp_metric, mp_entropy, (0.0, 1.0), 0.1, q; v̄ = mp_custom_vbar)
    @test !hasvectorfield(prob_m_vbar)
    @test hasinitialguess(prob_m_vbar)
    @test_throws r"^ArgumentError: cannot convert MetriplecticODEProblem without vector field" convert(
        ODEProblem, prob_m_vbar)
    st_m_vbar = initialstate(prob_m_vbar)
    compute_vectorfields!(st_m_vbar, prob_m_vbar)
    ref_mvb = zeros(3)
    mp_custom_vbar(ref_mvb, 0.0, q, NullParameters())
    @test collect(st_m_vbar.q̇) == ref_mvb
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
    @test_throws r"^ArgumentError: constant bracket matrix entries must be finite" MetriplecticODE(
        Matrix{Any}([1.0 missing; 0.0 1.0]), mp_entropy)
    @test_throws r"^ArgumentError: constant bracket matrix entries must be finite" MetriplecticODE(
        Matrix{Any}([1.0 nothing; 0.0 1.0]), mp_entropy)
    @test_throws r"^ArgumentError: offset arrays are not supported" MetriplecticODE(
        ZeroBasedMatM([1.0 0.0; 0.0 1.0]), mp_entropy)
    @test_throws r"^ArgumentError: constant_metric cannot be false" MetriplecticODE(
        [1.0 0.0; 0.0 1.0], mp_entropy; constant_metric = false)
    @test_throws r"^ArgumentError: constant_bracket cannot be false" MetriplecticODE(
        [0.0 1.0; -1.0 0.0], mp_metric, mp_hamiltonian, mp_entropy;
        constant_bracket = false)

    # All optional analytic hooks stored and exposed with non-null params forwarding
    p_full1 = (cp = 0.35, γ = 0.7, β = 1.4, α = 1.9)
    p_full2 = (cp = 0.85, γ = 1.6, β = 2.5, α = 0.6)
    ptypes_full = (cp = Float64, γ = Float64, β = Float64, α = Float64)
    equ_hooks = MetriplecticODE(
        mp_poisson_params, mp_metric_params, mp_hamiltonian_params, mp_entropy_params;
        ∇H = mp_gradH_params, ∇S = mp_gradS_params,
        v̄ = mp_vbar_params,
        hessian_H = mp_hessH_params, hessian_S = mp_hessS_params,
        poisson_directional = mp_pdir_params, metric_directional = mp_mdir_params,
        jacobian = mp_jac_params,
        parameters = ptypes_full)
    fh = functions(equ_hooks)
    @test fh.hessian_H === mp_hessH_params
    @test fh.hessian_S === mp_hessS_params
    @test fh.poisson_directional === mp_pdir_params
    @test fh.metric_directional === mp_mdir_params
    @test fh.jacobian === mp_jac_params

    # Wrong parameters refused by functions(equ, params)
    @test_throws r"^AssertionError: check_parameters" functions(equ_hooks, NullParameters())
    @test_throws r"^AssertionError: check_parameters" functions(equ_hooks, (wrong = 1.0,))

    fhb = functions(equ_hooks, p_full1)
    fhb2 = functions(equ_hooks, p_full2)
    q = [1.2, -0.7, 2.1]
    g = [0.5, -0.3, 0.9]
    dq = [0.1, 0.2, -0.15]
    t = 0.4

    po1, po2, po_alt = zeros(3), zeros(3), zeros(3)
    fhb.poisson(po1, t, q, g)
    mp_poisson_params(po2, t, q, g, p_full1)
    fhb2.poisson(po_alt, t, q, g)
    @test po1 == po2
    @test po1 != po_alt

    me1, me2, me_alt = zeros(3), zeros(3), zeros(3)
    fhb.metric(me1, t, q, g)
    mp_metric_params(me2, t, q, g, p_full1)
    fhb2.metric(me_alt, t, q, g)
    @test me1 == me2
    @test me1 != me_alt

    @test fhb.h(t, q) == mp_hamiltonian_params(t, q, p_full1)
    @test fhb.h(t, q) != fhb2.h(t, q)

    @test fhb.s(t, q) == mp_entropy_params(t, q, p_full1)
    @test fhb.s(t, q) != fhb2.s(t, q)

    gH1, gH2, gH_alt = zeros(3), zeros(3), zeros(3)
    fhb.∇H(gH1, t, q)
    mp_gradH_params(gH2, t, q, p_full1)
    fhb2.∇H(gH_alt, t, q)
    @test gH1 == gH2
    @test gH1 != gH_alt

    gS1, gS2, gS_alt = zeros(3), zeros(3), zeros(3)
    fhb.∇S(gS1, t, q)
    mp_gradS_params(gS2, t, q, p_full1)
    fhb2.∇S(gS_alt, t, q)
    @test gS1 == gS2
    @test gS1 != gS_alt

    vf1, vf2, vf_alt = zeros(3), zeros(3), zeros(3)
    fhb.v(vf1, t, q)
    fh.v(vf2, t, q, p_full1)
    fhb2.v(vf_alt, t, q)
    @test vf1 == vf2
    @test vf1 != vf_alt

    vb1, vb2, vb_alt = zeros(3), zeros(3), zeros(3)
    initialguess(equ_hooks, p_full1).v(vb1, t, q)
    mp_vbar_params(vb2, t, q, p_full1)
    initialguess(equ_hooks, p_full2).v(vb_alt, t, q)
    @test vb1 == vb2
    @test vb1 != vb_alt

    HH1, HH2, HH_alt = zeros(3, 3), zeros(3, 3), zeros(3, 3)
    fhb.hessian_H(HH1, t, q)
    mp_hessH_params(HH2, t, q, p_full1)
    fhb2.hessian_H(HH_alt, t, q)
    @test HH1 == HH2
    @test HH1 != HH_alt

    HS1, HS2, HS_alt = zeros(3, 3), zeros(3, 3), zeros(3, 3)
    fhb.hessian_S(HS1, t, q)
    mp_hessS_params(HS2, t, q, p_full1)
    fhb2.hessian_S(HS_alt, t, q)
    @test HS1 == HS2
    @test HS1 != HS_alt

    pd1, pd2, pd_alt = zeros(3), zeros(3), zeros(3)
    fhb.poisson_directional(pd1, t, q, g, dq)
    mp_pdir_params(pd2, t, q, g, dq, p_full1)
    fhb2.poisson_directional(pd_alt, t, q, g, dq)
    @test pd1 == pd2
    @test pd1 != pd_alt

    md1, md2, md_alt = zeros(3), zeros(3), zeros(3)
    fhb.metric_directional(md1, t, q, g, dq)
    mp_mdir_params(md2, t, q, g, dq, p_full1)
    fhb2.metric_directional(md_alt, t, q, g, dq)
    @test md1 == md2
    @test md1 != md_alt

    # Finite-difference consistency of metric_directional with metric
    δ = 1e-6
    fd_rtol = 10 * (δ^2 + eps(Float64) / δ)
    me_plus, me_minus = zeros(3), zeros(3)
    fhb.metric(me_plus, t, q .+ δ .* dq, g)
    fhb.metric(me_minus, t, q .- δ .* dq, g)
    @test isapprox(md1, (me_plus .- me_minus) ./ (2 * δ); rtol = fd_rtol)

    J1, J2, J_alt = zeros(3, 3), zeros(3, 3), zeros(3, 3)
    fhb.jacobian(J1, t, q)
    mp_jac_params(J2, t, q, p_full1)
    fhb2.jacobian(J_alt, t, q)
    @test J1 == J2
    @test J1 != J_alt

    # Finite-difference consistency of jacobian with derived vector field
    J_fd = zeros(3, 3)
    vp_fd, vm_fd = zeros(3), zeros(3)
    for j in 1:3
        ej = zeros(3)
        ej[j] = δ
        fhb.v(vp_fd, t, q .+ ej)
        fhb.v(vm_fd, t, q .- ej)
        J_fd[:, j] .= (vp_fd .- vm_fd) ./ (2 * δ)
    end
    @test isapprox(J1, J_fd; rtol = fd_rtol)

    # Mixed-type periodicity matches ODE / promote_periodicity on all MetriplecticODE constructors
    per_mixed = ([-5, -5, -5], [5.0, 5.0, 5.0])
    ode_m_ref = ODE((v, t, q, p) -> (v .= q); periodicity = per_mixed)
    @test periodicity(MetriplecticODE(mp_metric, mp_entropy; periodicity = per_mixed)) ==
          periodicity(ode_m_ref)
    @test periodicity(MetriplecticODE(
        mp_poisson, mp_metric, mp_hamiltonian, mp_entropy; periodicity = per_mixed)) ==
          periodicity(ode_m_ref)
    @test periodicity(MetriplecticODEProblem(
        mp_metric, mp_entropy, (0.0, 1.0), 0.1, q; periodicity = per_mixed)) ==
          (q = periodicity(ode_m_ref),)
    @test periodicity(MetriplecticODEProblem(
        mp_poisson, mp_metric, mp_hamiltonian, mp_entropy, (0.0, 1.0), 0.1, q;
        periodicity = per_mixed)) == (q = periodicity(ode_m_ref),)
    @test periodicity(equation(MetriplecticODEEnsemble(
        mp_metric, mp_entropy, (0.0, 1.0), 0.1, [q, q]; periodicity = per_mixed))) ==
          periodicity(ode_m_ref)
    @test periodicity(equation(MetriplecticODEEnsemble(
        mp_poisson, mp_metric, mp_hamiltonian, mp_entropy, (0.0, 1.0), 0.1, [q, q];
        periodicity = per_mixed))) == periodicity(ode_m_ref)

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

    # Constant-matrix dimension mismatch rejected by check_methods
    @test !check_methods(
        MetriplecticODE([1.0 0.0; 0.0 1.0], mp_entropy), ts, ics, np)
    @test_throws r"^AssertionError: check_methods" MetriplecticODEProblem(
        [1.0 0.0; 0.0 1.0], mp_entropy, ts, 0.1, q)
    @test !check_methods(
        MetriplecticODE([0.0 1.0; -1.0 0.0], mp_metric, mp_hamiltonian, mp_entropy),
        ts, ics, np)
    @test_throws r"^AssertionError: check_methods" MetriplecticODEProblem(
        [0.0 1.0; -1.0 0.0], mp_metric, mp_hamiltonian, mp_entropy, ts, 0.1, q)

    # Ensemble tests (4-arg and 2-arg, including parameter vectors)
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
    @test isconstantbracket(ens_full) === false
    @test isconstantmetric(ens_full) === false

    ens_diss = MetriplecticODEEnsemble(
        mp_metric, mp_entropy, (0.0, 1.0), 0.1, [q1, q2]; ∇S = mp_gradS)
    @test ens_diss isa MetriplecticODEEnsemble
    @test nsamples(ens_diss) == 2
    @test haspoisson(ens_diss) === false
    @test hasmetric(ens_diss) === true
    @test isconstantbracket(ens_diss) === false
    @test isconstantmetric(ens_diss) === false
    @test problem(ens_diss, 1) ==
          MetriplecticODEProblem(mp_metric, mp_entropy, (0.0, 1.0), 0.1, q1; ∇S = mp_gradS)

    # Constant-matrix and constant_metric=true ensembles (full and purely dissipative)
    S_ens = [0.0 1.2 -0.5; -1.2 0.0 0.8; 0.5 -0.8 0.0]
    G_ens = [1.5 0.2 0.0; 0.2 2.1 -0.3; 0.0 -0.3 0.9]
    ens_full_const = MetriplecticODEEnsemble(
        S_ens, G_ens, mp_hamiltonian, mp_entropy, (0.0, 1.0), 0.1, [q1, q2];
        ∇H = mp_gradH, ∇S = mp_gradS)
    @test isconstantbracket(ens_full_const) === true
    @test isconstantmetric(ens_full_const) === true

    ens_diss_const = MetriplecticODEEnsemble(
        G_ens, mp_entropy, (0.0, 1.0), 0.1, [q1, q2]; ∇S = mp_gradS)
    @test isconstantbracket(ens_diss_const) === false
    @test isconstantmetric(ens_diss_const) === true

    ens_full_cm = MetriplecticODEEnsemble(
        mp_poisson, mp_metric, mp_hamiltonian, mp_entropy, (0.0, 1.0), 0.1, [q1, q2];
        constant_metric = true)
    @test isconstantbracket(ens_full_cm) === false
    @test isconstantmetric(ens_full_cm) === true

    ens_diss_cm = MetriplecticODEEnsemble(
        mp_metric, mp_entropy, (0.0, 1.0), 0.1, [q1, q2]; constant_metric = true)
    @test isconstantbracket(ens_diss_cm) === false
    @test isconstantmetric(ens_diss_cm) === true

    ens_params = [(γ = 0.7, α = 1.9), (γ = 1.3, α = 0.5)]
    ens_diss_p = MetriplecticODEEnsemble(
        mp_metric_params, mp_entropy_params, (0.0, 1.0), 0.1, [q1, q2];
        ∇S = mp_gradS_params, parameters = ens_params)
    @test nsamples(ens_diss_p) == 2
    @test parameters(problem(ens_diss_p, 1)) == ens_params[1]
    @test parameters(problem(ens_diss_p, 2)) == ens_params[2]

    ens_full_p = MetriplecticODEEnsemble(
        mp_poisson_params, mp_metric_params, mp_hamiltonian_params, mp_entropy_params,
        (0.0, 1.0), 0.1, [q1, q2];
        ∇H = mp_gradH_params, ∇S = mp_gradS_params, parameters = [p_full1, p_full2])
    @test nsamples(ens_full_p) == 2
    @test parameters(problem(ens_full_p, 1)) == p_full1
    @test parameters(problem(ens_full_p, 2)) == p_full2
end
