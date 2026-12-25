using GeometricEquations
using GeometricEquations: VectorfieldVariable, functions, ntimesteps
using Random
using Test

include("../helpers/functions.jl")
include("../helpers/initial_conditions.jl")

@testset "$(rpad("Geometric Problem",80))" begin
    ode = ODE(ode_v)
    prob = EquationProblem(ode, (t₀, t₁), Δt, ode_ics)

    @test typeof(prob) <: EquationProblem
    @test typeof(prob) <: ODEProblem
    @test typeof(prob).parameters[1] == ODE
    @test typeof(prob).parameters[5] == typeof(ode)

    @test datatype(prob) == eltype(x₀)
    @test timetype(prob) == typeof(t₀)
    @test arrtype(prob) == StateVariable{eltype(x₀), ndims(x₀), typeof(x₀),
        Tuple{typeof(x₀), typeof(x₀)}, typeof(falses(length(x₀)))}
    @test equtype(prob) == ODE

    @test timespan(prob) == (t₀, t₁)
    @test initialtime(prob) == t₀
    @test finaltime(prob) == t₁
    @test timestep(prob) == Δt

    @test initial_conditions(prob) == (t = t₀, q = x₀)
    @test parameters(prob) == NullParameters()
    @test equation(prob) == ode
    @test nsamples(prob) == 1

    @test functions(prob) == functions(ode)

    @test prob == EquationProblem(ode, (t₀, t₁), Δt, ode_ics)
    @test prob == EquationProblem(ode, (t₀, t₁), Δt, ode_ics; parameters = NullParameters())
    @test prob == EquationProblem(ode, (t₀, t₁), Δt, ode_ics, NullParameters())
    @test prob == EquationProblem(ode, (t₀, t₁), Δt, ode_ics, nothing)

    @test prob == similar(prob)
    @test prob == similar(prob, (t₀, t₁))
    @test prob == similar(prob, (t₀, t₁), Δt)
    @test prob == similar(prob, (t₀, t₁), Δt, ode_ics)
    @test prob == similar(prob, (t₀, t₁), Δt, ode_ics, NullParameters())
    @test prob == similar(prob; timespan = (t₀, t₁))
    @test prob == similar(prob; timestep = Δt)
    @test prob == similar(prob; ics = ode_ics)
    @test prob == similar(prob; ics = ode_ics_raw)
    @test prob == similar(prob; ics = Tuple(ode_ics))
    @test prob == similar(prob; ics = Tuple(ode_ics_raw))
    @test prob == similar(prob; parameters = NullParameters())
end

@testset "$(rpad("Step count",80))" begin
    # The wavelength of a 100 GHz wave in centimetres. Steps `λ/k` over spans `mλ` give
    # quotients `(t₁ - t₀)/Δt` within a few ulp of the integer `m * k`, on either side.
    λ = 2π / (2π * 100e9 / 2.99792458e10)
    ode = ODE(ode_v)

    # λ in steps of λ/9: the float quotient is 9.0, and a count rounded up takes 10 steps.
    @test ntime(EquationProblem(ode, (0.0, λ), λ / 9, ode_ics)) == 9
    # 5λ in steps of λ/21: the float quotient is 104.99999999999999.
    @test ntime(EquationProblem(ode, (0.0, 5λ), λ / 21, ode_ics)) == 105

    for T in (Float64, Float32)
        for t₀ in (zero(T), T(1.5))
            counts = [ntimesteps((t₀, t₀ + m * T(λ)), T(λ) / k) for k in 1:200, m in 1:10]
            @test counts == [m * k for k in 1:200, m in 1:10]
        end
    end

    # A span that is no whole number of steps ends at the last step before `t₁`: the count
    # rounds down, also where it is nearer the next integer (1/0.35 ≈ 2.86).
    @test ntime(EquationProblem(ode, (0.0, 1.0), 0.3, ode_ics)) == 3
    @test ntime(EquationProblem(ode, (0.0, 1.0), 0.35, ode_ics)) == 2

    # A negative time step runs backward, and the count is its magnitude.
    @test ntime(EquationProblem(ode, (1.0, 0.0), -0.1, ode_ics)) == 10
    @test ntimesteps((1.0, 0.0), -0.35) == 2

    # The counting rule in exact arithmetic on the binary values of the span and the step.
    function exact_count(a::T, b::T, h::T) where {T}
        x₀, x₁, y = Rational{BigInt}(a), Rational{BigInt}(b), Rational{BigInt}(h)
        q = (x₁ - x₀) / y
        n = round(q)
        fills = abs(x₀ + n * y - x₁) ≤ 8 * Rational{BigInt}(eps(T)) * max(abs(x₀), abs(x₁))
        abs(Int(fills ? n : trunc(q)))
    end

    # In Float16, `t₁ - t₀ = 1024.5` rounds to 1024, which is one step short.
    @test ntimesteps((Float16(0.5), Float16(1025)), Float16(0.5)) == 2049

    # Two Float32 spans whose rounded difference changes the count.
    for (a, b, h) in ((0.95651406f0, 8.94363f0, 0.001543704f0),
        (9.835699f0, 11.890267f0, 0.011607794f0))
        @test ntimesteps((a, b), h) == exact_count(a, b, h)
    end

    Random.seed!(1)
    for T in (Float16, Float32, Float64)
        wrong = 0
        for _ in 1:10_000
            a = T(10 * rand())
            b = a + T(10 * rand())
            h = T(rand() / 10 + 1e-3)
            wrong += ntimesteps((a, b), h) != exact_count(a, b, h)
            wrong += ntimesteps((b, a), -h) != exact_count(b, a, -h)
        end
        @test wrong == 0
    end

    # A zero time step has no step count.
    zero_step = r"^ArgumentError: time step cannot be zero"
    @test_throws zero_step ntimesteps((0.0, 1.0), 0.0)
    @test_throws zero_step ntimesteps((0 // 1, 1 // 1), 0 // 1)

    # Exact time types count whole steps exactly, forward and backward.
    @test ntimesteps((0, 10), 3) == 3
    @test ntimesteps((0 // 1, 1 // 1), 3 // 10) == 3
    @test ntimesteps((0 // 1, 1 // 1), 1 // 10) == 10
    @test ntimesteps((1 // 1, 0 // 1), -1 // 10) == 10
    # The end `t₀ + n * timestep` of this span overflows `Rational{Int64}`.
    span = (1_000_000_000 // 1, 1_000_000_001 // 1)
    @test ntimesteps(span, 3_500_000_001 // 10_000_000_000) == 2
    # The difference `t₁ - t₀` of this span, 10^19, overflows `Int64`.
    a, b, h = -5 * 10^18, 5 * 10^18, 10^18
    @test ntimesteps((a, b), h) == 10
    @test ntimesteps((b, a), -h) == 10
    @test ntimesteps((a // 1, b // 1), h // 1) == 10
    # An exact time type that is no fixed-width integer counts in its own type.
    @test ntimesteps((false, true), true) == 1

    # A package that builds a time grid, such as GeometricSolutions, can count its steps with
    # `ntimesteps`, so it is public but not exported.
    @test Base.ispublic(GeometricEquations, :ntimesteps)
    @test !Base.isexported(GeometricEquations, :ntimesteps)
end

@testset "$(rpad("ODE Problem",80))" begin
    ode = ODE(ode_eqs...)
    prob = EquationProblem(ode, (t₀, t₁), Δt, ode_ics)

    @test typeof(prob) <: EquationProblem
    @test typeof(prob) <: ODEProblem
    @test typeof(prob) <: AbstractProblemODE
    @test equtype(prob) == ODE

    @test periodicity(prob).q == periodicity(equation(prob))

    @test prob == ODEProblem(ode_eqs..., (t₀, t₁), Δt, ode_ics)
    @test prob ==
          ODEProblem(ode_eqs..., (t₀, t₁), Δt, ode_ics; invariants = NullInvariants(),
        parameters = NullParameters(), periodicity = NullPeriodicity())
    @test prob == ODEProblem(ode_eqs..., (t₀, t₁), Δt, ode_ics...)
    @test prob ==
          ODEProblem(ode_eqs..., (t₀, t₁), Δt, ode_ics...; invariants = NullInvariants(),
        parameters = NullParameters(), periodicity = NullPeriodicity())
    @test prob == ODEProblem(ode_eqs..., (t₀, t₁), Δt, ode_ics_raw...)
    @test prob == ODEProblem(
        ode_eqs..., (t₀, t₁), Δt, ode_ics_raw...; invariants = NullInvariants(),
        parameters = NullParameters(), periodicity = NullPeriodicity())

    # test compute_vectorfields!
    st = initialstate(prob)
    v = VectorfieldVariable(st.q)

    compute_vectorfields!(st, prob)
    initialguess(prob).v(v, st.t, st.q, parameters(prob))

    @test st.q̇ == v
end

@testset "$(rpad("SODE Problem",80))" begin
    sode = SODE(sode_eqs)
    prob = EquationProblem(sode, (t₀, t₁), Δt, ode_ics)

    @test typeof(prob) <: EquationProblem
    @test typeof(prob) <: SODEProblem
    @test equtype(prob) == SODE

    @test periodicity(prob).q == periodicity(equation(prob))

    @test prob == SODEProblem(sode_eqs, (t₀, t₁), Δt, ode_ics...)
    @test prob ==
          SODEProblem(sode_eqs, (t₀, t₁), Δt, ode_ics...; invariants = NullInvariants(),
        parameters = NullParameters(), periodicity = NullPeriodicity())
    @test prob == SODEProblem(sode_eqs, (t₀, t₁), Δt, ode_ics_raw...)
    @test prob ==
          SODEProblem(
        sode_eqs, (t₀, t₁), Δt, ode_ics_raw...; invariants = NullInvariants(),
        parameters = NullParameters(), periodicity = NullPeriodicity())

    sode = SODE(sode_eqs, sode_sols)
    prob = EquationProblem(sode, (t₀, t₁), Δt, ode_ics)

    @test typeof(prob) <: EquationProblem
    @test typeof(prob) <: SODEProblem
    @test equtype(prob) == SODE

    @test prob == SODEProblem(sode_eqs, sode_sols, (t₀, t₁), Δt, ode_ics)
    @test prob == SODEProblem(
        sode_eqs, sode_sols, (t₀, t₁), Δt, ode_ics; invariants = NullInvariants(),
        parameters = NullParameters(), periodicity = NullPeriodicity())
    @test prob == SODEProblem(sode_eqs, sode_sols, (t₀, t₁), Δt, ode_ics...)
    @test prob == SODEProblem(
        sode_eqs, sode_sols, (t₀, t₁), Δt, ode_ics...; invariants = NullInvariants(),
        parameters = NullParameters(), periodicity = NullPeriodicity())
    @test prob == SODEProblem(sode_eqs, sode_sols, (t₀, t₁), Δt, ode_ics_raw...)
    @test prob == SODEProblem(
        sode_eqs, sode_sols, (t₀, t₁), Δt, ode_ics_raw...; invariants = NullInvariants(),
        parameters = NullParameters(), periodicity = NullPeriodicity())

    prob1 = SubstepProblem(prob, one(timestep(prob)) / 2, 1)
    prob2 = SubstepProblem(prob, one(timestep(prob)), 2)
    prob3 = SubstepProblem(prob, one(timestep(prob)) / 2, 1)

    @test solutions(prob).q[1] == solutions(prob1).q
    @test solutions(prob).q[2] == solutions(prob2).q
    @test solutions(prob).q[1] == solutions(prob3).q

    @test problem(prob1) == prob
    @test problem(prob2) == prob
    @test problem(prob3) == prob

    @test timestep(prob1) == timestep(prob) / 2
    @test timestep(prob2) == timestep(prob)
    @test timestep(prob3) == timestep(prob) / 2

    @test datatype(prob1) == datatype(prob)
    @test timetype(prob1) == timetype(prob)
    @test arrtype(prob1) == arrtype(prob)
    @test equtype(prob1) == equtype(prob)

    @test ntime(prob1) == ntime(prob)
    @test timespan(prob1) == timespan(prob)
    @test timestep(prob1) == timestep(prob) / 2

    @test equation(prob1) == equation(prob)
    @test invariants(prob1) == invariants(prob)
    @test parameters(prob1) == parameters(prob)
    @test nsamples(prob1) == nsamples(prob)

    # test compute_vectorfields!
    prob = SODEProblem(sode_eqs, sode_sols, (t₀, t₁), Δt, ode_ics; v̄ = ode_v)

    st = initialstate(prob)
    v = VectorfieldVariable(st.q)

    compute_vectorfields!(st, prob)
    initialguess(prob).v(v, st.t, st.q, parameters(prob))

    @test st.q̇ == v
end

@testset "$(rpad("PODE Problem",80))" begin
    pode = PODE(pode_eqs...)
    prob = EquationProblem(pode, (t₀, t₁), Δt, pode_ics)

    @test typeof(prob) <: EquationProblem
    @test typeof(prob) <: PODEProblem
    @test typeof(prob) <: AbstractProblemPODE
    @test equtype(prob) == PODE

    @test periodicity(prob).q == periodicity(equation(prob))
    @test periodicity(prob).p == NullPeriodicity()

    @test prob == PODEProblem(pode_eqs..., (t₀, t₁), Δt, pode_ics)
    @test prob ==
          PODEProblem(pode_eqs..., (t₀, t₁), Δt, pode_ics; invariants = NullInvariants(),
        parameters = NullParameters(), periodicity = NullPeriodicity())
    @test prob == PODEProblem(pode_eqs..., (t₀, t₁), Δt, pode_ics...)
    @test prob ==
          PODEProblem(
        pode_eqs..., (t₀, t₁), Δt, pode_ics...; invariants = NullInvariants(),
        parameters = NullParameters(), periodicity = NullPeriodicity())
    @test prob == PODEProblem(pode_eqs..., (t₀, t₁), Δt, pode_ics_raw...)
    @test prob == PODEProblem(
        pode_eqs..., (t₀, t₁), Δt, pode_ics_raw...; invariants = NullInvariants(),
        parameters = NullParameters(), periodicity = NullPeriodicity())

    # test compute_vectorfields!
    st = initialstate(prob)
    v = VectorfieldVariable(st.q)
    f = VectorfieldVariable(st.p)

    compute_vectorfields!(st, prob)
    initialguess(prob).v(v, st.t, st.q, st.p, parameters(prob))
    initialguess(prob).f(f, st.t, st.q, st.p, parameters(prob))

    @test st.q̇ == v
    @test st.ṗ == f
end

@testset "$(rpad("HODE Problem",80))" begin
    hode = HODE(hode_eqs...)
    prob = EquationProblem(hode, (t₀, t₁), Δt, hode_ics)

    @test typeof(prob) <: EquationProblem
    @test typeof(prob) <: HODEProblem
    @test typeof(prob) <: AbstractProblemPODE
    @test typeof(prob) <: AbstractProblemHODE
    @test equtype(prob) == HODE

    @test periodicity(prob).q == periodicity(equation(prob))
    @test periodicity(prob).p == NullPeriodicity()

    @test prob == HODEProblem(hode_eqs..., (t₀, t₁), Δt, hode_ics)
    @test prob ==
          HODEProblem(hode_eqs..., (t₀, t₁), Δt, hode_ics; invariants = NullInvariants(),
        parameters = NullParameters(), periodicity = NullPeriodicity())
    @test prob == HODEProblem(hode_eqs..., (t₀, t₁), Δt, hode_ics...)
    @test prob ==
          HODEProblem(
        hode_eqs..., (t₀, t₁), Δt, hode_ics...; invariants = NullInvariants(),
        parameters = NullParameters(), periodicity = NullPeriodicity())
    @test prob == HODEProblem(hode_eqs..., (t₀, t₁), Δt, hode_ics_raw...)
    @test prob == HODEProblem(
        hode_eqs..., (t₀, t₁), Δt, hode_ics_raw...; invariants = NullInvariants(),
        parameters = NullParameters(), periodicity = NullPeriodicity())

    # test compute_vectorfields!
    st = initialstate(prob)
    v = VectorfieldVariable(st.q)
    f = VectorfieldVariable(st.p)

    compute_vectorfields!(st, prob)
    initialguess(prob).v(v, st.t, st.q, st.p, parameters(prob))
    initialguess(prob).f(f, st.t, st.q, st.p, parameters(prob))

    @test st.q̇ == v
    @test st.ṗ == f
end

@testset "$(rpad("IODE Problem",80))" begin
    iode = IODE(iode_eqs...)
    prob = EquationProblem(iode, (t₀, t₁), Δt, iode_ics)

    @test typeof(prob) <: EquationProblem
    @test typeof(prob) <: IODEProblem
    @test typeof(prob) <: AbstractProblemIODE
    @test equtype(prob) == IODE

    @test periodicity(prob).q == periodicity(equation(prob))
    @test periodicity(prob).p == NullPeriodicity()
    @test periodicity(prob).v == NullPeriodicity()

    @test prob == IODEProblem(iode_eqs..., (t₀, t₁), Δt, iode_ics)
    @test prob ==
          IODEProblem(iode_eqs..., (t₀, t₁), Δt, iode_ics; invariants = NullInvariants(),
        parameters = NullParameters(), periodicity = NullPeriodicity())
    @test prob == IODEProblem(iode_eqs..., (t₀, t₁), Δt, iode_ics...)
    @test prob ==
          IODEProblem(
        iode_eqs..., (t₀, t₁), Δt, iode_ics...; invariants = NullInvariants(),
        parameters = NullParameters(), periodicity = NullPeriodicity())
    @test prob == IODEProblem(iode_eqs..., (t₀, t₁), Δt, iode_ics_raw...)
    @test prob == IODEProblem(
        iode_eqs..., (t₀, t₁), Δt, iode_ics_raw...; invariants = NullInvariants(),
        parameters = NullParameters(), periodicity = NullPeriodicity())

    @test nconstraints(prob) == length(initial_conditions(prob).v)

    # test compute_vectorfields!
    prob = IODEProblem(iode_eqs..., (t₀, t₁), Δt, iode_ics; v̄ = iode_v, f̄ = iode_f)

    st = initialstate(prob)
    v = VectorfieldVariable(st.q)
    f = VectorfieldVariable(st.p)

    compute_vectorfields!(st, prob)
    initialguess(prob).v(v, st.t, st.q, st.p, parameters(prob))
    initialguess(prob).f(f, st.t, st.q, st.q̇, parameters(prob))

    @test st.q̇ == v
    @test st.ṗ == f
end

@testset "$(rpad("LODE Problem",80))" begin
    lode = LODE(lode_eqs...)
    prob = EquationProblem(lode, (t₀, t₁), Δt, lode_ics)

    @test typeof(prob) <: EquationProblem
    @test typeof(prob) <: LODEProblem
    @test typeof(prob) <: AbstractProblemIODE
    @test typeof(prob) <: AbstractProblemLODE
    @test equtype(prob) == LODE

    @test periodicity(prob).q == periodicity(equation(prob))
    @test periodicity(prob).p == NullPeriodicity()
    @test periodicity(prob).v == NullPeriodicity()

    @test prob == LODEProblem(lode_eqs..., (t₀, t₁), Δt, lode_ics)
    @test prob ==
          LODEProblem(lode_eqs..., (t₀, t₁), Δt, lode_ics; invariants = NullInvariants(),
        parameters = NullParameters(), periodicity = NullPeriodicity())
    @test prob == LODEProblem(lode_eqs..., (t₀, t₁), Δt, lode_ics...)
    @test prob ==
          LODEProblem(
        lode_eqs..., (t₀, t₁), Δt, lode_ics...; invariants = NullInvariants(),
        parameters = NullParameters(), periodicity = NullPeriodicity())
    @test prob == LODEProblem(lode_eqs..., (t₀, t₁), Δt, lode_ics_raw...)
    @test prob == LODEProblem(
        lode_eqs..., (t₀, t₁), Δt, lode_ics_raw...; invariants = NullInvariants(),
        parameters = NullParameters(), periodicity = NullPeriodicity())

    @test nconstraints(prob) == length(initial_conditions(prob).v)

    # test compute_vectorfields!
    prob = LODEProblem(lode_eqs..., (t₀, t₁), Δt, lode_ics; v̄ = lode_v, f̄ = lode_f)

    st = initialstate(prob)
    v = VectorfieldVariable(st.q)
    f = VectorfieldVariable(st.p)

    compute_vectorfields!(st, prob)
    initialguess(prob).v(v, st.t, st.q, st.p, parameters(prob))
    initialguess(prob).f(f, st.t, st.q, st.q̇, parameters(prob))

    @test st.q̇ == v
    @test st.ṗ == f
end

@testset "$(rpad("DAE Problem",80))" begin
    dae = DAE(dae_eqs...)
    prob = EquationProblem(dae, (t₀, t₁), Δt, dae_ics_full)

    @test typeof(prob) <: EquationProblem
    @test typeof(prob) <: DAEProblem
    @test typeof(prob) <: AbstractProblemODE
    @test typeof(prob) <: AbstractProblemDAE
    @test equtype(prob) == DAE

    @test prob == DAEProblem(dae_eqs..., (t₀, t₁), Δt, dae_ics)
    @test prob ==
          DAEProblem(dae_eqs..., (t₀, t₁), Δt, dae_ics; invariants = NullInvariants(),
        parameters = NullParameters(), periodicity = NullPeriodicity())
    @test prob == DAEProblem(dae_eqs..., (t₀, t₁), Δt, dae_ics_full)
    @test prob ==
          DAEProblem(dae_eqs..., (t₀, t₁), Δt, dae_ics_full; invariants = NullInvariants(),
        parameters = NullParameters(), periodicity = NullPeriodicity())
    @test prob == DAEProblem(dae_eqs..., (t₀, t₁), Δt, dae_ics...)
    @test prob ==
          DAEProblem(dae_eqs..., (t₀, t₁), Δt, dae_ics...; invariants = NullInvariants(),
        parameters = NullParameters(), periodicity = NullPeriodicity())
    @test prob == DAEProblem(dae_eqs..., (t₀, t₁), Δt, dae_ics_full...)
    @test prob == DAEProblem(
        dae_eqs..., (t₀, t₁), Δt, dae_ics_full...; invariants = NullInvariants(),
        parameters = NullParameters(), periodicity = NullPeriodicity())
    @test prob == DAEProblem(dae_eqs..., (t₀, t₁), Δt, dae_ics_raw...)
    @test prob == DAEProblem(
        dae_eqs..., (t₀, t₁), Δt, dae_ics_raw...; invariants = NullInvariants(),
        parameters = NullParameters(), periodicity = NullPeriodicity())

    @test nconstraints(prob) == 1

    # @test initial_conditions(dae) == (t₀, [x₀], [λ₀], [λ₀])
    # @test eltype(dae)
    # @test arrtype(dae)
    # @test axes(dae) == axes(x₀)
    # @test ndims(dae) == 2
    # @test nsamples(dae) == 1

    dae = DAE(dae_eqs_full...)
    prob = EquationProblem(dae, (t₀, t₁), Δt, dae_ics_full)

    @test typeof(prob) <: EquationProblem
    @test typeof(prob) <: DAEProblem
    @test equtype(prob) == DAE

    @test prob == DAEProblem(dae_eqs_full..., (t₀, t₁), Δt, dae_ics)
    @test prob ==
          DAEProblem(dae_eqs_full..., (t₀, t₁), Δt, dae_ics; invariants = NullInvariants(),
        parameters = NullParameters(), periodicity = NullPeriodicity())
    @test prob == DAEProblem(dae_eqs_full..., (t₀, t₁), Δt, dae_ics_full)
    @test prob == DAEProblem(
        dae_eqs_full..., (t₀, t₁), Δt, dae_ics_full; invariants = NullInvariants(),
        parameters = NullParameters(), periodicity = NullPeriodicity())
    @test prob == DAEProblem(dae_eqs_full..., (t₀, t₁), Δt, dae_ics...)
    @test prob == DAEProblem(
        dae_eqs_full..., (t₀, t₁), Δt, dae_ics...; invariants = NullInvariants(),
        parameters = NullParameters(), periodicity = NullPeriodicity())
    @test prob == DAEProblem(dae_eqs_full..., (t₀, t₁), Δt, dae_ics_full...)
    @test prob == DAEProblem(
        dae_eqs_full..., (t₀, t₁), Δt, dae_ics_full...; invariants = NullInvariants(),
        parameters = NullParameters(), periodicity = NullPeriodicity())
    @test prob == DAEProblem(dae_eqs_full..., (t₀, t₁), Δt, dae_ics_raw...)
    @test prob == DAEProblem(
        dae_eqs_full..., (t₀, t₁), Δt, dae_ics_raw...; invariants = NullInvariants(),
        parameters = NullParameters(), periodicity = NullPeriodicity())

    # test compute_vectorfields!
    st = initialstate(prob)
    v = VectorfieldVariable(st.q)

    compute_vectorfields!(st, prob)
    initialguess(prob).v(v, st.t, st.q, parameters(prob))

    @test st.q̇ == v
end

@testset "$(rpad("PDAE Problem",80))" begin
    pdae = PDAE(pdae_eqs...)
    prob = EquationProblem(pdae, (t₀, t₁), Δt, pdae_ics_full)

    @test typeof(prob) <: EquationProblem
    @test typeof(prob) <: PDAEProblem
    @test typeof(prob) <: AbstractProblemPODE
    @test typeof(prob) <: AbstractProblemPDAE
    @test equtype(prob) == PDAE

    @test prob == PDAEProblem(pdae_eqs..., (t₀, t₁), Δt, pdae_ics)
    @test prob ==
          PDAEProblem(pdae_eqs..., (t₀, t₁), Δt, pdae_ics; invariants = NullInvariants(),
        parameters = NullParameters(), periodicity = NullPeriodicity())
    @test prob == PDAEProblem(pdae_eqs..., (t₀, t₁), Δt, pdae_ics_full)
    @test prob == PDAEProblem(
        pdae_eqs..., (t₀, t₁), Δt, pdae_ics_full; invariants = NullInvariants(),
        parameters = NullParameters(), periodicity = NullPeriodicity())
    @test prob == PDAEProblem(pdae_eqs..., (t₀, t₁), Δt, pdae_ics...)
    @test prob ==
          PDAEProblem(
        pdae_eqs..., (t₀, t₁), Δt, pdae_ics...; invariants = NullInvariants(),
        parameters = NullParameters(), periodicity = NullPeriodicity())
    @test prob == PDAEProblem(pdae_eqs..., (t₀, t₁), Δt, pdae_ics_full...)
    @test prob == PDAEProblem(
        pdae_eqs..., (t₀, t₁), Δt, pdae_ics_full...; invariants = NullInvariants(),
        parameters = NullParameters(), periodicity = NullPeriodicity())
    @test prob == PDAEProblem(pdae_eqs..., (t₀, t₁), Δt, pdae_ics_raw...)
    @test prob == PDAEProblem(
        pdae_eqs..., (t₀, t₁), Δt, pdae_ics_raw...; invariants = NullInvariants(),
        parameters = NullParameters(), periodicity = NullPeriodicity())

    @test nconstraints(prob) == 1

    # @test initial_conditions(dae) == (t₀, [x₀], [λ₀], [λ₀])
    # @test eltype(dae)
    # @test arrtype(dae)
    # @test axes(dae) == axes(x₀)
    # @test ndims(dae) == 2
    # @test nsamples(dae) == 1

    pdae = PDAE(pdae_eqs_full...)
    prob = EquationProblem(pdae, (t₀, t₁), Δt, pdae_ics_full)

    @test typeof(prob) <: EquationProblem
    @test typeof(prob) <: PDAEProblem
    @test equtype(prob) == PDAE

    @test prob == PDAEProblem(pdae_eqs_full..., (t₀, t₁), Δt, pdae_ics)
    @test prob == PDAEProblem(
        pdae_eqs_full..., (t₀, t₁), Δt, pdae_ics; invariants = NullInvariants(),
        parameters = NullParameters(), periodicity = NullPeriodicity())
    @test prob == PDAEProblem(pdae_eqs_full..., (t₀, t₁), Δt, pdae_ics_full)
    @test prob == PDAEProblem(
        pdae_eqs_full..., (t₀, t₁), Δt, pdae_ics_full; invariants = NullInvariants(),
        parameters = NullParameters(), periodicity = NullPeriodicity())
    @test prob == PDAEProblem(pdae_eqs_full..., (t₀, t₁), Δt, pdae_ics...)
    @test prob == PDAEProblem(
        pdae_eqs_full..., (t₀, t₁), Δt, pdae_ics...; invariants = NullInvariants(),
        parameters = NullParameters(), periodicity = NullPeriodicity())
    @test prob == PDAEProblem(pdae_eqs_full..., (t₀, t₁), Δt, pdae_ics_full...)
    @test prob == PDAEProblem(
        pdae_eqs_full..., (t₀, t₁), Δt, pdae_ics_full...; invariants = NullInvariants(),
        parameters = NullParameters(), periodicity = NullPeriodicity())
    @test prob == PDAEProblem(pdae_eqs_full..., (t₀, t₁), Δt, pdae_ics_raw...)
    @test prob == PDAEProblem(
        pdae_eqs_full..., (t₀, t₁), Δt, pdae_ics_raw...; invariants = NullInvariants(),
        parameters = NullParameters(), periodicity = NullPeriodicity())

    # test compute_vectorfields!
    st = initialstate(prob)
    v = VectorfieldVariable(st.q)
    f = VectorfieldVariable(st.p)

    compute_vectorfields!(st, prob)
    initialguess(prob).v(v, st.t, st.q, st.p, parameters(prob))
    initialguess(prob).f(f, st.t, st.q, st.p, parameters(prob))

    @test st.q̇ == v
    @test st.ṗ == f
end

@testset "$(rpad("HDAE Problem",80))" begin
    hdae = HDAE(hdae_eqs...)
    prob = EquationProblem(hdae, (t₀, t₁), Δt, hdae_ics_full)

    @test typeof(prob) <: EquationProblem
    @test typeof(prob) <: HDAEProblem
    @test typeof(prob) <: AbstractProblemPODE
    @test typeof(prob) <: AbstractProblemHODE
    @test typeof(prob) <: AbstractProblemPDAE
    @test equtype(prob) == HDAE

    @test prob == HDAEProblem(hdae_eqs..., (t₀, t₁), Δt, hdae_ics)
    @test prob ==
          HDAEProblem(hdae_eqs..., (t₀, t₁), Δt, hdae_ics; invariants = NullInvariants(),
        parameters = NullParameters(), periodicity = NullPeriodicity())
    @test prob == HDAEProblem(hdae_eqs..., (t₀, t₁), Δt, hdae_ics_full)
    @test prob == HDAEProblem(
        hdae_eqs..., (t₀, t₁), Δt, hdae_ics_full; invariants = NullInvariants(),
        parameters = NullParameters(), periodicity = NullPeriodicity())
    @test prob == HDAEProblem(hdae_eqs..., (t₀, t₁), Δt, hdae_ics...)
    @test prob ==
          HDAEProblem(
        hdae_eqs..., (t₀, t₁), Δt, hdae_ics...; invariants = NullInvariants(),
        parameters = NullParameters(), periodicity = NullPeriodicity())
    @test prob == HDAEProblem(hdae_eqs..., (t₀, t₁), Δt, hdae_ics_full...)
    @test prob == HDAEProblem(
        hdae_eqs..., (t₀, t₁), Δt, hdae_ics_full...; invariants = NullInvariants(),
        parameters = NullParameters(), periodicity = NullPeriodicity())
    @test prob == HDAEProblem(hdae_eqs..., (t₀, t₁), Δt, hdae_ics_raw...)
    @test prob == HDAEProblem(
        hdae_eqs..., (t₀, t₁), Δt, hdae_ics_raw...; invariants = NullInvariants(),
        parameters = NullParameters(), periodicity = NullPeriodicity())

    @test nconstraints(prob) == 1

    # @test initial_conditions(dae) == (t₀, [x₀], [λ₀], [λ₀])
    # @test eltype(dae)
    # @test arrtype(dae)
    # @test axes(dae) == axes(x₀)
    # @test ndims(dae) == 2
    # @test nsamples(dae) == 1

    hdae = HDAE(hdae_eqs_full...)
    prob = EquationProblem(hdae, (t₀, t₁), Δt, hdae_ics_full)

    @test typeof(prob) <: EquationProblem
    @test typeof(prob) <: HDAEProblem
    @test equtype(prob) == HDAE

    @test prob == HDAEProblem(hdae_eqs_full..., (t₀, t₁), Δt, hdae_ics)
    @test prob == HDAEProblem(
        hdae_eqs_full..., (t₀, t₁), Δt, hdae_ics; invariants = NullInvariants(),
        parameters = NullParameters(), periodicity = NullPeriodicity())
    @test prob == HDAEProblem(hdae_eqs_full..., (t₀, t₁), Δt, hdae_ics_full)
    @test prob == HDAEProblem(
        hdae_eqs_full..., (t₀, t₁), Δt, hdae_ics_full; invariants = NullInvariants(),
        parameters = NullParameters(), periodicity = NullPeriodicity())
    @test prob == HDAEProblem(hdae_eqs_full..., (t₀, t₁), Δt, hdae_ics...)
    @test prob == HDAEProblem(
        hdae_eqs_full..., (t₀, t₁), Δt, hdae_ics...; invariants = NullInvariants(),
        parameters = NullParameters(), periodicity = NullPeriodicity())
    @test prob == HDAEProblem(hdae_eqs_full..., (t₀, t₁), Δt, hdae_ics_full...)
    @test prob == HDAEProblem(
        hdae_eqs_full..., (t₀, t₁), Δt, hdae_ics_full...; invariants = NullInvariants(),
        parameters = NullParameters(), periodicity = NullPeriodicity())
    @test prob == HDAEProblem(hdae_eqs_full..., (t₀, t₁), Δt, hdae_ics_raw...)
    @test prob == HDAEProblem(
        hdae_eqs_full..., (t₀, t₁), Δt, hdae_ics_raw...; invariants = NullInvariants(),
        parameters = NullParameters(), periodicity = NullPeriodicity())

    # test compute_vectorfields!
    st = initialstate(prob)
    v = VectorfieldVariable(st.q)
    f = VectorfieldVariable(st.p)

    compute_vectorfields!(st, prob)
    initialguess(prob).v(v, st.t, st.q, st.p, parameters(prob))
    initialguess(prob).f(f, st.t, st.q, st.p, parameters(prob))

    @test st.q̇ == v
    @test st.ṗ == f
end

@testset "$(rpad("IDAE Problem",80))" begin
    idae = IDAE(idae_eqs...)
    prob = EquationProblem(idae, (t₀, t₁), Δt, idae_ics_full)

    @test typeof(prob) <: EquationProblem
    @test typeof(prob) <: IDAEProblem
    @test typeof(prob) <: AbstractProblemIODE
    @test typeof(prob) <: AbstractProblemIDAE
    @test equtype(prob) == IDAE

    @test prob == IDAEProblem(idae_eqs..., (t₀, t₁), Δt, idae_ics)
    @test prob ==
          IDAEProblem(idae_eqs..., (t₀, t₁), Δt, idae_ics; invariants = NullInvariants(),
        parameters = NullParameters(), periodicity = NullPeriodicity())
    @test prob == IDAEProblem(idae_eqs..., (t₀, t₁), Δt, idae_ics_full)
    @test prob == IDAEProblem(
        idae_eqs..., (t₀, t₁), Δt, idae_ics_full; invariants = NullInvariants(),
        parameters = NullParameters(), periodicity = NullPeriodicity())
    @test prob == IDAEProblem(idae_eqs..., (t₀, t₁), Δt, idae_ics...)
    @test prob ==
          IDAEProblem(
        idae_eqs..., (t₀, t₁), Δt, idae_ics...; invariants = NullInvariants(),
        parameters = NullParameters(), periodicity = NullPeriodicity())
    @test prob == IDAEProblem(idae_eqs..., (t₀, t₁), Δt, idae_ics_full...)
    @test prob == IDAEProblem(
        idae_eqs..., (t₀, t₁), Δt, idae_ics_full...; invariants = NullInvariants(),
        parameters = NullParameters(), periodicity = NullPeriodicity())
    @test prob == IDAEProblem(idae_eqs..., (t₀, t₁), Δt, idae_ics_raw...)
    @test prob == IDAEProblem(
        idae_eqs..., (t₀, t₁), Δt, idae_ics_raw...; invariants = NullInvariants(),
        parameters = NullParameters(), periodicity = NullPeriodicity())

    @test nconstraints(prob) == 1

    # @test initial_conditions(dae) == (t₀, [x₀], [λ₀], [λ₀])
    # @test eltype(dae)
    # @test arrtype(dae)
    # @test axes(dae) == axes(x₀)
    # @test ndims(dae) == 2
    # @test nsamples(dae) == 1

    idae = IDAE(idae_eqs_full...)
    prob = EquationProblem(idae, (t₀, t₁), Δt, idae_ics_full)

    @test typeof(prob) <: EquationProblem
    @test typeof(prob) <: IDAEProblem
    @test equtype(prob) == IDAE

    @test prob == IDAEProblem(idae_eqs_full..., (t₀, t₁), Δt, idae_ics)
    @test prob == IDAEProblem(
        idae_eqs_full..., (t₀, t₁), Δt, idae_ics; invariants = NullInvariants(),
        parameters = NullParameters(), periodicity = NullPeriodicity())
    @test prob == IDAEProblem(idae_eqs_full..., (t₀, t₁), Δt, idae_ics_full)
    @test prob == IDAEProblem(
        idae_eqs_full..., (t₀, t₁), Δt, idae_ics_full; invariants = NullInvariants(),
        parameters = NullParameters(), periodicity = NullPeriodicity())
    @test prob == IDAEProblem(idae_eqs_full..., (t₀, t₁), Δt, idae_ics)
    @test prob == IDAEProblem(
        idae_eqs_full..., (t₀, t₁), Δt, idae_ics; invariants = NullInvariants(),
        parameters = NullParameters(), periodicity = NullPeriodicity())
    @test prob == IDAEProblem(idae_eqs_full..., (t₀, t₁), Δt, idae_ics_full)
    @test prob == IDAEProblem(
        idae_eqs_full..., (t₀, t₁), Δt, idae_ics_full; invariants = NullInvariants(),
        parameters = NullParameters(), periodicity = NullPeriodicity())
    @test prob == IDAEProblem(idae_eqs_full..., (t₀, t₁), Δt, idae_ics_raw...)
    @test prob == IDAEProblem(
        idae_eqs_full..., (t₀, t₁), Δt, idae_ics_raw...; invariants = NullInvariants(),
        parameters = NullParameters(), periodicity = NullPeriodicity())

    # test compute_vectorfields!
    # prob = IDAEProblem(idae_eqs..., (t₀, t₁), Δt, idae_ics; v̄ = idae_v, f̄ = idae_f)

    st = initialstate(prob)
    v = VectorfieldVariable(st.q)
    f = VectorfieldVariable(st.p)

    compute_vectorfields!(st, prob)
    initialguess(prob).v(v, st.t, st.q, st.p, parameters(prob))
    initialguess(prob).f(f, st.t, st.q, st.q̇, parameters(prob))

    @test st.q̇ == v
    @test st.ṗ == f
end

@testset "$(rpad("LDAE Problem",80))" begin
    ldae = LDAE(ldae_eqs...)
    prob = EquationProblem(ldae, (t₀, t₁), Δt, ldae_ics_full)

    @test typeof(prob) <: EquationProblem
    @test typeof(prob) <: LDAEProblem
    @test typeof(prob) <: AbstractProblemIODE
    @test typeof(prob) <: AbstractProblemLODE
    @test typeof(prob) <: AbstractProblemIDAE
    @test equtype(prob) == LDAE

    @test prob == LDAEProblem(ldae_eqs..., (t₀, t₁), Δt, ldae_ics)
    @test prob ==
          LDAEProblem(ldae_eqs..., (t₀, t₁), Δt, ldae_ics; invariants = NullInvariants(),
        parameters = NullParameters(), periodicity = NullPeriodicity())
    @test prob == LDAEProblem(ldae_eqs..., (t₀, t₁), Δt, ldae_ics_full)
    @test prob == LDAEProblem(
        ldae_eqs..., (t₀, t₁), Δt, ldae_ics_full; invariants = NullInvariants(),
        parameters = NullParameters(), periodicity = NullPeriodicity())
    @test prob == LDAEProblem(ldae_eqs..., (t₀, t₁), Δt, ldae_ics...)
    @test prob ==
          LDAEProblem(
        ldae_eqs..., (t₀, t₁), Δt, ldae_ics...; invariants = NullInvariants(),
        parameters = NullParameters(), periodicity = NullPeriodicity())
    @test prob == LDAEProblem(ldae_eqs..., (t₀, t₁), Δt, ldae_ics_full...)
    @test prob == LDAEProblem(
        ldae_eqs..., (t₀, t₁), Δt, ldae_ics_full...; invariants = NullInvariants(),
        parameters = NullParameters(), periodicity = NullPeriodicity())
    @test prob == LDAEProblem(ldae_eqs..., (t₀, t₁), Δt, ldae_ics_raw...)
    @test prob == LDAEProblem(
        ldae_eqs..., (t₀, t₁), Δt, ldae_ics_raw...; invariants = NullInvariants(),
        parameters = NullParameters(), periodicity = NullPeriodicity())

    @test nconstraints(prob) == 1

    # @test initial_conditions(dae) == (t₀, [x₀], [λ₀], [λ₀])
    # @test eltype(dae)
    # @test arrtype(dae)
    # @test axes(dae) == axes(x₀)
    # @test ndims(dae) == 2
    # @test nsamples(dae) == 1

    ldae = LDAE(ldae_eqs_full...)
    prob = EquationProblem(ldae, (t₀, t₁), Δt, ldae_ics_full)

    @test typeof(prob) <: EquationProblem
    @test typeof(prob) <: LDAEProblem
    @test equtype(prob) == LDAE

    @test prob == LDAEProblem(ldae_eqs_full..., (t₀, t₁), Δt, ldae_ics)
    @test prob == LDAEProblem(
        ldae_eqs_full..., (t₀, t₁), Δt, ldae_ics; invariants = NullInvariants(),
        parameters = NullParameters(), periodicity = NullPeriodicity())
    @test prob == LDAEProblem(ldae_eqs_full..., (t₀, t₁), Δt, ldae_ics_full)
    @test prob == LDAEProblem(
        ldae_eqs_full..., (t₀, t₁), Δt, ldae_ics_full; invariants = NullInvariants(),
        parameters = NullParameters(), periodicity = NullPeriodicity())
    @test prob == LDAEProblem(ldae_eqs_full..., (t₀, t₁), Δt, ldae_ics...)
    @test prob == LDAEProblem(
        ldae_eqs_full..., (t₀, t₁), Δt, ldae_ics...; invariants = NullInvariants(),
        parameters = NullParameters(), periodicity = NullPeriodicity())
    @test prob == LDAEProblem(ldae_eqs_full..., (t₀, t₁), Δt, ldae_ics_full...)
    @test prob == LDAEProblem(
        ldae_eqs_full..., (t₀, t₁), Δt, ldae_ics_full...; invariants = NullInvariants(),
        parameters = NullParameters(), periodicity = NullPeriodicity())
    @test prob == LDAEProblem(ldae_eqs_full..., (t₀, t₁), Δt, ldae_ics_raw...)
    @test prob == LDAEProblem(
        ldae_eqs_full..., (t₀, t₁), Δt, ldae_ics_raw...; invariants = NullInvariants(),
        parameters = NullParameters(), periodicity = NullPeriodicity())

    # test compute_vectorfields!
    prob = LDAEProblem(ldae_eqs..., (t₀, t₁), Δt, ldae_ics; v̄ = ldae_v, f̄ = ldae_f)

    st = initialstate(prob)
    v = VectorfieldVariable(st.q)
    f = VectorfieldVariable(st.p)

    compute_vectorfields!(st, prob)
    initialguess(prob).v(v, st.t, st.q, st.p, parameters(prob))
    initialguess(prob).f(f, st.t, st.q, st.q̇, parameters(prob))

    @test st.q̇ == v
    @test st.ṗ == f
end

@testset "$(rpad("SDE Problem",80))" begin
    sde = SDE(sde_v, sde_B, TestNoise())
    prob = EquationProblem(sde, (t₀, t₁), Δt, sde_ics)

    @test typeof(prob) <: EquationProblem
    @test typeof(prob) <: SDEProblem
    @test typeof(prob) <: AbstractProblemSDE
    @test equtype(prob) == SDE

    @test periodicity(prob).q == periodicity(equation(prob))

    @test prob == SDEProblem(sde_v, sde_B, TestNoise(), (t₀, t₁), Δt, sde_ics)
    @test prob == SDEProblem(
        sde_v, sde_B, TestNoise(), (t₀, t₁), Δt, sde_ics; invariants = NullInvariants(),
        parameters = NullParameters(), periodicity = NullPeriodicity())
    @test prob == SDEProblem(sde_v, sde_B, TestNoise(), (t₀, t₁), Δt, sde_ics...)
    @test prob == SDEProblem(
        sde_v, sde_B, TestNoise(), (t₀, t₁), Δt, sde_ics...; invariants = NullInvariants(),
        parameters = NullParameters(), periodicity = NullPeriodicity())
    @test prob == SDEProblem(sde_v, sde_B, TestNoise(), (t₀, t₁), Δt, sde_ics_raw...)
    @test prob == SDEProblem(sde_v, sde_B, TestNoise(), (t₀, t₁), Δt,
        sde_ics_raw...; invariants = NullInvariants(),
        parameters = NullParameters(), periodicity = NullPeriodicity())

    # test compute_vectorfields!
    prob = SDEProblem(
        sde_eqs..., TestNoise(), (t₀, t₁), Δt, sde_ics; parameters = sde_params)

    st = initialstate(prob)
    v = VectorfieldVariable(st.q)

    compute_vectorfields!(st, prob)
    initialguess(prob).v(v, st.t, st.q, parameters(prob))

    @test st.q̇ == v
end

@testset "$(rpad("PSDE Problem",80))" begin
    psde = PSDE(psde_v, psde_f, psde_B, psde_G, TestNoise())
    prob = EquationProblem(psde, (t₀, t₁), Δt, psde_ics)

    @test typeof(prob) <: EquationProblem
    @test typeof(prob) <: PSDEProblem
    @test typeof(prob) <: AbstractProblemPSDE
    @test equtype(prob) == PSDE

    @test periodicity(prob).q == periodicity(equation(prob))
    @test periodicity(prob).p == NullPeriodicity()

    @test prob == PSDEProblem(
        psde_v, psde_f, psde_B, psde_G, TestNoise(), (t₀, t₁), Δt, psde_ics)
    @test prob == PSDEProblem(psde_v, psde_f, psde_B, psde_G, TestNoise(), (t₀, t₁),
        Δt, psde_ics; invariants = NullInvariants(),
        parameters = NullParameters(), periodicity = NullPeriodicity())
    @test prob == PSDEProblem(
        psde_v, psde_f, psde_B, psde_G, TestNoise(), (t₀, t₁), Δt, psde_ics...)
    @test prob == PSDEProblem(psde_v, psde_f, psde_B, psde_G, TestNoise(), (t₀, t₁),
        Δt, psde_ics...; invariants = NullInvariants(),
        parameters = NullParameters(), periodicity = NullPeriodicity())
    @test prob == PSDEProblem(
        psde_v, psde_f, psde_B, psde_G, TestNoise(), (t₀, t₁), Δt, psde_ics_raw...)
    @test prob == PSDEProblem(psde_v, psde_f, psde_B, psde_G, TestNoise(), (t₀, t₁),
        Δt, psde_ics_raw...; invariants = NullInvariants(),
        parameters = NullParameters(), periodicity = NullPeriodicity())

    # test compute_vectorfields!
    prob = PSDEProblem(
        psde_eqs..., TestNoise(), (t₀, t₁), Δt, psde_ics; parameters = sde_params)

    st = initialstate(prob)
    v = VectorfieldVariable(st.q)
    f = VectorfieldVariable(st.p)

    compute_vectorfields!(st, prob)
    initialguess(prob).v(v, st.t, st.q, st.p, parameters(prob))
    initialguess(prob).f(f, st.t, st.q, st.p, parameters(prob))

    @test st.q̇ == v
    @test st.ṗ == f
end

@testset "$(rpad("SPSDE Problem",80))" begin
    psde = SPSDE(spsde_v, spsde_f1, spsde_f2, spsde_B, spsde_G1, spsde_G2, TestNoise())
    prob = EquationProblem(psde, (t₀, t₁), Δt, spsde_ics)

    @test typeof(prob) <: EquationProblem
    @test typeof(prob) <: SPSDEProblem
    @test typeof(prob) <: AbstractProblemSPSDE
    @test equtype(prob) == SPSDE

    @test periodicity(prob).q == periodicity(equation(prob))
    @test periodicity(prob).p == NullPeriodicity()

    @test prob == SPSDEProblem(spsde_v, spsde_f1, spsde_f2, spsde_B, spsde_G1, spsde_G2,
        TestNoise(), (t₀, t₁), Δt, spsde_ics)
    @test prob == SPSDEProblem(spsde_v, spsde_f1, spsde_f2, spsde_B, spsde_G1, spsde_G2,
        TestNoise(), (t₀, t₁), Δt, spsde_ics; invariants = NullInvariants(),
        parameters = NullParameters(), periodicity = NullPeriodicity())
    @test prob == SPSDEProblem(spsde_v, spsde_f1, spsde_f2, spsde_B, spsde_G1, spsde_G2,
        TestNoise(), (t₀, t₁), Δt, spsde_ics...)
    @test prob == SPSDEProblem(
        spsde_v, spsde_f1, spsde_f2, spsde_B, spsde_G1, spsde_G2, TestNoise(),
        (t₀, t₁), Δt, spsde_ics...; invariants = NullInvariants(),
        parameters = NullParameters(), periodicity = NullPeriodicity())
    @test prob == SPSDEProblem(spsde_v, spsde_f1, spsde_f2, spsde_B, spsde_G1, spsde_G2,
        TestNoise(), (t₀, t₁), Δt, spsde_ics_raw...)
    @test prob == SPSDEProblem(
        spsde_v, spsde_f1, spsde_f2, spsde_B, spsde_G1, spsde_G2, TestNoise(),
        (t₀, t₁), Δt, spsde_ics_raw...; invariants = NullInvariants(),
        parameters = NullParameters(), periodicity = NullPeriodicity())

    # test compute_vectorfields!
    prob = SPSDEProblem(
        spsde_eqs..., TestNoise(), (t₀, t₁), Δt, spsde_ics; parameters = sde_params)

    st = initialstate(prob)
    v = VectorfieldVariable(st.q)
    f = VectorfieldVariable(st.p)

    compute_vectorfields!(st, prob)
    initialguess(prob).v(v, st.t, st.q, st.p, parameters(prob))
    initialguess(prob).f(f, st.t, st.q, st.p, parameters(prob))

    @test st.q̇ == v
    @test st.ṗ == f
end

@testset "$(rpad("DELE Problem", 80))" begin
    dele = DELE(dele_eqs...)
    prob = EquationProblem(dele, (t₀, t₁), Δt, dele_ics)

    @test typeof(prob) <: EquationProblem
    @test typeof(prob) <: DELEProblem
    @test typeof(prob) <: AbstractProblemDELE
    @test equtype(prob) === DELE

    @test periodicity(prob).q == periodicity(equation(prob))
    @test initial_conditions(prob) == (t = t₀, q̄ = x₀, q = x₁)

    @test prob == DELEProblem(dele_eqs..., (t₀, t₁), Δt, dele_ics)
    @test prob == DELEProblem(dele_eqs..., (t₀, t₁), Δt, dele_ics;
        invariants = NullInvariants(), parameters = NullParameters(),
        periodicity = NullPeriodicity())
    @test prob == DELEProblem(dele_eqs..., (t₀, t₁), Δt, dele_ics...)
    @test prob == DELEProblem(dele_eqs..., (t₀, t₁), Δt, dele_ics...;
        invariants = NullInvariants(), parameters = NullParameters(),
        periodicity = NullPeriodicity())
    @test prob == DELEProblem(dele_eqs..., (t₀, t₁), Δt, x₀, x₁)
    @test prob == DELEProblem(dele_eqs..., (t₀, t₁), Δt, x₀, x₁;
        invariants = NullInvariants(), parameters = NullParameters(),
        periodicity = NullPeriodicity())

    per = ([-π, 0.0], [π, 2π])
    probp = DELEProblem(dele_eqs..., (t₀, t₁), Δt, dele_ics; periodicity = per)
    @test periodicity(probp).q == per
end

module ExternalEquationTypes
using GeometricEquations
using GeometricBase: GeometricBase

struct ODE{T} <: GeometricEquation{NullInvariants, NullParameters, NullPeriodicity}
    val::T
end

struct CustomEquation{T} <:
       GeometricEquation{NullInvariants, NullParameters, NullPeriodicity}
    val::T
end

struct PlainEquation <: GeometricEquation{NullInvariants, NullParameters, NullPeriodicity} end

const ExternalEq = Union{ODE, CustomEquation, PlainEquation}
GeometricEquations.check_initial_conditions(::ExternalEq, ics::NamedTuple) = true
GeometricEquations.check_methods(::ExternalEq, timespan, ics, params) = true
GeometricBase.datatype(::ExternalEq, ics::NamedTuple) = eltype(ics.q)
GeometricBase.arrtype(::ExternalEq, ics::NamedTuple) = typeof(ics.q)
end

@testset "$(rpad("External Equation Types and Inference", 80))" begin
    # Equation type in another module with the same name as GeometricEquations.ODE
    ext_ode = ExternalEquationTypes.ODE(1)
    prob_ode = @inferred EquationProblem(ext_ode, (t₀, t₁), Δt, ode_ics)
    @test equtype(prob_ode) === ExternalEquationTypes.ODE
    @test equtype(prob_ode) !== GeometricEquations.ODE
    @test prob_ode isa EquationProblem{ExternalEquationTypes.ODE}
    @test !(prob_ode isa ODEProblem)

    # Equation type whose name does not exist in GeometricEquations
    ext_custom = ExternalEquationTypes.CustomEquation(1)
    prob_custom = @inferred EquationProblem(ext_custom, (t₀, t₁), Δt, ode_ics)
    @test equtype(prob_custom) === ExternalEquationTypes.CustomEquation
    @test prob_custom isa EquationProblem{ExternalEquationTypes.CustomEquation}

    # Non-parametric equation type in another module
    ext_plain = ExternalEquationTypes.PlainEquation()
    prob_plain = @inferred EquationProblem(ext_plain, (t₀, t₁), Δt, ode_ics)
    @test equtype(prob_plain) === ExternalEquationTypes.PlainEquation
    @test prob_plain isa EquationProblem{ExternalEquationTypes.PlainEquation}

    # Built-in equation problem constructor infers concrete superType
    ode = ODE(ode_v)
    prob = @inferred EquationProblem(ode, (t₀, t₁), Δt, ode_ics)
    @test equtype(prob) === ODE
end
