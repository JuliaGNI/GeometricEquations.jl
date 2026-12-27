# Release Notes

All notable changes to GeometricEquations.jl.

This package is pre-1.0, so *every* minor release is potentially breaking in the sense of
[SemVer](https://semver.org) for `0.x` versions. The sections below name what actually
changed, so that a compat-only bump can be told apart from a rename or a change in results.

This file was started on 2026-08-31 and deliberately holds no entries for what preceded it. 68
versions were released before it, the most recent `v0.21.2`, and none of them are written up
here: the record of that history is `git log` and the tags. It is named as a gap rather than
reconstructed, because a changelog assembled after the fact loses exactly the reasoning that
makes it worth keeping.

## [0.21.11] — 2026-12-27

### New Features

- **Add `PoissonODE` and `MetriplecticODE` equation, problem, and ensemble types.** Non-canonical
  Hamiltonian (`PoissonODE`, `PoissonODEProblem`, `PoissonODEEnsemble`) and metriplectic
  (`MetriplecticODE`, `MetriplecticODEProblem`, `MetriplecticODEEnsemble`) systems support
  matrix-free bracket actions or constant square finite `AbstractMatrix` brackets, optional
  gradients and auto-derived vector fields (in the Morrison sign convention q̇ = P ∇H + G ∇S,
  including purely dissipative `MetriplecticODE` flows), optional analytic derivative hooks,
  `ODEProblem` conversion, and the exported traits `haspoisson`, `hasmetric`, `hasentropy`, and
  `isconstantbracket`.
- **Export `isconstantmetric` trait for equations and problems.** `isconstantmetric` defaults to
  `false` on `GeometricEquation`, forwards from `GeometricProblem` (including `EquationProblem` and
  `EnsembleProblem`) to its underlying equation, and returns the constant-metric flag on
  `MetriplecticODE`.

## [0.21.10] — 2026-12-25

### Added

- The manual renders the docstrings for `GeometricEquation`, `GeometricProblem`, `DELE`,
  `DELEProblem`, and `DELEEnsemble` on the Equations, Problems, and Ensembles pages, so
  downstream manuals can cross-reference them via DocumenterInterLinks (`@extref`). No API or
  runtime behaviour changes.

### Changed

- `test/quality/explicit_imports.jl` enables `all_explicit_imports_are_public` and
  `all_qualified_accesses_are_public` with explicit allowlists for the non-public names used from
  `Base` and `GeometricBase`, instead of disabling both checks.

### Fixed

- `EquationProblem` and `EnsembleProblem` no longer call `eval(typeof(equ).name.name)` to obtain
  the equation's `superType`; they use `typeof(equ).name.wrapper` instead. Downstream packages can
  now construct problems and ensembles inside a `PrecompileTools.@compile_workload` without
  failing incremental compilation, equation subtypes defined in other modules (including types
  sharing a name with a `GeometricEquations` type) keep their own `UnionAll` as `superType` rather
  than evaluating in `GeometricEquations`, and `EquationProblem` infers `superType` concretely.
- The docstrings for `GeometricEquation`, `DELE`, `DELEProblem`, and `DELEEnsemble` match their
  signatures and types: `OptionalPeriodicity` and the `periodicity` field of `DELE` document a
  2-tuple of `AbstractArray`s `(lower, upper)` or `NullPeriodicity` (instead of a single
  `AbstractArray`), `DELEProblem` and `DELEEnsemble` document `q̄` and `q` as the `ics`
  `NamedTuple` keys (matching `initialstate`), and the `D1Ld` interface template uses `D1`
  consistently.

## [0.21.9] — 2026-11-24

### Changed

- **`GeometricEquations.ntimesteps(timespan, timestep)` is public.** It is the rule by which
  `ntime(::EquationProblem)` and `check_noise(::GridProcess, …)` count the steps of a run, and it
  is declared `public`, not exported. A package that builds a time grid, such as GeometricSolutions
  with `TimeSeries(t₀, t₁, Δt)`, can call it instead of keeping a copy of the rule, so there is one
  rule. Its docstring, now on the Problems page, defines `T` (the one type to which `t₀`, `t₁` and
  the time step are promoted) and states in which type the count is evaluated: floating-point
  times are converted to `W = promote_type(T, Float64)` and every expression, the tolerance
  `8 * eps(T) * max(abs(t₀), abs(t₁))` included, is evaluated in `W` (read in `T`, the formula can
  round a `Float16` tolerance up and accept a count the code does not return); fixed-width integers
  and their rationals count in `widen(T)`. The count equals the steps of GeometricSolutions'
  `TimeSeries` grid for a time step that points from `t₀` to `t₁`; for a wrong-sign step
  `ntimesteps` returns the magnitude, which GeometricSolutions does not.

### Fixed

- **`ntimesteps` no longer overflows for integer and rational times over a wide span.** The exact
  branch counted with `div(t₁ - t₀, h, RoundToZero)`, so `t₁ - t₀` overflowed when the span was
  wider than `typemax` of the time type. With `Int64`, from −5·10¹⁸ to 5·10¹⁸ in steps of 10¹⁸,
  the difference wrapped and the count was 8 instead of 10, silently; with `Rational{Int64}` the
  same span threw `OverflowError`. Fixed-width integers and their rationals now count in `widen`
  of the time type, so the count is 10 for both, in both directions; other exact types, such as
  `Bool`, count in their own type as before. With `Int64`, GeometricSolutions' `TimeSeries`
  already gave 10 steps on this span, so `ntime(problem)` and the solution grid disagreed there.
  The overflow is in 0.21.8.
- **K2 (`ntime(problem)` rounds up, 0.1/0.01 gave 11) is closed.** The fix was released in 0.21.8,
  and `ntimesteps((0.0, 0.1), 0.01)` is 10 there; the entry is removed from `KNOWN_ISSUES.md`.

## [0.21.8] — 2026-11-23

### Changed

- **A cancelled step of `Dependents.yml` gives an inconclusive row.** When a step of a dependent
  is cancelled, as after the job's timeout, the row names the cancelled step as inconclusive, and
  the job fails. Before, `.github/dependents.jl` stopped with "cannot classify" and wrote no row.
  An excluded dependent stays excluded.

### Fixed

- **`ntime(::EquationProblem)` counts the steps of the time grid, and this changes results for
  some spans.** The count (and the internal `ntimesteps(timespan, timestep)`, which also sets the
  length `check_noise` demands of a `GridProcess`) was `abs(div(t₁ - t₀, Δt, RoundUp))`. It was
  wrong in two ways:
  - A span of whole steps whose float quotient lies just above the integer got one step too many.
    Over spans `mλ` in steps `λ/k` (`k = 1:200`, `m = 1:10`, from zero), 1038 of 2000 `Float64`
    and 985 of 2000 `Float32` spans counted one step too many.
  - A span that is not a whole number of steps counted the partial step at the end, so the
    problem ran past `t₁`. **Such spans now take one step fewer**: span 1.0 with step 0.3 gives
    3 steps (before 4), and with step 0.35 gives 2. A caller that relied on the old count for
    these spans sees a different step count, not a compat effect.

  The rule is now `n = round((t₁ - t₀) / Δt)` when `t₀ + n·Δt` is within `8·eps·max(|t₀|, |t₁|)`
  of `t₁`, else the quotient rounds toward zero; the count is the magnitude, whatever the sign of
  `Δt`. The endpoints and the step are converted to `promote_type(T, Float64)` before the quotient
  and the end-point residual are computed, so that `t₁ - t₀` does not round in a narrow time type
  (in `Float16`, the span 0.5 to 1025 in steps of 0.5 gave 2048 steps instead of 2049); the
  tolerance stays that of the time type `T`. It equals the number of steps of the grid that
  GeometricSolutions' `TimeSeries(t₀, t₁, Δt)` builds, which uses the same rule. Exact time types
  (integers, rationals) count whole steps exactly with `div(t₁ - t₀, Δt, RoundToZero)`, so a
  rational span cannot overflow in the end-point check. A `GridProcess` needs no increment for a
  partial last step.
  A zero `Δt` throws `ArgumentError("time step cannot be zero")` (before, `InexactError`).

## [0.21.7] — 2026-11-14

### Changed

- **The `Aqua` floor in `test/Project.toml` is 0.8.14** (from 0.8). Aqua 0.8.0 to 0.8.13 do not
  know the method table of Julia 1.12, so at the old floor the piracy check errors with
  `type Core.TypeName has no field mt` on the package's Julia floor; the method-ambiguity and
  persistent-task checks also fail there. The CI `Downgrade` job resolves the test dependencies
  at their lower bounds, and 0.8.14 is the first release that reads the method table of the
  released Julia 1.12 (`Core.methodtable`).
- **A pull request that changes `src/`, `ext/` or `Project.toml` runs the `core` tests of the 15
  direct dependents against the pull request** (`.github/workflows/Dependents.yml`, advisory). The
  list is `.github/dependents.toml`, written by `harness dependents`. Each dependent has a setup
  step (`Pkg.develop` of this package) and a test step. A dependent whose setup or tests fail runs
  again against `main`: a failure that `main` does not have fails the job as a regression, failed
  tests on both are reported as known red, a failed setup against `main` is reported as
  inconclusive and also fails the job, and a version outside a dependent's `[compat]` is reported
  as excluded.

### Fixed

- `getperiodicity` on an equation with periodicity no longer has the unbound type parameter
  `DT` in its signature, which Aqua reports on Julia nightly. The method takes the element type
  from `eltype(AT)` and returns the same result.

## [0.21.6] — 2026-10-24

### Changed

- CI uploads coverage from the `Julia 1 - ubuntu-latest` job instead of `Julia min`, and a test
  job saves the Julia cache only when it succeeds.
- **Julia 1.12 is the floor** (`[compat] julia = "1.12"`, from 1.11). A patch release, because no
  API changes: a caller on Julia 1.11 can no longer install this version.
  The package has no version-conditional code and no workaround for Julia 1.11, so nothing is
  deleted and nothing under `src/` changes.

## [0.21.5] — 2026-10-01

### Changed

- The test files mirror `src/`, and the two shared fixtures are in `test/helpers/`.
  `test/runtests.jl` runs them in one `core` group. The test dependencies are in
  `test/Project.toml`, not in `[extras]` and `[targets]`. Random draws in the tests use a fixed
  seed. Nothing under `src/` changes.
- `test/quality/aqua.jl` runs `Aqua.test_all`. One check is marked broken: the undefined export
  `AbstractEquationDELE` (#39).
- `Project.toml` has a `[compat]` entry `Random = "1"` (#40).
- The tests assert a predicate directly: `@test hasvectorfield(ode)` and
  `@test !hassecondary(ode)`, not `== true` and `== false`. The 222 assertions are stricter, as a
  predicate that returns a non-`Bool` now fails. Nothing under `src/` changes.
- `test/Project.toml` has no `[compat]` entries for `GeometricBase`, `Parameters` and `Random`.
  These are dependencies of the package, so the root `Project.toml` alone bounds them: a test or
  docs environment carries a `[compat]` entry only for a dependency that the package does not
  have. Nothing under `src/` changes.
- `test/quality/explicit_imports.jl` runs `ExplicitImports.test_explicit_imports` in the `core`
  group. It checks for stale explicit imports, imports and qualified accesses through a module
  that does not own the name, and self-qualified accesses.
- The `ndims` method for `SubstepProblem` is defined as `Base.ndims`, its owner, rather than
  through `GeometricBase.ndims`. It is the same function, so the method is unchanged.
- The test constants `dele_eqs` and `dele_igs` are each declared on one line, as
  `const dele_eqs = …`, rather than with `const` alone on the line before. fatou reports
  no `parse-error` for them (K3).
- The "Geometric Ensemble" testset no longer builds the two unused initial-condition vectors
  `ics_sva` and `ics_arr`. fatou reports no `unused-binding` for them. Nothing under `src/`
  changes.
- `KNOWN_ISSUES.md` follows the known-issues form, with one-sentence headings in the present
  tense; no code changes.
- The `[compat]` floors are raised to `GeometricBase = "0.15.0"` and `julia = "1.11"`, because
  GeometricBase 0.15 declares its stubs public and requires Julia 1.11. Julia 1.10 users keep
  0.21.4.

## [0.21.4] — 2026-09-18

### Changed

- Every tracked source file is now Unicode NFC-normalised. The package was largely NFD — exactly
  four graphemes are rewritten, `ū` (215 times), `ḡ` (166), `ṗ` (32) and `ẋ` (10), each stored as a
  base letter followed by a combining mark rather than as one codepoint — which is an artefact of
  macOS rather than a decision.

  For ten of the fifteen files this is invisible: Julia's parser normalises identifiers to NFC, so
  the compiled symbols were already precomposed and nothing about dispatch, field names or method
  resolution changes. What changes is that the source now matches what a keyboard, an editor
  search, a `grep` pattern or an automated replacement produces. In an NFD file a pattern typed in
  NFC matches nothing at all, silently, and that is the failure this removes.

  The one behavioural difference is in `Base.show`, in the five remaining files. `HDAE`, `IDAE`,
  `LDAE` and `PDAE` print the literals `"   ū = "` and `"   ḡ = "`, and `DAE` prints the first of
  them; string literals are *not* parser-normalised, so those nine lines previously emitted
  decomposed bytes. Rendered output is unchanged to a reader, but code comparing it byte-for-byte
  against a string written in NFC would have failed before and succeeds now. No package in this
  tree that depends on GeometricEquations makes such a comparison, `src` and `test` contain no
  `Symbol("…")` literal at all, and the package has no doctests.

  The diff is mechanical and can be checked as such: every changed file is exactly the NFC
  normalisation of its predecessor. `scripts/verify_nfc.jl` asserts the standing invariant that
  every tracked `.jl`, `.md` and `.toml` file satisfies `s == Unicode.normalize(s, :NFC)`. Note
  that this is not the same as having no combining marks — `q̇`, `v̄`, `f̄`, `x̄` and `t̄` have no
  precomposed codepoint and remain two codepoints under NFC.

### Removed

- The `SPDAE` split partitioned DAE type, together with `SPDAEProblem` and `SPDAEEnsemble`.

  No code written against 0.21.3 is affected. `src/daes/spdae.jl` had not been part of the package
  since February 2024, when its `include` and all three exports were commented out rather than
  repaired, so `using GeometricEquations` never defined `SPDAE` and no caller could name it. No
  integrator ever used it either: in GeometricIntegrators the type appeared only in an export list,
  a `get_invariants` type union and the definition itself, all of which went when the equations
  moved to this package.

  What remained was a file stale against the refactor that moved initial conditions out of the
  equation types. `SPDAE` still carried `d`, `m`, `t₀`, `q₀`, `p₀`, `λ₀` and `μ₀` as fields and
  defined `Base.similar` on the equation rather than `initialstate` — an interface no other
  equation type has had for two years. A half-finished `StateVector` → `StateVariable` rename had
  additionally collapsed two `similar` methods onto one signature and left the surviving
  constructors forwarding to methods that no longer existed. Reviving the type would mean redoing
  that migration for something with no consumer, so it is removed instead;
  `git log --follow -- src/daes/spdae.jl` has it if it is ever wanted back.

- The three unexported `get_invariants` methods in `src/conversion.jl`.

  No code written against 0.21.3 is affected: the name is not exported, is not documented, and has
  no caller in this package, in GeometricIntegrators, or anywhere else under `Packages/` or
  `Experiments/`.

  They are the pre-split accessor. Born 2021-03-04 in GeometricIntegrators
  (`src/equations/conversion.jl`, commit `a8fff44b`) and imported here with the rest of the
  equations in July 2021, they were left behind by commit `8ef01fc` of August 2021, which renamed
  `get_functions`/`get_solutions`/`get_invariants` to `functions`/`solutions`/`invariants`
  throughout — `conversion.jl` is not among the twenty-one files in that commit, so its three
  copies kept the old name and stopped being reachable through the public interface.

  What replaced them is `invariants(equ, params)` in `src/geometric_equation.jl`, which dispatches
  the argument list through the per-type `_get_invariant`. That is the same computation, generic
  rather than three hand-written type unions, and it also covers `SDE`, `PSDE` and `SPSDE`, which
  `get_invariants` never did.

  The third method's union read `Union{PODE, HODE, PDAE, PDAE}` — `PDAE` twice, so `HDAE` matched
  none of the three methods and `get_invariants` of an `HDAE` was a `MethodError`. The duplicate
  was present in the 2021 original, which is the evidence that these methods were never once
  called. Repairing the union to `Union{PODE, HODE, PDAE, HDAE}` would have revived a second,
  redundant implementation of a working accessor, so the methods are deleted instead.

  The four `# TODO: Convert invariants and pass to ODE`-style comments in the same file are
  untouched. That work is still open; it would be written against `invariants(equ, params)`.

### Fixed

- `convert(IODEProblem, prob::LODEProblem)` threw on every call. It now works.

  Two field names on the same line were wrong. `prob.tspep` is not a field of anything — it is a
  slip of `prob.timestep`, left behind by commit `ee73472` (`tstep -> timestep and tspan ->
  timespan`), which renamed the field everywhere else including the three sibling conversions in
  the same file. And `prob.ics.λ` names a field that a `LODEProblem` does not have: the initial
  conditions of an `LODE` are `(q, p, v)`, and the third positional argument of `IODEProblem` is
  the initial `v`, so it is now `prob.ics.v`.

  The two are independent, and the `λ` one is the one that actually surfaces: positional arguments
  of this call are not evaluated left to right, so `prob.ics.λ` raises its `FieldError` first and
  hides `tspep` behind it. Repairing only the typo would have left the method throwing.

  This is the only one of the four `Base.convert` methods that was broken, and it had been broken
  since `ee73472`. Nothing caught it because `src/conversion.jl` had no live test coverage at all —
  see below.

- Converting a `PODEProblem` or `HODEProblem` that has periodicity to an `ODEProblem` or
  `SODEProblem` threw. `extend_periodicity` treated `periodicity(equ)`, a `(lower, upper)` tuple, as
  a single vector and called `zero` on the tuple itself. It now extends each half separately: the
  momentum block appended to `lower` and `upper` is filled with `-Inf`/`+Inf` respectively, the
  package's own encoding of "not periodic". Only the periodic case was affected — the default
  `NullPeriodicity` returns early and was already covered.

### Added

- `test/conversion_tests.jl`, covering all four `Base.convert` methods between problem types.

  Every `convert` assertion in the suite had been commented out since commit `3db1ccb`, the split
  of equations into equations and problems. They could not simply be uncommented: they call
  `convert(ODE, pode)` on *equations*, read `equ.t₀` and `equ.q₀[begin]`, and use the pre-`f3ed29c`
  argument order — an interface that no longer exists on either side. Conversion moved to problems
  in that same split, so the tests are written fresh against the current one.

  Each conversion is checked for the resulting problem type, that the timespan, timestep and
  initial conditions carry over, and that the vector fields of the converted problem agree with the
  reference ones. That last part is what a one-line field-name slip surviving a package-wide rename
  needs in order to be caught.

  The suite also covers the periodicity extension across the `ODEProblem`/`SODEProblem`
  conversions, which is what caught the `extend_periodicity` defect fixed above.

## [0.21.3] — 2026-09-02

Nothing existing is renamed or removed, so code written against 0.21.2 keeps working — with two
caveats that stop this from being purely additive. `noise` and `noisedims` are newly *exported*,
so a package that both `using`s GeometricEquations and `using`s another package exporting a
generic of the same name will now see an ambiguity it did not see before, and has to qualify.
And building a stochastic problem whose driving `GridProcess` is too short for the run is now an
error where it was previously accepted (see below); code relying on that acceptance was already
heading for an out-of-bounds read partway through the integration.

### New Features

- Concrete noise processes `WienerProcess(m)` and `GridProcess(ΔW, ΔZ)`, together with the
  accessors `noise` and `noisedims` on the stochastic equations and their problems.

  `SDE`, `PSDE` and `SPSDE` have carried a `noise::AbstractStochasticProcess` field since 0.21,
  but there was nothing to put in it: `AbstractStochasticProcess` is an empty marker, so every
  caller had to declare its own type just to name the noise, and no consumer could ask that type
  anything. `GeometricProblems` had a `KuboNoise` for exactly this reason. A stochastic integrator
  in particular could not size its increment vectors, because nothing said how many Wiener
  processes an equation was driven by.

  For a caller this means the noise dimension now lives with the problem rather than having to be
  passed to the integrator alongside it, and `noisedims(problem)` answers it. `WienerProcess(m)`
  says only *which* noise drives the equation; the integrator draws the increments, since only it
  knows whether the scheme needs strong or weak ones. `GridProcess` prescribes the increments
  instead, which is what makes a run reproducible, lets two schemes be compared on one sample
  path, and — with zero increments — reduces a stochastic problem to its deterministic drift.

- A `GridProcess` that is too short for the run it is attached to is now rejected when the problem
  is built, rather than sending an integrator off the end of `ΔW` partway through. `ntime(process)`
  reports how many steps a process prescribes increments for.
