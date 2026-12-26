- **Add `PoissonODE` and `MetriplecticODE` equation, problem, and ensemble types.** Non-canonical
  Hamiltonian (`PoissonODE`, `PoissonODEProblem`, `PoissonODEEnsemble`) and metriplectic
  (`MetriplecticODE`, `MetriplecticODEProblem`, `MetriplecticODEEnsemble`) systems support
  matrix-free bracket actions or constant square finite `AbstractMatrix` brackets, optional
  gradients and auto-derived vector fields (in the Morrison sign convention q̇ = P ∇H + G ∇S,
  including purely dissipative `MetriplecticODE` flows), optional analytic derivative hooks,
  `ODEProblem` conversion, and the exported traits `haspoisson`, `hasmetric`, `hasentropy`, and
  `isconstantbracket`.
