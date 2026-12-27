- **Export `isconstantmetric` trait for equations and problems.** `isconstantmetric` defaults to
  `false` on `GeometricEquation`, forwards from `GeometricProblem` (including `EquationProblem` and
  `EnsembleProblem`) to its underlying equation, and returns the constant-metric flag on
  `MetriplecticODE`.
