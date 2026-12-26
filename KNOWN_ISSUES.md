# Known issues

## Upstream

### K4 · `GeometricBase.StateVariable` does not specialize `Base.dataids`, so `Base.mightalias` and `Base.unalias` return false negatives for wrappers over shared storage.

- location: `GeometricBase` 0.15.8 `src/data/state_variables.jl:186`
- evidence: `buf = [1.0, 2.0, 3.0]; sv = StateVariable(buf)` gives
  `@which Base.dataids(sv)` equal to `dataids(A::AbstractArray) @ Base abstractarray.jl:1611`,
  with `Base.dataids(sv) != Base.dataids(buf)` and `Base.mightalias(buf, sv) == false` even though
  `parent(sv) === buf`. `_ConstantBracketAction` and the derived vector fields in
  `GeometricEquations` work around this locally by unwrapping `parent` recursively before calling
  `Base.mightalias`; `GeometricBase` should implement `Base.dataids(sv::AbstractStateVariable) =
  Base.dataids(parent(sv))`.
- kind: upstream
- found: 2026-12-26
