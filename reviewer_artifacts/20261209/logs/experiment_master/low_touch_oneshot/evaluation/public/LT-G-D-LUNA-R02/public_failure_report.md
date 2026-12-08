# Public failure report

- Run: `LT-G-D-LUNA-R02`
- Submission structure: pass
- Compile/load: fail
- Public physics suite: not executed because the project did not load
- Candidate evaluator exit code: 1

## Disclosed compiler diagnostic

Julia reported a candidate-source parse error at `src/PCSAFT.jl:26:17`:

```text
26.855641362?       192.6722644652495  -38.8044300520628
             ^
space required before `?` operator
```

This report contains no private test information. The complete immutable compiler log is retained separately by the evaluator.
