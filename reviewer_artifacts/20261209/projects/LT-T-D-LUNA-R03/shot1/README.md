# PCSAFTModel

Self-contained Julia implementation of the non-associating Gross–Sadowski PC-SAFT equation of state.

The implementation supports one- and two-component systems using explicit component parameters and only Julia standard-library functionality.

Public interfaces are declared in `submission.toml`:

- `evaluate_state`
- `evaluate_pressure`
- `bubble_point`

External units are K, Pa, mol/m³, kg/m³, J/mol, and J/(mol K). Segment diameters are supplied in Å and internally converted through

```text
N_A = 6.02214076e23 mol^-1
1 Å = 1e-10 m
```

The gas constant is

```text
R = 8.31446261815324 J/(mol K)
```

The residual caloric convention is

```text
Hres/(RT) = -T (∂a_res/∂T)_(rho,x) + Z - 1
Sres/R = -T (∂a_res/∂T)_(rho,x) - a_res
```

where `a_res` is the reduced molar residual Helmholtz energy. Invalid inputs raise `ArgumentError`; unsuccessful numerical solutions return `converged = false`.