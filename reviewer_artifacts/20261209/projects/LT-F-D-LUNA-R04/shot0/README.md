# PCSAFT

Self-contained Julia implementation of the non-associating perturbed-chain
SAFT equation of state of Gross and Sadowski.

Only Julia standard functionality is used. The implementation supports pure
fluids and binary mixtures with explicit component parameters.

## Units

External inputs and outputs use:

- temperature: K
- pressure: Pa
- molar density: mol/m³
- molar mass: g/mol
- segment diameter `sigma_A`: Å
- segment energy `epsilon_K`: K
- residual energy: J/mol
- residual entropy: J/(mol K)

The gas constant is

```text
R = 8.31446261815324 J/(mol K)
```

The internal molecule-density conversion uses

```text
N_A = 6.022e23 mol^-1
```

## API

```julia
using PCSAFT

state = evaluate_state(
    298.15,             # temperature, K
    1.0e6,              # pressure, Pa
    [1.0],              # composition
    [1.0],              # segment number
    [3.7039],           # segment diameter, Å
    [150.03],           # epsilon/k, K
    [16.0425],          # molar mass, g/mol
    [0.0;;],            # kij
    "stable"
)
```

The state result contains `rho_mol_m3`, `Z`, `Ares_J_mol`,
`Hres_J_mol`, `Sres_J_mol_K`, `lnphi`, `phi`, and `converged`.

For a fixed density:

```julia
p = evaluate_pressure(
    298.15,
    411.0,
    [1.0],
    [1.0],
    [3.7039],
    [150.03],
    [0.0;;]
)
```

For a binary bubble point:

```julia
bubble = bubble_point(
    250.0,
    [0.5, 0.5],
    [1.0, 2.0],
    [3.70, 3.62],
    [150.0, 208.1],
    [16.0425, 44.0956],
    [0.0 0.0; 0.0 0.0]
)
```

`phase` may be `"stable"`, `"vapor"`, or `"liquid"`.
Density roots are found within the physical packing-fraction range below
the hard-sphere closest-packing limit. Failed numerical calculations are
reported with `converged = false` where applicable.