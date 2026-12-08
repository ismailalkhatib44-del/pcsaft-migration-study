# PCSAFT

Self-contained Julia implementation of the non-associating Perturbed-Chain SAFT equation of state described by Gross and Sadowski (2001).

External units are K, Pa, mol/m3, kg/m3, J/mol, and J/(mol K). Segment diameters are supplied in angstrom and segment energies as epsilon/k in kelvin.

The implementation supports one- and two-component systems with explicit molecular parameters, composition, and symmetric binary interaction parameters. It uses Julia standard-library functionality only; `LinearAlgebra` is used for dot products.

The manifest is `submission.toml`, and the entry module is `src/PCSAFT.jl`.

Public interfaces:

```julia
using PCSAFT

state = evaluate_state(
    298.15, 1.0e6, [1.0],
    [1.0], [3.7039], [150.03], [16.0425],
    zeros(1, 1)
)

pressure = evaluate_pressure(
    298.15, 400.0, [1.0],
    [1.0], [3.7039], [150.03],
    zeros(1, 1)
)

bubble = bubble_point(
    300.0, [0.5, 0.5],
    [1.0, 2.0], [3.7, 3.6], [150.0, 208.0],
    [16.04, 44.10], zeros(2, 2)
)
```

The homogeneous-state result includes molar density, mass density, compressibility factor, residual Helmholtz energy, residual enthalpy, residual entropy, fugacity coefficients, and `converged`.