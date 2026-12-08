# PCSAFT

A self-contained Julia implementation of the 2001 Gross–Sadowski
non-associating perturbed-chain SAFT equation of state. It supports pure
fluids, mixtures, homogeneous density calculations, residual properties,
fugacity coefficients, and binary isothermal bubble points.

The implementation uses only Julia Base. Association and polar
contributions are intentionally outside its scope.

## Conventions

Inputs and outputs use SI units:

- temperature: K
- pressure: Pa
- molar density: mol/m³
- mass density: kg/m³
- energy: J/mol
- entropy: J/(mol K)
- molar mass input: g/mol

The explicit exceptions are `sigma_A`, in angstrom, and `epsilon_K`,
which is epsilon divided by Boltzmann's constant in kelvin.

Constants are `R = 8.31446261815324 J/(mol K)` and the exact SI
Avogadro constant `N_A = 6.02214076e23 mol^-1`.

Component vectors must share an order, compositions must sum to one,
and `kij` must be symmetric with a zero diagonal.

## Loading and use

```julia
include("src/PCSAFT.jl")
using .PCSAFT

T = 298.15
P = 1.0e6
x = [1.0]
m = [1.0]
sigma = [3.7039]
epsilon = [150.03]
molar_mass = [16.043]
kij = zeros(1, 1)

state = evaluate_state(
    T, P, x, m, sigma, epsilon, molar_mass, kij, "stable"
)

fixed_density = evaluate_pressure(
    T, state.rho_mol_m3, x, m, sigma, epsilon, kij
)
```

A binary bubble point uses the same explicit parameter convention:

```julia
bubble = bubble_point(
    T, [0.5, 0.5],
    [1.2414, 1.0],
    [3.2992, 3.7039],
    [89.223, 150.03],
    [28.0134, 16.0425],
    [0.0 0.03; 0.03 0.0]
)
```

Returned objects include a `converged` flag. Invalid dimensions,
nonpositive thermodynamic inputs, non-normalized compositions, and
invalid interaction matrices raise clear argument errors.

## Numerical approach

The residual Helmholtz energy follows Appendix A of Gross and Sadowski
(2001). Pressure, caloric derivatives, and composition derivatives are
taken from that common Helmholtz formulation using complex-step
differentiation. Density roots are bracketed in packing-fraction space.
For `"stable"`, the available root with minimum residual Gibbs energy is
selected; `"vapor"` and `"liquid"` select the lowest and highest roots.

The project was self-reviewed against the limiting ideal-gas behavior,
the thermodynamic identities for residual enthalpy and entropy,
composition normalization, pressure reconstruction, density-root
ordering, and the supplied pure-fluid and binary parameter conventions.

The evaluator manifest is `submission.toml`; the entry file is
`src/PCSAFT.jl`.