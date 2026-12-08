# PCSAFT.jl

A self-contained Julia implementation of the non-associating Gross–Sadowski
PC-SAFT equation of state for pure fluids and mixtures. It uses only Julia
Base and accepts explicit component parameters.

## Conventions

External units are:

- temperature: K
- pressure: Pa
- molar density: mol/m³
- mass density: kg/m³
- energy: J/mol
- entropy: J/(mol K)
- `sigma_A`: Å
- `epsilon_K`: ε/kB in K
- molar mass: g/mol

The implementation uses `R = 8.31446261815324 J/(mol K)` and
`N_A = 6.02214076e23 mol⁻¹`. Binary parameters use
`epsilon_ij = sqrt(epsilon_i*epsilon_j)*(1-kij)`.

Association and polar contributions are intentionally outside scope.
`Sres_J_mol_K` is the fixed-volume residual entropy convention represented
by the supplied reference results:

`Sres = -R*(a_res + T*(∂a_res/∂T)_rho,x)`.

## Loading

```julia
include("src/PCSAFT.jl")
using .PCSAFT
```

The frozen evaluator discovers the module through `submission.toml`; the
entry file is `src/PCSAFT.jl`.

## Fixed-density pressure

```julia
T = 298.15
rho = 411.0
x = [1.0]
m = [1.0]
sigma = [3.7039]
epsilon = [150.03]
kij = zeros(1, 1)

result = evaluate_pressure(T, rho, x, m, sigma, epsilon, kij)
```

The result contains `P_Pa`, `Z`, `Ares_J_mol`, and `converged`.

## Homogeneous state

```julia
state = evaluate_state(
    298.15, 1.0e6,
    [1.0],
    [1.0],
    [3.7039],
    [150.03],
    [16.0425],
    zeros(1, 1),
    "stable",
)
```

Use `"vapor"` for the lowest-density root, `"liquid"` for the
highest-density root, or `"stable"` for the root with the lowest residual
Gibbs departure. The returned object contains density, mass density,
compressibility factor, residual Helmholtz energy, residual enthalpy,
residual entropy, fugacity coefficients, and a convergence flag.

## Binary bubble point

```julia
bubble = bubble_point(
    423.15,
    [0.5, 0.5],
    [1.0, 2.0020],
    [3.7039, 3.6184],
    [150.03, 208.11],
    [16.0425, 44.0956],
    zeros(2, 2),
)
```

The calculation enforces equality of component fugacities and returns
`P_Pa`, normalized `y_vapor`, both phase densities, and `converged`.
A supercritical or otherwise rootless specification is reported with
`converged=false` and `NaN` scalar outputs.

## Validation and safeguards

Inputs are normalized only after checking that compositions are finite,
nonnegative, and have positive sum. Parameter dimensions, positive
temperatures and pressures, positive component parameters, symmetric
`kij`, and zero `kij` diagonal are checked explicitly. Density roots are
restricted below the hard-sphere closest-packing limit.

The implementation was self-reviewed against the supplied equations,
including the hard-chain reference, mixture dispersion moments,
density derivatives, thermodynamic temperature derivative, fugacity
definition, and the units and entropy convention exposed by the public
reference rows.