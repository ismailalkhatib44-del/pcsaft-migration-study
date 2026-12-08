# TitanPCSAFT

A self-contained Julia implementation of the non-associating
Gross-Sadowski PC-SAFT equation of state. It supports pure fluids and binary
mixtures with explicit component parameters.

Only Julia standard libraries are used.

## Units and conventions

Inputs and outputs use SI units except `sigma_A`, which is in angstrom.

- Temperature: K
- Pressure: Pa
- Molar density: mol/m3
- Mass density: kg/m3
- Energy: J/mol
- Entropy: J/(mol K)
- `epsilon_K`: epsilon divided by Boltzmann's constant, in K
- Molar mass input: g/mol
- `kij`: symmetric, dimensionless, and zero on its diagonal

The implementation uses:

- `R = 8.31446261815324 J/(mol K)`
- `N_A = 6.02214076e23 mol^-1`
- `1 angstrom = 1e-10 m`

Association and polar contributions are intentionally outside scope.

## Loading

```julia
using Pkg
Pkg.activate(".")
using TitanPCSAFT
```

The frozen evaluator can alternatively include `src/TitanPCSAFT.jl` and use
the exported functions from `TitanPCSAFT`.

## Fixed-density calculation

```julia
m = [1.0]
sigma = [3.7039]
epsilon = [150.03]
x = [1.0]
kij = zeros(1, 1)

r = evaluate_pressure(298.15, 400.0, x, m, sigma, epsilon, kij)
println(r.P_Pa, " ", r.Z)
```

## State at specified pressure

```julia
m = [1.2414, 1.0]
sigma = [3.2992, 3.7039]
epsilon = [89.223, 150.03]
molar_mass = [28.0134, 16.0425]
x = [0.5, 0.5]
kij = [0.0 0.03; 0.03 0.0]

s = evaluate_state(
    298.15, 2.0e6, x, m, sigma, epsilon, molar_mass, kij, "stable"
)
println(s.rho_mol_m3, " ", s.Ares_J_mol, " ", s.lnphi)
```

`"vapor"` selects the lowest-density root, `"liquid"` selects the
highest-density root, and `"stable"` selects the root with the lowest molar
Gibbs departure among the discovered roots.

## Binary bubble point

```julia
b = bubble_point(
    110.0, [0.2, 0.8], m, sigma, epsilon, molar_mass, kij
)
println(b.P_Pa, " ", b.y_vapor)
```

The bubble calculation directly solves equality of both component
fugacities and phase pressures. Always inspect `converged` before using a
result.

## Scientific formulation

The residual Helmholtz energy contains the hard-chain and dispersion
contributions from Gross and Sadowski (2001). Pressure follows from its
density derivative. Fugacity coefficients are evaluated from derivatives
of the extensive residual Helmholtz energy at fixed temperature and
volume. Residual enthalpy and entropy use a centered temperature derivative
at fixed molar density.

The implementation was self-reviewed against the supplied equations,
universal coefficient table, SI conversions, ideal-density limit, input
validation requirements, and pure/mixture interface dimensions. The
submission manifest is `submission.toml`; its entry file is
`src/TitanPCSAFT.jl`.