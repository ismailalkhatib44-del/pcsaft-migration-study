# PCSAFT

This project is a self-contained Julia implementation of the non-associating
Gross-Sadowski (2001) perturbed-chain SAFT equation of state. It supports pure
fluids and binary mixtures using explicit component parameters. It has no
external package dependencies.

## Units and conventions

Inputs and outputs use SI units except for `sigma_A`, which is supplied in
angstrom:

- temperature: K
- pressure: Pa
- molar density: mol/m3
- mass density: kg/m3
- energy: J/mol
- entropy: J/(mol K)
- molar mass input: g/mol
- `epsilon_K`: epsilon/k in K

The implementation uses:

- `R = 8.31446261815324 J/(mol K)`
- `N_A = 6.02214076e23 mol^-1`
- `1 angstrom = 1e-10 m`

`Ares_J_mol` and `Hres_J_mol` are residual molar properties. The returned
`Sres_J_mol_K` is the fixed-(T,v) residual entropy used by the supplied public
reference results:

`Sres/R = -T*(d ares/dT)_rho - ares`

where `ares = Ares/(RT)`. A fixed-(T,P) residual entropy would additionally
contain `R*log(Z)`.

## Loading

From the project root:

```julia
include("src/PCSAFT.jl")
using .PCSAFT
```

## Fixed-density pressure

```julia
T = 298.15
rho = 411.0
x = [1.0]
m = [1.0]
sigma_A = [3.7039]
epsilon_K = [150.03]
kij = zeros(1, 1)

result = evaluate_pressure(T, rho, x, m, sigma_A, epsilon_K, kij)
```

The result contains `P_Pa`, `Z`, `Ares_J_mol`, and `converged`.

## Homogeneous state

```julia
molar_mass_g_mol = [16.0425]

state = evaluate_state(
    T, 1.0e6, x, m, sigma_A, epsilon_K,
    molar_mass_g_mol, kij, "stable",
)
```

The phase selector is `"stable"`, `"vapor"`, or `"liquid"`. The returned object
contains:

- `rho_mol_m3`
- `rho_mass_kg_m3`
- `Z`
- `Ares_J_mol`
- `Hres_J_mol`
- `Sres_J_mol_K`
- `lnphi` and `phi`
- `converged`

All admissible density roots are bracketed in packing-fraction space. Vapor and
liquid select the lowest- and highest-density roots. Stable selection minimizes
the residual Gibbs energy among the roots.

## Binary bubble point

```julia
T = 250.0
x_liquid = [0.5, 0.5]
m = [1.0, 2.0020]
sigma_A = [3.7039, 3.6184]
epsilon_K = [150.03, 208.11]
molar_mass_g_mol = [16.0425, 44.0956]
kij = [0.0 0.0; 0.0 0.0]

bubble = bubble_point(
    T, x_liquid, m, sigma_A, epsilon_K,
    molar_mass_g_mol, kij,
)
```

The bubble result contains `P_Pa`, normalized `y_vapor`,
`rho_liquid_mol_m3`, `rho_vapor_mol_m3`, and `converged`. The solver uses
liquid- and vapor-root fugacity coefficients and accepts a result only when
both component fugacity residuals close.

Invalid dimensions, nonpositive thermodynamic inputs, invalid compositions,
and nonsymmetric interaction matrices raise clear exceptions. Calculations
that are validly specified but do not yield a requested phase or bubble point
return `converged = false` with non-result numeric fields set to `NaN`.