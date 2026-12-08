# PCSAFT

This project implements the original Gross–Sadowski (2001)
non-associating PC-SAFT equation of state for one- and two-component
systems. It uses only Julia Base functionality.

## Conventions

Inputs and outputs use SI units:

- temperature: K
- pressure: Pa
- molar density: mol/m³
- mass density: kg/m³
- energy: J/mol
- entropy: J/(mol K)

`epsilon_K` denotes epsilon/k in kelvin. `sigma_A` is the one explicit
non-SI input and is given in angstrom. Molar masses are supplied in
g/mol. The implementation uses

- `R = 8.31446261815324 J/(mol K)`
- `N_A = 6.02214076e23 mol^-1`
- `1 angstrom = 1e-10 m`

The model includes hard-sphere, hard-chain, and dispersion
contributions. It does not include association or polar terms. The
inverse form of the Gross–Sadowski `C1` expression is used, consistent
with equations 13 and 25 and the correction noted in the supplied
Fortran source.

Compositions are normalized internally. `kij` must be symmetric with a
zero diagonal. Component parameters are always explicit; the package
does not contain compound-name dispatch or case-specific lookup logic.

## Loading

```julia
include("src/PCSAFT.jl")
using .PCSAFT
```

The evaluator entry points are declared in `submission.toml`.

## Fixed-density pressure

```julia
T = 298.15
rho = 400.0
x = [1.0]
m = [1.2414]
sigma_A = [3.2992]
epsilon_K = [89.223]
kij = zeros(1, 1)

result = evaluate_pressure(
    T, rho, x, m, sigma_A, epsilon_K, kij
)
```

The result contains `P_Pa`, `Z`, `Ares_J_mol`, and `converged`.

## Homogeneous state

```julia
molar_mass_g_mol = [28.0134]

state = evaluate_state(
    298.15, 1.0e6, x, m, sigma_A, epsilon_K,
    molar_mass_g_mol, kij, "stable"
)
```

The phase selector may be `"stable"`, `"vapor"`, or `"liquid"`.
The result contains:

- `rho_mol_m3`
- `rho_mass_kg_m3`
- `Z`
- `Ares_J_mol`
- `Hres_J_mol`
- `Sres_J_mol_K`
- `lnphi` and `phi`
- `converged`

Density roots are found in packing fraction below the closest-packing
limit. Vapor and liquid select the lowest- and highest-density roots.
Stable selection minimizes the residual Gibbs expression at the
specified temperature, pressure, and composition.

## Binary bubble point

```julia
x_liquid = [0.5, 0.5]
m = [1.0, 2.0020]
sigma_A = [3.7039, 3.6184]
epsilon_K = [150.03, 208.11]
molar_mass_g_mol = [16.0425, 44.0956]
kij = [0.0 0.0; 0.0 0.0]

bubble = bubble_point(
    300.0, x_liquid, m, sigma_A, epsilon_K,
    molar_mass_g_mol, kij
)
```

The result contains `P_Pa`, normalized `y_vapor`,
`rho_liquid_mol_m3`, `rho_vapor_mol_m3`, and `converged`. A failed
phase-root or equilibrium calculation is returned with
`converged=false` and `NaN` numerical fields.

## Numerical checks

The implementation is organized around the residual Helmholtz energy.
Pressure uses its analytic density derivative as given in Appendix A.
Residual enthalpy and entropy use the Appendix A thermodynamic
identities and a fourth-order centered temperature derivative at fixed
molar density. Fugacity coefficients are derivatives of total residual
Helmholtz energy with respect to component mole number at fixed volume.

Reasoning-based checks applied during migration included:

- the low-density limit approaches `Z = 1` and zero residual properties;
- `P = Z rho R T`;
- mass density equals molar density times mixture molar mass;
- vapor compositions are normalized;
- bubble-point updates impose equal component fugacities;
- the complete seven-row dispersion coefficient table matches the
  supplied Fortran and paper;
- no association, polar, external-library, executable, or lookup-table
  dependency is present.