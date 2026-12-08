# Self-contained Julia PC-SAFT

This project implements the non-associating Perturbed-Chain Statistical Associating Fluid Theory equation of state described by Gross and Sadowski (2001).

Only Julia standard-library functionality is used. Association and polar-interaction terms are outside the scope of this submission.

## Interfaces

```julia
using YourModule

state = evaluate_state(
    T_K,
    P_Pa,
    x,
    m,
    sigma_A,
    epsilon_K,
    molar_mass_g_mol,
    kij,
    "stable",
)

pressure = evaluate_pressure(
    T_K,
    rho_mol_m3,
    x,
    m,
    sigma_A,
    epsilon_K,
    kij,
)

bubble = bubble_point(
    T_K,
    x_liquid,
    m,
    sigma_A,
    epsilon_K,
    molar_mass_g_mol,
    kij,
)
```

The state result contains `rho_mol_m3`, `Z`, `Ares_J_mol`, `Hres_J_mol`, `Sres_J_mol_K`, `lnphi`, `phi`, and `converged`.

The pressure result contains `P_Pa`, `Z`, `Ares_J_mol`, and `converged`.

The bubble result contains `P_Pa`, normalized `y_vapor`, liquid and vapor molar densities, and `converged`.

## Units and conventions

External units are:

- temperature: K
- pressure: Pa
- molar density: mol/m³
- mass density: kg/m³
- molar mass: g/mol
- residual energies: J/mol
- residual entropy: J/(mol K)
- `sigma_A`: Å
- `epsilon_K`: epsilon divided by the Boltzmann constant, in K

The gas constant is `R = 8.31446261815324 J/(mol K)`. The internal Avogadro constant is `6.0221413e23 mol⁻¹`, and number density is internally represented in molecules/Å³.

The primary `Sres_J_mol_K` value is the residual entropy at fixed molar volume and temperature, matching the convention used by the supplied reference values. `Sres_PT_J_mol_K` is also returned for the pressure-temperature convention.

`phase` may be `"vapor"`, `"liquid"`, or `"stable"`. Vapor and liquid select the lowest- and highest-density roots, respectively. Stable selects the root with the lowest residual Gibbs-energy contribution among available roots.

Invalid dimensions, nonpositive thermodynamic inputs, invalid compositions, and nonsymmetric interaction matrices raise `ArgumentError`. Numerical root failures are reported with `converged = false`.