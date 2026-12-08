# PCSAFT

This project implements the non-associating perturbed-chain SAFT equation of state of Gross and Sadowski (2001) for pure fluids and binary mixtures.

Only Julia standard-library functionality is used.

## Units

External inputs and outputs use:

- Temperature: K
- Pressure: Pa
- Molar density: mol/m³
- Mass density: kg/m³
- Segment diameter: Å
- Segment energy parameter: epsilon/k in K
- Molar mass: g/mol
- Residual enthalpy: J/mol
- Residual entropy: J/(mol K)

The implementation uses:

- `R = 8.31446261815324 J/(mol K)`
- `N_A = 6.022e23 mol⁻¹`
- `1 Å = 1e-10 m`

The returned residual entropy follows the pressure-temperature convention in the supplied appendix:
`Sres/R = -T*(dares/dT) - ares + log(Z)`.

## Interfaces

```julia
evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)
```

Returns `P_Pa`, `Z`, `Ares_J_mol`, and `converged`.

```julia
evaluate_state(
    T_K, P_Pa, x, m, sigma_A, epsilon_K,
    molar_mass_g_mol, kij, phase
)
```

The phase is `"stable"`, `"vapor"`, or `"liquid"`. The result includes density, mass density, compressibility, residual Helmholtz energy, residual enthalpy, residual entropy, `lnphi`, `phi`, and `converged`.

```julia
bubble_point(
    T_K, x_liquid, m, sigma_A, epsilon_K,
    molar_mass_g_mol, kij
)
```

This is a binary isothermal bubble-point calculation. The result includes pressure, normalized vapor composition, liquid and vapor molar densities, and `converged`.

Compositions must be nonnegative and sum to one. The `kij` matrix must be symmetric with zero diagonal. Association and polar contributions are intentionally outside the model scope.