# TitanPCSAFT

TitanPCSAFT is a self-contained Julia implementation of the non-associating Gross-Sadowski PC-SAFT equation of state for pure fluids and binary mixtures. It uses only Julia standard libraries.

## Interfaces

The submission manifest is `submission.toml`, and the entry module is `src/TitanPCSAFT.jl`.

```julia
using TitanPCSAFT

p = evaluate_pressure(
    T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij
)

s = evaluate_state(
    T_K, P_Pa, x, m, sigma_A, epsilon_K,
    molar_mass_g_mol, kij, "stable"
)

b = bubble_point(
    T_K, x_liquid, m, sigma_A, epsilon_K,
    molar_mass_g_mol, kij
)
```

Valid state phase selectors are `"stable"`, `"vapor"`, and `"liquid"`. The stable selector compares the residual Gibbs departure of all discovered positive-compressibility roots.

Always inspect the returned `converged` field.

## Units

External units are:

- temperature: K
- pressure: Pa
- molar density: mol/m3
- mass density: kg/m3
- energy: J/mol
- entropy: J/(mol K)
- molar mass input: g/mol
- segment diameter `sigma_A`: angstrom
- segment energy `epsilon_K`: epsilon divided by Boltzmann's constant, in K

The implementation uses `R = 8.31446261815324 J/(mol K)`, `N_A = 6.02214076e23 mol^-1`, and `1 angstrom = 1e-10 m`.

Association and polar contributions are outside scope.

## Formulation

The residual Helmholtz energy contains the hard-chain and dispersion contributions of Gross and Sadowski (2001). Pressure follows from the density derivative. Fugacity coefficients are computed from composition derivatives of the extensive residual Helmholtz energy at fixed temperature and volume. Residual enthalpy and fixed-density residual entropy are obtained from a centered temperature derivative.

Density roots are bracketed over the physical packing-fraction interval without evaluating the singular closest-packing endpoint. Invalid dimensions, nonpositive state variables, invalid compositions, and invalid interaction matrices are rejected explicitly.