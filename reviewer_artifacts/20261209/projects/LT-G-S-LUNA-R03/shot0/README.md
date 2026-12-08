# PCSAFT

Self-contained Julia implementation of the non-associating perturbed-chain
SAFT equation of state of Gross and Sadowski (2001).

The public interfaces are:

```julia
using PCSAFT

state = evaluate_state(T, P, x, m, sigma_A, epsilon_K, molar_mass_g_mol, kij, "stable")
p = evaluate_pressure(T, rho, x, m, sigma_A, epsilon_K, kij)
bubble = bubble_point(T, x_liquid, m, sigma_A, epsilon_K, molar_mass_g_mol, kij)
```

External units are SI: temperature in K, pressure in Pa, molar density in
mol/m³, mass density inputs in kg/kmol-equivalent parameter form g/mol,
and energy outputs in J/mol or J/(mol K). Segment diameters are supplied in
angstroms. `epsilon_K` is epsilon divided by Boltzmann's constant.

The implementation uses the Gross-Sadowski universal power-series constants,
temperature-dependent Barker-Henderson diameters, Lorentz-Berthelot segment
mixing, symmetric binary `kij`, density-root selection, fugacity
coefficients, and numerical thermodynamic derivatives. Association and polar
terms
are not included.

`Sres_J_mol_K` follows the residual entropy at fixed density convention used
by the supplied reference values. The gas constant is
`R = 8.31446261815324 J/(mol K)` and Avogadro's constant is
`6.02214076e23 mol⁻¹`.

The returned `converged` flag is false when a physical density root or bubble
point could not be found. Invalid dimensions, compositions, temperatures,
pressures, and component parameters raise `ArgumentError`.