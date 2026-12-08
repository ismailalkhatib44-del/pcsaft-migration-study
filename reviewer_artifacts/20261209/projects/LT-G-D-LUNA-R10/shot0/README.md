# PCSAFT

This project implements the non-associating Gross–Sadowski perturbed-chain SAFT equation of state using only Julia standard-library functionality.

The public interfaces are:

```julia
using PCSAFT

evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
               molar_mass_g_mol, kij, phase)

evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)

bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
             molar_mass_g_mol, kij)
```

External units are SI: K, Pa, mol/m³, kg/m³, J/mol, and J/(mol K). Segment diameters are supplied in Å, and segment energies are supplied as epsilon/k in K. Compositions are nonnegative and are normalized internally.

The state interface accepts `phase` equal to `"vapor"`, `"liquid"`, or `"stable"`. It returns density, compressibility factor, residual Helmholtz energy, residual enthalpy, residual entropy, fugacity coefficients, and a `converged` flag.

The pressure interface evaluates the EOS at a specified molar density and returns pressure, `Z`, residual Helmholtz energy, and convergence status.

The bubble-point interface is for binary mixtures. It accepts a fixed liquid composition and returns pressure, normalized vapor composition, both phase densities, and convergence status.

The implementation uses the universal dispersion coefficients from Gross and Sadowski (2001), the temperature-dependent collision diameter, hard-chain reference contribution, second-order dispersion contribution, and the Appendix A thermodynamic derivatives. Association and polar terms are intentionally outside scope.