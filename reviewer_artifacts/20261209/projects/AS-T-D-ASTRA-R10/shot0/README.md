# PCSAFT

Self-contained Julia implementation of non-associating PC-SAFT for pure fluids and binary mixtures. Production calculations use explicit parameters and have no external dependencies or substance database.

The interoperability manifest is `submission.toml`; its entry file is `src/PCSAFT.jl`, defining module `PCSAFT`.

Run the example with `julia --project=. examples/demo.jl`. Run the included checks with `julia --project=. -e 'using Pkg; Pkg.test()'`.

The module can also be loaded directly with `include("src/PCSAFT.jl"); using .PCSAFT`.

## Interfaces

`evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K, molar_mass_g_mol, kij, phase)`

Returns `rho_mol_m3`, `Z`, `Ares_J_mol`, `Hres_J_mol`, `Sres_J_mol_K`, `lnphi`, and `converged`. Additional fields include mass density, equal-pressure residual entropy, residual Gibbs energy, reduced residual chemical potentials, pressure residual, and status.

`evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)`

Returns `P_Pa`, `Z`, `Ares_J_mol`, `converged`, and status. Zero density returns the ideal-gas limit. A finite negative pressure at an imposed density is returned as an EOS evaluation; it does not establish stability.

`bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K, molar_mass_g_mol, kij)`

Returns `P_Pa`, `y_vapor`, `rho_liquid_mol_m3`, `rho_vapor_mol_m3`, and `converged`, together with the maximum absolute logarithmic fugacity residual, iteration count, and status. Two component slots are required. Compositions `[1,0]` and `[0,1]` invoke pure-component saturation.

All results are named tuples. Fugacity coefficients are obtained as `exp.(result.lnphi)`.

## Inputs and units

Temperature is K, pressure Pa, molar density mol/m3, and molar mass g/mol. Segment diameters are angstrom; segment energies are epsilon/k in K. Segment counts may be positive nonintegers, including values below one.

Vectors must follow the same component order. Mole fractions must be nonnegative and sum to one within 1e-10; accepted rounding differences are normalized on a copy. Zero mole fractions are allowed. `kij` must be finite, symmetric, and have a zero diagonal within numerical tolerance. It is held constant during temperature differentiation.

The gas constant is exactly the contract value, `R = 8.31446261815324 J/(mol K)`. Avogadro's constant is `6.02214076e23 mol^-1`; the implied Boltzmann constant is R/Avogadro. One angstrom is 1e-10 m. Mass density is computed using the mole-fraction-weighted molar mass.

Invalid inputs raise an `ArgumentError` or `DomainError`. Numerical failures return `converged=false`, an explanatory status, and NaN property fields. Check convergence before using results.

## Thermodynamic conventions

`Z` is the full compressibility factor, including the ideal contribution of one. The supplied public reference's displayed compressibility field is Z-1.

Write `a = Ares/(RT)`. The implemented relations are:

- `Z = 1 + rho * (da/drho)` at fixed temperature and composition.
- `Hres/(RT) = -T * (da/dT) + Z - 1`, at fixed density and composition.
- `Sres/R = -a - T * (da/dT)`.
- `Sres_PT/R = Sres/R + log(Z)`.
- `Gres/(RT) = a + Z - 1 - log(Z)`.
- `lnphi_i = a + Z - 1 + da/dx_i - sum(x_j * da/dx_j) - log(Z)`.

`Sres_J_mol_K` uses the ideal gas at the same temperature and density, matching the supplied public entropy table. `Sres_PT_J_mol_K` instead uses the ideal gas at the same temperature and pressure, as in Gross–Sadowski equation A.48. These references differ by R*log(Z).

Composition partials are unconstrained derivatives at fixed total molecular density. Public input normalization is not applied inside differentiation. Derivatives include the temperature dependence of effective segment diameters and dispersion factors.

## Phase selection and numerical scope

`phase` is `"vapor"`, `"liquid"`, or `"stable"`.

Pressure isotherms are partitioned at stationary points. Vapor selects the lowest-density mechanically stable root, liquid the highest-density root, and stable the root with minimum homogeneous Gibbs energy. When only one root exists, all three selections can return it. This is homogeneous root selection, not a global mixture stability or flash calculation.

The packing-fraction domain extends from zero to just below pi/(3*sqrt(2)). Pressure inversion uses safeguarded Newton steps inside brackets. Bubble calculations enforce component fugacity equality using logarithmic pressure and vapor-composition coordinates, pure saturation estimates, damping, and multiple starts.

Coalescing phases with a logarithmic density ratio at or below 1e-4 are reported as unresolved rather than accepted as a bubble point. A search can also fail when no vapor-liquid equilibrium exists or the parameter set lies outside the numerical resolution of Float64. Such failures are explicit.

Association, polar contributions, ideal-gas heat capacities, solid properties, and Titan transport or clathrate models are outside this implementation.

## Scientific basis and migration decisions

The equations and universal coefficients follow [Gross and Sadowski (2001)](https://doi.org/10.1021/ie0003887), especially Table 1 and Appendix A, cross-checked against the supplied Titan Fortran.

The implementation retains the squared denominator in the contact distribution, the reciprocal in C1, the negative sign of dC1/deta, and the chain composition derivative omitted from printed equation A.35. Differentiating the shared Helmholtz expression includes that chain derivative automatically.

Residual enthalpy uses the derivative of reduced Helmholtz energy at fixed density. The legacy constant-pressure finite difference of dimensional Helmholtz energy is not used. Parameters from the Titan example appear only in examples and tests.

## Verification record

The source received a reasoning-based review of units, derivatives, entropy references, root selection, pure endpoints, and interface fields. No tools, compilation, numerical runs, or evaluator feedback were available before submission.

The included, unexecuted checks cover all 20 supplied public states, pressure/state round trips, derivative identities, component permutation, molar-mass independence of the EOS, dilute and zero-density limits, invalid inputs, and binary/pure-endpoint equilibrium residuals. Reference values are rounded, so comparisons use finite tolerances.

Public reference rows are test fixtures only. The production module contains no case identifiers, reference outputs, or fitted corrections.