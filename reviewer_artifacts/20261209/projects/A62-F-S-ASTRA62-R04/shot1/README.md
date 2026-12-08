# ChainEOS

Self-contained Julia implementation of non-associating PC-SAFT for pure fluids and binary mixtures. The equations and universal constants follow Gross and Sadowski (2001), Table 1 and Appendix A.

## Loading and use

The discovery manifest is `submission.toml`. The complete implementation resides in `src/ChainEOS.jl` and requires only Julia Base.

Start Julia with `julia --project=.` in the project directory.

    using ChainEOS

    m = [2.0020, 3.0576]
    sigma = [3.6184, 3.7983]
    epsilon = [208.110, 236.770]
    mass = [44.0956, 86.1754]
    kij = zeros(2, 2)
    x = [0.4, 0.6]

    s = evaluate_state(548.15, 8e6, x, m, sigma, epsilon,
                       mass, kij, "stable")

    p = evaluate_pressure(548.15, s.rho_mol_m3, x,
                          m, sigma, epsilon, kij)

    b = bubble_point(320.0, x, m, sigma, epsilon, mass, kij)

The entry file can also be loaded directly.

    include("src/ChainEOS.jl")
    using .ChainEOS

For a pure fluid, supply one-element vectors and a one-by-one zero interaction matrix.

    methane = evaluate_state(298.15, 1e6, [1.0], [1.0],
                             [3.7039], [150.030], [16.0425],
                             zeros(1,1), "stable")

## Units and conventions

- Temperature is in K, pressure in Pa, molar density in mol/m³ and mass density in kg/m³.
- Segment diameters are in angstrom, segment energies are epsilon divided by Boltzmann's constant in K, and input molar masses are in g/mol.
- Energies are in J/mol and entropies in J/(mol K).
- `Z` includes the ideal-gas contribution. `lnphi` contains natural logarithms of component fugacity coefficients in input order.
- The gas constant is 8.31446261815324 J/(mol K). Avogadro's constant is 6.02214076e23 mol⁻¹. One cubic angstrom equals 1e-30 m³.
- The interaction matrix must be symmetric with zero diagonal. Both Julia matrices and rectangular collections of numeric rows are accepted.
- Mole fractions must lie in [0,1] and sum to one within 1e-8. Accepted rounding errors are normalized.

`Ares_J_mol` is the residual Helmholtz energy at equal temperature and density. The supplied public entropy values follow the equal-temperature, equal-density convention

    Sres = (Hres - Ares)/T - R*(Z-1).

The required `Sres_J_mol_K` field uses this convention. The additional `Sres_TP_J_mol_K` field gives the equal-temperature, equal-pressure departure from Appendix A.48 by adding `R*log(Z)`.

Molar density is available as `rho_mol_m3` and `molar_density_mol_m3`. Mass density is available as `rho_kg_m3` and `mass_density_kg_m3`.

## Numerical method

The implementation factors density out of the hard-sphere moments and evaluates the dispersion polynomials by Horner recurrence. Pressure uses the analytic density derivative of the reduced residual Helmholtz energy. Temperature and composition derivatives use complex-step differentiation at fixed molar density.

Density inversion identifies increasing pressure branches in packing fraction and applies safeguarded Newton iterations. `"vapor"` selects the lowest admissible density and `"liquid"` the highest. Both select the same density when only one root exists. `"stable"` minimizes molar Gibbs energy among mechanically stable homogeneous roots at the specified composition. This selection does not perform a mixture flash.

The binary bubble solver enforces pressure and chemical-potential equality using logarithmic density and composition variables. It checks phase separation, local stability and agreement with the outer density branches. Pure composition endpoints are supported.

Invalid inputs produce exceptions. Fixed-density calculations include the zero-density limit and can return negative homogeneous pressures within the physical packing range. Failed pressure inversion raises an error. The bubble solver returns `converged=false` and NaN properties when it cannot establish distinct equilibrium phases.

## Repair and verification

The disclosed report contained missing results for every public state and provided no exception trace or numerical candidate values. The exact runtime cause therefore remains unconfirmed.

This revision consolidates the implementation into the manifest entry file, separates real and complex logarithm evaluation, makes composition normalization explicit, validates matrix representations and supplies both density naming conventions. The physical equations, universal coefficients and phase-equilibrium formulation are retained.

Run the self-tests with `julia --project=. test/runtests.jl`.

The suite covers entry-point availability, finite outputs, all 20 supplied public states including mass density, pressure round trips, independent finite-difference derivative checks, component ordering, bubble-point fugacity equality and invalid inputs.

Static review covered the manifest, module boundaries, input conversion, SI scaling, Helmholtz derivatives, entropy reference and equilibrium equations. Compilation and numerical execution were unavailable during the bounded repair, so the included tests remain unexecuted.