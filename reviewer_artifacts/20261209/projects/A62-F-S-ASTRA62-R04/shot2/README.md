# ChainEOS

ChainEOS implements non-associating PC-SAFT for pure fluids and binary mixtures using the equations and universal constants of Gross and Sadowski (2001), Table 1 and Appendix A.

The discovery manifest is `submission.toml`. The complete implementation is in `src/ChainEOS.jl` and requires only Julia Base.

## Loading and usage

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

The standalone entry file can also be loaded directly.

    include("src/ChainEOS.jl")
    using .ChainEOS

For a pure fluid, supply one-element vectors and a one-by-one interaction matrix.

    methane = evaluate_state(298.15, 1e6, [1.0], [1.0],
                             [3.7039], [150.030], [16.0425],
                             zeros(1,1), "stable")

## Units and inputs

- Temperature is in K and pressure in Pa.
- Molar density is in mol/m³ and mass density in kg/m³.
- Segment diameter is in angstrom.
- Segment energy divided by Boltzmann's constant is in K.
- Input molar mass is in g/mol.
- Energies are in J/mol and entropies in J/(mol K).
- The gas constant is 8.31446261815324 J/(mol K).
- Avogadro's constant is 6.02214076e23 mol⁻¹.
- One cubic angstrom equals 1e-30 m³.

All component vectors share the same component order. Mole fractions must lie in [0,1] and sum to one within 1e-8. Accepted rounding errors are normalized.

The interaction matrix must be symmetric with a zero diagonal. Julia matrices and rectangular collections of numeric rows are supported.

## Outputs and thermodynamic conventions

All three entry points return named tuples with a `converged` field.

`evaluate_pressure` returns pressure, total compressibility factor and residual molar Helmholtz energy. It includes the zero-density limit.

`evaluate_state` returns `rho_mol_m3`, `Z`, `Ares_J_mol`, `Hres_J_mol`, `Sres_J_mol_K` and `lnphi` in the contract conventions.

The additional density fields `molar_density_mol_m3`, `rho_kg_m3` and `mass_density_kg_m3` provide explicit molar and mass-density names.

`Z` includes the ideal-gas contribution. `lnphi` contains natural logarithms of component fugacity coefficients in input order. `phi` is also supplied when its entries are representable as positive finite floating-point numbers.

The residual Helmholtz energy uses the ideal-gas reference at the same temperature and density. The supplied public entropy values follow the corresponding equal-density convention.

    Sres = (Hres - Ares)/T - R*(Z-1)

The additional `Sres_TP_J_mol_K` field gives the equal-pressure entropy departure from Appendix A.48.

    Sres_TP = Sres + R*log(Z)

`Gres_J_mol` gives the equal-pressure Gibbs energy departure from Appendix A.50.

`bubble_point` returns `P_Pa`, `y_vapor`, `rho_liquid_mol_m3`, `rho_vapor_mol_m3` and `converged`.

## Numerical method

The implementation factors density out of the hard-sphere moments and evaluates the dispersion polynomials by Horner recurrence. Pressure follows the analytic density derivative of the reduced residual Helmholtz energy.

A private real first-order differentiation type propagates derivatives through the same equations for the pressure slope, temperature derivative and binary composition derivative. The latter follows a composition change proportional to `(1,-1)` at fixed temperature and molar density.

Density inversion identifies increasing pressure branches in packing fraction and applies safeguarded Newton iterations. The physical packing limit is π/(3√2).

The `"vapor"` selector chooses the lowest mechanically admissible density and `"liquid"` chooses the highest. When only one root is available both selectors return it. The `"stable"` selector minimizes Gibbs energy among mechanically stable homogeneous roots at the specified composition. It does not perform a mixture flash.

The binary bubble solver enforces pressure and chemical-potential equality using logarithmic density and composition variables. It checks phase separation, local stability and agreement with the outer density branches. Pure composition endpoints are supported.

Invalid inputs raise exceptions. Fixed-density calculations can return negative homogeneous pressures within the physical packing range. Failed density inversion raises a descriptive error. Failure to establish distinct equilibrium phases returns `converged=false` and NaN bubble properties.

## Repair and verification

The disclosed report contained missing values for all public comparisons without exception traces. The underlying evaluator failure could not be established from that report alone.

This revision replaces complex-step differentiation with real directional differentiation, supplies both fugacity representations for ordinary states, explicitly constructs the component parameter type and accepts string and symbol phase selectors. It also corrects the composition-dependent common chemical-potential term in the initial bubble vapor-density estimate.

Run the self-tests with `julia --project=. test/runtests.jl`.

The tests cover standalone module loading, differentiation, all 20 supplied public states with their disclosed tolerances, pressure inversion, thermodynamic identities, pure-component limits, component permutation, bubble equilibrium and invalid inputs.

Static review covered the manifest, entry-point signatures, universal coefficients, dimensional conversions, derivative propagation, entropy reference and equilibrium equations. Compilation and numerical execution were unavailable during this repair. The included self-tests remain unexecuted.