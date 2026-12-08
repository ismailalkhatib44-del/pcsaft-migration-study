# ChainEOS

Self-contained Julia implementation of non-associating PC-SAFT for pure fluids and binary mixtures, based on Gross and Sadowski (2001), Table 1 and Appendix A. All parameters are supplied explicitly. No external packages or thermodynamic databases are needed.

## Loading and use

The discovery manifest is `submission.toml`. The module entry file is `src/ChainEOS.jl`.

Start Julia in the project directory with `julia --project=.` and enter the following commands.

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

For a pure fluid, supply one-element vectors and a `zeros(1,1)` interaction matrix.

    methane = evaluate_state(298.15, 1e6, [1.0], [1.0],
                             [3.7039], [150.030], [16.0425],
                             zeros(1,1), "stable")

## Units and conventions

- Temperature is in K, pressure in Pa, molar density in mol/m³ and mass density in kg/m³.
- Segment diameters are in angstrom, segment energies are epsilon divided by Boltzmann's constant in K, and input molar masses are in g/mol.
- Energies are in J/mol and entropies in J/(mol K). `Z` includes the ideal-gas contribution. `lnphi` contains natural logarithms of fugacity coefficients in input order.
- The gas constant is 8.31446261815324 J/(mol K). Avogadro's constant is 6.02214076e23 mol⁻¹. One cubic angstrom equals 1e-30 m³.
- The interaction matrix must be symmetric with zero diagonal. Mole fractions must sum to one within 1e-8. Small accepted normalization errors are removed.

`Ares_J_mol` is the residual Helmholtz energy at equal temperature and density. The public entropy values obey the equal-temperature, equal-density convention

    Sres = (Hres - Ares)/T - R*(Z-1).

Accordingly, `Sres_J_mol_K` uses this convention. The additional field `Sres_TP_J_mol_K` gives the equal-temperature, equal-pressure departure from Appendix A.48 by adding `R*log(Z)`.

## Numerical method

The implementation factors density out of the hard-sphere moments and evaluates the dispersion polynomials by Horner recurrence. Pressure uses the analytic density derivative. Temperature and composition derivatives use complex-step differentiation of the Helmholtz expression at fixed molar density.

Density inversion locates increasing pressure branches in packing fraction and uses safeguarded Newton iterations. `"vapor"` selects the lowest admissible density and `"liquid"` the highest. Both return the same density when only one root exists. `"stable"` minimizes molar Gibbs energy among the mechanically stable homogeneous roots at the specified composition. This selection does not perform a mixture flash.

The bubble solver simultaneously enforces pressure and chemical-potential equality using logarithmic density and composition variables. It checks for distinct phases, local stability, and agreement with the outer density branches. Pure composition endpoints are supported. Near criticality or outside the vapor-liquid coexistence range, the solver can return `converged=false` with NaN properties.

Invalid inputs produce exceptions. Fixed-density calculations include the zero-density limit and can return negative homogeneous pressures within the physical packing range. Unsuccessful pressure inversion raises an error.

## Verification

Run the self-tests with `julia --project=. test/runtests.jl`.

The suite includes all 20 supplied public homogeneous states, pressure round trips, independent finite-difference checks of Helmholtz derivatives, component-order invariance, bubble-point fugacity equality, and invalid inputs.

A reasoning-based review covered the SI conversion, Table 1 coefficients, hard-chain contact function, dispersion derivative, entropy reference, fugacity composition derivative, and equilibrium Jacobian. Compilation and numerical execution were unavailable during the frozen submission, so the included tests have not been run.