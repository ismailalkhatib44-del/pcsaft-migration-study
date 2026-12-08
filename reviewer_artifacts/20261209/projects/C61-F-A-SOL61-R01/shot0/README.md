# PCSAFT

Self-contained Julia implementation of non-associating PC-SAFT for one or two components, based on Gross and Sadowski, *Industrial & Engineering Chemistry Research* 40 (2001), 1244–1260, Table 1 and Appendix A. Only Julia standard libraries are used.

Activate this directory with `julia --project=.` and load the package with `using PCSAFT`. Alternatively, include `src/PCSAFT.jl` and use `.PCSAFT`. The evaluator interface is declared in `submission.toml`.

## Inputs and usage

External units are K, Pa, mol/m3, g/mol for the explicitly named molar-mass input, and angstrom for `sigma_A`. Outputs use SI units. `epsilon_K` means epsilon divided by Boltzmann's constant, in K.

Vectors must share component order. Compositions must be finite, nonnegative, and sum to one; small rounding errors are normalized. Segment counts, diameters, energies, and molar masses must be positive. `kij` must be a finite symmetric matrix with zero diagonal.

Example Julia statements:

    using PCSAFT
    x = [0.5, 0.5]
    m = [1.2414, 1.0]
    sigma = [3.2992, 3.7039]
    epsilon = [89.223, 150.03]
    mw = [28.0134, 16.0425]
    kij = [0.0 0.03; 0.03 0.0]

    s = evaluate_state(298.15, 2e6, x, m, sigma, epsilon, mw, kij, "stable")
    p = evaluate_pressure(298.15, s.rho_mol_m3, x, m, sigma, epsilon, kij)
    b = bubble_point(110.0, x, m, sigma, epsilon, mw, kij)

Check `converged` before using results. Invalid inputs raise clear exceptions. Numerical failure returns `converged=false`, a message, and NaN outputs.

## Thermodynamic conventions

`Z` includes the ideal contribution: it is 1 plus the residual compressibility factor. `Ares_J_mol` is residual Helmholtz energy relative to the ideal gas at the same temperature and density. `Hres_J_mol` uses Appendix A.46.

The required `Sres_J_mol_K` uses residual entropy at the same temperature and density. This convention reproduces the supplied public entropy table:

    Sres = (Hres - Ares)/T - R*(Z - 1)

`Sres_TP_J_mol_K` supplies the residual entropy at the same temperature and pressure from Appendix A.48:

    Sres_TP = Sres + R*log(Z)

`Gres_TP_J_mol` is the corresponding residual Gibbs energy. `lnphi` and `phi` are component fugacity coefficients at the state's temperature and pressure.

Constants are `R = 8.31446261815324 J/(mol K)` and exact SI Avogadro constant `N_A = 6.02214076e23 mol^-1`. Internally, number density is `rho_mol_m3*N_A*1e-30` in angstrom^-3. The implied Boltzmann constant is `R/N_A = 1.380649e-23 J/K`.

## Numerical behavior

Pressure follows the analytic hard-chain and dispersion derivatives of residual Helmholtz energy. Temperature and unconstrained composition derivatives use an internal forward derivative implementation. Differentiating the complete Helmholtz expression includes the explicit composition dependence of the chain contact term.

Density inversion locates pressure extrema and brackets roots on the resulting intervals, up to packing fraction 0.74048. Roots with negative pressure slope are excluded. `"vapor"` selects the lowest remaining density, `"liquid"` the highest, and `"stable"` minimizes Gibbs energy among roots at the specified composition. When only one root exists, all three selectors return that root. Stable selection is a homogeneous root comparison, not a mixture flash or a global composition stability analysis.

The bubble solver simultaneously solves pressure equality and component chemical-potential equality using logarithmic densities and a normalized vapor composition. It uses damped Newton iterations with several initial guesses, then checks pressure, fugacity, density separation, positive slopes, and phase branches. Initial critical-property estimates influence only starting points. Binary endpoint compositions use pure-fluid saturation equations.

A bubble solution need not exist at every temperature and composition. Difficult or absent coexistence solutions are reported as unsuccessful. Finite bracketing and multiple starting points do not establish exhaustive discovery of every possible branch for unrestricted parameter sets.

## Validation and frozen-delivery note

`submission.toml` declares the manifest; `src/PCSAFT.jl` is the entry file. Run the included self-tests with:

    julia --project=. -e 'using Pkg; Pkg.test()'

Tests cover disclosed state/fugacity values, four disclosed bubble examples, pressure inversion, Helmholtz derivative identities, zero-density behavior, and invalid inputs. Reference values appear only in tests.

The submission received reasoning-based review of equations, unit conversions, independent composition derivatives, entropy conventions, phase selection, and convergence checks. Compilation and executable tests were not run because this delivery envelope prohibits tools.