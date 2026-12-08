# PCSAFT.jl

Self-contained non-associating PC-SAFT for pure fluids and binary mixtures. The implementation follows Gross and Sadowski, Industrial & Engineering Chemistry Research 40 (2001), 1244–1260, DOI 10.1021/ie0003887, particularly Table 1 and Appendix A.

The evaluator manifest is `submission.toml`. The entry file is `src/PCSAFT.jl` and the module is `PCSAFT`. Julia 1.6 or later is required. The computational implementation uses Julia Base alone.

## Usage

Start Julia in the project directory with `julia --project=.` and enter the following.

    using PCSAFT

    x = [0.5, 0.5]
    m = [1.2414, 1.0000]
    sigma = [3.2992, 3.7039]
    epsilon = [89.223, 150.030]
    mass = [28.0134, 16.0425]
    kij = [0.0 0.030; 0.030 0.0]

    state = evaluate_state(298.15, 8e6, x, m, sigma, epsilon,
                           mass, kij, "stable")
    pressure = evaluate_pressure(298.15, state.rho_mol_m3, x,
                                 m, sigma, epsilon, kij)
    phi = exp.(state.lnphi)

A pure fluid uses one-element vectors and a one-by-one interaction matrix.

    methane = evaluate_state(298.15, 1e6, [1.0], [1.0],
                             [3.7039], [150.030], [16.0425],
                             zeros(1, 1), "stable")

For a propane and n-hexane bubble point use the following example.

    bubble = bubble_point(325.0, [0.4, 0.6], [2.0020, 3.0576],
                          [3.6184, 3.7983], [208.110, 236.770],
                          [44.0956, 86.1754], zeros(2, 2))
    if bubble.converged
        @show bubble.P_Pa bubble.y_vapor
    end

## Units and conventions

- Temperature is in K, pressure in Pa, molar density in mol/m³ and mass density in kg/m³.
- The segment count `m` is dimensionless, `sigma` is in angstrom and `epsilon` is the energy divided by Boltzmann's constant in K. Input molar masses are in g/mol.
- Compositions are mole fractions in component order. The interaction matrix must be symmetric with zero diagonal.
- The gas constant is 8.31446261815324 J/(mol K). Avogadro's constant is 6.02214076 × 10²³ mol⁻¹. One cubic angstrom is 10⁻³⁰ m³.
- `Z` is the full compressibility factor. `lnphi` contains natural logarithms of fugacity coefficients.
- Residual Helmholtz energy and enthalpy are in J/mol. Entropies are in J/(mol K).
- `Sres_J_mol_K` uses the equal-temperature, equal-volume ideal-gas reference inferred from the supplied public values. It satisfies `Hres = Ares + T*Sres + RT*(Z-1)`. The additional `Sres_TP_J_mol_K` uses the equal-temperature, equal-pressure reference of Appendix A.48 and includes `R*log(Z)`.

## Numerical methods and limits

The Helmholtz kernel uses the hard-chain reference and two dispersion terms with the published combining rules. The pressure derivative is analytic. Temperature and composition derivatives use complex-step differentiation at fixed molar density, including the temperature dependence of the effective diameters.

Density inversion separates increasing pressure branches using stationary points of the isotherm. `"vapor"` selects the lowest available mechanically stable density and `"liquid"` selects the highest. Both return the same root when only one exists. `"stable"` minimizes the residual Gibbs energy among those homogeneous roots at the specified composition. This selection does not perform a mixture flash.

Fixed-density pressure can be evaluated on mechanically unstable portions of an isotherm, including negative calculated pressures. The maximum packing fraction is π/(3√2).

The bubble solver uses a damped Newton iteration in two logarithmic densities and a vapor composition variable. It checks pressure, component fugacities, branch ordering and local stability. Multiple starting estimates are derived from the EOS. A failed search returns `converged=false` with NaN numerical fields. Nearly coincident phases with a relative density separation below 0.0001 are excluded to avoid accepting the trivial identical-phase solution. Difficult critical-region or multiple-equilibrium searches may fail. Invalid inputs and unsuccessful homogeneous density inversions raise descriptive errors.

## Self-checks

Run `julia --project=. test/runtests.jl` from the project root.

The test file covers the 20 supplied public states, pressure round trips, component reversal, independent finite-difference derivative checks, thermodynamic identities, bubble fugacity equality and invalid inputs. Reference data appear only in the tests.

The submission was reviewed by reasoning through the equations, unit conversions, entropy convention, phase selection and equilibrium residuals. Compilation and numerical tests were not executed in the tool-free delivery environment.