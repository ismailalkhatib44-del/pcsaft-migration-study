# TitanPCSAFT

Self-contained Julia implementation of non-associating PC-SAFT for pure fluids and binary mixtures. Component parameters and interaction matrices are explicit inputs. There are no database, network, executable, or external package requirements. LinearAlgebra and Test are Julia standard libraries.

Load with `julia --project=.` followed by `using TitanPCSAFT`. Alternatively, `include("src/TitanPCSAFT.jl"); using .TitanPCSAFT` loads the entry file directly. Run the example with `julia --project=. examples/demo.jl` and the tests with `julia --project=. test/runtests.jl`.

The runner interface is declared in `submission.toml`; its entry file is `src/TitanPCSAFT.jl`, module `TitanPCSAFT`.

Inputs use kelvin, pascal, and mol/m3. Segment diameter `sigma_A` is in angstrom, segment energy `epsilon_K` is epsilon/kB in kelvin, and `molar_mass_g_mol` is in g/mol as required by the interface. Returned mass densities are kg/m3. Energies are J/mol and entropies are J/(mol K). Constants are R = 8.31446261815324 J/(mol K), Avogadro's constant = 6.02214076e23 mol^-1, and one cubic angstrom = 1e-30 m3. The corresponding Boltzmann constant is R/N_A.

Call signatures:

    evaluate_state(T, P, x, m, sigma_A, epsilon_K, masses, kij, phase)
    evaluate_pressure(T, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)
    bubble_point(T, x_liquid, m, sigma_A, epsilon_K, masses, kij)

`phase` is `"vapor"`, `"liquid"`, or `"stable"`. Vapor selects the lowest mechanically stable density root; liquid selects the highest; stable selects the root with minimum molar Gibbs energy at the supplied composition. When only one root exists, all three selections return that root. This homogeneous-root selection is not a global mixture flash or a test against every possible composition split.

All calls return named tuples with the contract fields and `converged`. State results include `lnphi`; these are natural logarithms of fugacity coefficients. Component fugacity is `x[i] * P * exp(lnphi[i])`. Fixed-density pressure can be negative on a stretched homogeneous branch; this is a valid EOS evaluation, not a claim of phase stability.

Entropy reference conventions require care. `Sres_J_mol_K` is the entropy difference relative to the ideal gas at the same temperature and molar density, matching the supplied public EgiChem values. It equals `-R*(a + T*da/dT)`, where `a = Ares/(R*T)` and the derivative holds density and composition fixed. `Sres_TP_J_mol_K` instead uses the same temperature and pressure, following Gross and Sadowski A.48:

    Sres_TP = Sres_J_mol_K + R*log(Z)
    Gres = Hres - T*Sres_TP

Helmholtz energy uses the same-density ideal-gas reference. Residual enthalpy is `R*T*(-T*da/dT + Z - 1)`.

The implementation follows Gross and Sadowski (2001), Table 1 and Appendix A. It retains the inverse in C1, the squared denominator in the contact radial distribution function, and the explicit chain-composition contribution missing from printed A.35. Composition and temperature derivatives use complex-step differentiation of the Helmholtz expression. Composition derivatives hold total molar density fixed and do not renormalize perturbed mole fractions. Interaction parameters are held constant during temperature differentiation.

Density inversion scans for pressure extrema and solves separately on increasing-pressure intervals using safeguarded Newton iteration. The packing-fraction domain is below pi/(3*sqrt(2)). Extremely narrow critical loops can escape the finite extrema scan. Binary bubble calculations solve equal pressure and both chemical potentials using damped Newton iteration in logarithmic density and composition variables. Pure saturation estimates initialize the calculation; every successful result is checked against the equilibrium equations and the outer stable density branches. Distinct phases with a molar-density ratio above 1.001 are required. Critical and nearly critical states, or unsuccessful searches, return `converged=false` rather than a collapsed solution.

Invalid dimensions, nonfinite values, nonpositive temperature or state pressure, negative composition, and unnormalized composition raise errors. Mole-fraction sums within 1e-10 of one are normalized for roundoff. The interaction matrix must be symmetric with zero diagonal within 1e-12; roundoff within that tolerance is averaged. Segment counts and diameters must be positive; segment energies may be zero. Zero density is supported by the pressure interface. Inputs are copied and no mutable global calculation state is used.

Association, explicit polar contributions, ideal-gas heat capacities, solid-property correlations, and the Titan transport and crust models are outside this project's scope. The legacy program's unfinished association routine and empirical heat-capacity adjustments are not activated.

The tests contain all 20 supplied public reference rows, EOS/Helmholtz and caloric identities, component permutation, dilute limits, validation failures, and an N2/CH4 bubble calculation. Only a reasoning-based self-review was performed in this frozen tool-free attempt; compilation, numerical tests, and reference comparisons have not been executed. The review covered coefficient transcription, units, derivative constraints, entropy references, root selection, equilibrium residuals, and failure reporting.