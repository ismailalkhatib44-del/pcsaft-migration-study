# TitanPCSAFT

A self-contained Julia implementation of non-associating PC-SAFT for pure fluids and binary mixtures. Inputs are explicit component parameters. Julia 1.9 or later is required; only the standard libraries LinearAlgebra and Test are used.

The interoperability manifest is `submission.toml`; its entry file is `src/TitanPCSAFT.jl`, defining module `TitanPCSAFT`.

Run the example from the project directory with:

    julia --project=. examples/titan_binary.jl

Run the supplied tests with:

    julia --project=. -e 'using Pkg; Pkg.test()'

Load the package using `using TitanPCSAFT`, or load the manifest entry directly using `include("src/TitanPCSAFT.jl"); using .TitanPCSAFT`.

## Interface

All component vectors use the same order. Compositions must be nonnegative and sum to one within 1e-8; accepted rounding discrepancies are normalized. Zero mole fractions are supported. Segment numbers, diameters, energies, and molar masses must be positive. Interaction matrices must be finite, symmetric, and have zero diagonals.

- `evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K, molar_mass_g_mol, kij, phase)`
- `evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)`
- `bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K, molar_mass_g_mol, kij)`

Each returns a named tuple with the contracted fields and `converged`. Invalid inputs raise descriptive errors. Iterative failures return `converged=false` and a message; failed state or bubble outputs contain NaNs.

For example, a methane state is:

    s = evaluate_state(298.15, 1e6, [1.0], [1.0], [3.7039],
                       [150.03], [16.0425], zeros(1, 1), "stable")
    s.converged || error(s.message)
    println(s.rho_mol_m3, " mol/m3")
    println(s.lnphi)

Pressure is Pa, temperature K, molar density mol/m3, mass density kg/m3, energies J/mol, and entropy J/(mol K). The explicitly named parameter inputs use sigma in angstrom and molar mass in g/mol, as required by the contract. `epsilon_K` means epsilon/kB in kelvin. `Z` is total compressibility, including the ideal contribution 1. Fugacity is `x[i] * P_Pa * exp(lnphi[i])`.

The gas constant is exactly the contract value, `R = 8.31446261815324 J/(mol K)`. Avogadro's constant is `6.02214076e23 mol^-1`; 1 angstrom is `1e-10 m`. These imply `kB = R/N_A`.

## Residual-property conventions

Let `a = Ares/(RT)` and let `a_T` be its temperature derivative at fixed molar density, composition, and kij.

- `Ares_J_mol = RT*a`.
- `Hres_J_mol = RT*(-T*a_T + Z - 1)`.
- `Sres_J_mol_K = -R*(a + T*a_T)`, the entropy departure from ideal gas at the same temperature and density.
- `Sres_TP_J_mol_K = Sres_J_mol_K + R*log(Z)`, the entropy departure from ideal gas at the same temperature and pressure.

The contracted entropy field follows the supplied public reference table. Its values satisfy the fixed-density convention; using the additional fixed-pressure entropy gives Gross and Sadowski Eq. A.48. Keeping both fields avoids silently conflating these reference states.

## Numerical and scientific implementation

The Helmholtz energy comprises the hard-chain and dispersion terms in Gross and Sadowski (2001), Appendix A, with their Table 1 coefficients. Unlike segment diameters use the arithmetic mean; unlike energies use `sqrt(epsilon_i*epsilon_j)*(1-kij_ij)`. Every evaluation uses the supplied parameter values.

Pressure is evaluated analytically from the Helmholtz density derivative. Moment ratios and `log1p` remove removable zero-density singularities. Temperature and unconstrained composition derivatives use complex-step differentiation of the same Helmholtz expression. Composition differentiation holds total molecular density fixed and includes the direct chain-composition term missing from the printed Eq. A.35.

At specified pressure, spinodal searches partition the isotherm into monotone intervals. Safeguarded Newton iteration then finds mechanically stable density roots. `"vapor"` chooses the lowest density, `"liquid"` the highest, and `"stable"` the lowest Gibbs energy among homogeneous roots at the supplied composition. A unique root is returned for all three selections. This selection is not a full mixture stability analysis or flash calculation.

Bubble calculations solve equality of pressure and both component chemical potentials, using logarithmic densities and a logistic vapor composition. Pure saturation calculations provide starting estimates when available; other seeds are dimensional estimates only. Final checks require distinct densities, positive pressure, mechanical stability, the appropriate density branches, and equal fugacities. Pure binary endpoints use pure-fluid saturation.

The search is restricted to packing fractions below `pi/(3*sqrt(2))`. Finite spinodal sampling and multistart coexistence iteration are numerical searches, not proofs that all possible roots exist or have been found. Very near criticality, exceptionally narrow phase branches, and extreme parameter sets may return failure. No association, polar contribution, ideal-gas heat-capacity model, or solid-phase model is included.

## Migration and review

The scientific basis is the supplied Gross and Sadowski paper, DOI `10.1021/ie0003887`, and Daniel Cordier's supplied Titan Fortran implementation and examples. Titan example parameters follow the supplied database slice and Cordier et al. (2021) material, including N2–CH4 kij = 0.03.

The migration replaces duplicated EOS routines, mutable saved state, database-dependent inputs, and process termination with a shared parameterized kernel and explicit results. It retains the inverse in C1, the negative derivative of C1, the squared contact-function denominator, and the complete hard-chain composition derivative. Enthalpy differentiation is performed at fixed density on reduced Helmholtz energy, correcting the legacy optional enthalpy path.

Reasoning-based self-review covered coefficient orientation, SI conversions, the ideal-gas limit, pressure/Helmholtz consistency, chemical-potential projection, caloric reference states, and rejection of trivial bubble solutions. No compiler or tests were run in the tool-free submission environment.

`test/runtests.jl` provides all 20 supplied public state comparisons, independent finite-difference thermodynamic identities, phase-branch and component-permutation checks, a Titan binary bubble fugacity check, and invalid-input tests. Public reference values appear only in tests and are not used by the EOS.