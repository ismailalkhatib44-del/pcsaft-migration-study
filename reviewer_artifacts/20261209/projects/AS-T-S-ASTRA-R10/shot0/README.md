# TitanPCSAFT

A self-contained Julia implementation of non-associating PC-SAFT for one- and two-component systems. All component and interaction parameters are explicit. Runtime calculations use Julia Base only.

Run the example with `julia --project=. examples/demo.jl`. Run the supplied tests with `julia --project=. -e 'using Pkg; Pkg.test()'`.

The interoperability manifest is `submission.toml`; the entry file is `src/TitanPCSAFT.jl`, defining module `TitanPCSAFT`. The runner can include that file directly without package installation.

## Interfaces

Load with `using TitanPCSAFT`, then call:

    evaluate_state(T, P, x, m, sigma_A, epsilon_K, molar_mass_g_mol, kij, phase)
    evaluate_pressure(T, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)
    bubble_point(T, x_liquid, m, sigma_A, epsilon_K, molar_mass_g_mol, kij)

Each returns a named tuple. Check `converged` before using its values. Failed solves return NaNs and an explanatory `message`; invalid inputs raise an exception.

Temperature is K, pressure Pa, molar density mol/m³, energy J/mol, and entropy J/(mol K). The explicitly named component inputs use sigma in angstrom, epsilon/k in K, and molar mass in g/mol. State results additionally provide mass density in kg/m³. Fugacity coefficients are returned as their natural logarithms, `lnphi`; component fugacity is `x[i] * P * exp(lnphi[i])`.

Compositions must be nonnegative and sum to one within 1e-10. Accepted rounding discrepancies are normalized. Segment numbers, diameters, energies, and molar masses must be positive and finite. Fractional segment numbers below one are supported. Interaction matrices must be finite, symmetric, and have zero diagonals within 1e-12. Parameters and compositions are copied rather than mutated.

## Thermodynamic conventions

`Z` is the full compressibility factor, including one. The supplied public reference's displayed compressibility field instead contains Z−1.

Let `a = Ares/(RT)` and let `a_T` denote its derivative at fixed molar density and composition. Outputs use:

- `Ares_J_mol = RT a`.
- `Hres_J_mol = RT [-T a_T + Z - 1]`.
- `Sres_J_mol_K = -R [a + T a_T]`, relative to the ideal gas at the same temperature and density.
- `Sres_PT_J_mol_K = Sres_J_mol_K + R ln(Z)`, relative to the ideal gas at the same temperature and pressure.
- `Gres_J_mol = RT [a + Z - 1 - ln(Z)]`, relative to the ideal gas at the same temperature and pressure.

The required entropy field follows the density-referenced convention evidenced by the supplied public rows: `Hres = Ares + T*Sres + RT*(Z-1)`. The additional pressure-referenced entropy follows Gross and Sadowski equation A.48 and satisfies `Gres = Hres - T*Sres_PT`. These two entropy references must not be interchanged.

Constants are `R = 8.31446261815324 J/(mol K)`, `N_A = 6.02214076e23 mol⁻¹`, and `k_B = R/N_A`. One angstrom equals 1e-10 m. Internal molecular number density is in angstrom⁻³.

## Equations and numerical methods

The shared Helmholtz kernel implements Gross and Sadowski (2001), Table 1 and Appendix A, with Lorentz–Berthelot mixing and constant supplied kij. Pressure uses analytic density derivatives. Temperature and unconstrained composition derivatives use complex-step differentiation of the same analytic Helmholtz expression, retaining the temperature dependence of effective segment diameters.

The hard-sphere energy is rearranged to avoid divisions by density. `log1p` preserves the dilute limit, including an exact zero-density evaluation. The pair contact expression uses the squared middle denominator in A.7. Differentiating the complete chain energy includes the explicit chain-composition term missing from printed A.35 and identified in the supplied Fortran comments. The reciprocal definition of C1 and the negative sign of its derivative are retained.

Density solves bracket mechanically stable intervals separated by spinodals. A combined logarithmic and linear density search, supplemented by derivative-extremum refinement, locates these intervals. Safeguarded Newton iterations then solve pressure. Packing fractions at or above the close-packing bound are excluded.

`"vapor"` selects the lowest mechanically stable density; `"liquid"` selects the highest. If only one root exists, both select it. `"stable"` selects the minimum molar Gibbs energy among homogeneous roots at the specified composition. This is homogeneous root selection, not a global mixture stability test or a two-phase flash.

Bubble calculations solve both log-fugacity equalities in log pressure and vapor logit composition, using independent liquid and vapor density roots. EOS-derived limiting liquid fugacities and pure-fluid saturation calculations initialize a damped Newton method with multistarts. Pure binary endpoints use a saturation calculation directly. Equal-density trivial solutions are rejected.

The solvers are finite numerical searches. Very near critical points, extreme parameter sets, or states without resolved coexistence can return nonconvergence. Bubble success establishes distinct mechanically stable phases and fugacity equality; it does not certify global stability against additional liquid phases. Typical pressure-root tolerance is 2e-11 relative, with an absolute allowance up to 1e-5 Pa for dense-fluid cancellation. Bubble log-fugacity residuals must be below 2e-8.

Fixed-density evaluation reports the homogeneous EOS even in mechanically unstable or negative-pressure regions. It does not compute fugacity there.

## Migration scope and verification

The active hard-chain and dispersion behavior of Daniel Cordier's Titan Fortran implementation is retained through a unified kernel. Filesystem databases, saved initialization state, console formatting, STOP statements, and duplicated density/packing-fraction kernels are replaced by explicit inputs, local state, and structured results. Association was unfinished and disabled in the supplied source; association, polar terms, solid heat-capacity tables, empirical ideal-gas heat-capacity fits, transport models, and crustal integration are outside this project's contract.

The caloric calculation differentiates reduced Helmholtz energy at fixed density, correcting the supplied PT routine's constant-pressure differentiation of dimensional Helmholtz energy. Mixture mass density uses the composition-weighted molar mass.

Reasoning-based self-review covered coefficient transcription, units, dilute limits, chain and dispersion derivatives, unconstrained composition derivatives, entropy references, root selection, and rejection of trivial bubble solutions. No compiler or tests were run during the frozen tool-free attempt.

`test/runtests.jl` contains all 20 supplied public rows, pressure round trips, independent finite-difference thermodynamic identities, extensive-energy chemical-potential checks, component permutation and pure-endpoint checks, invalid-input checks, the Titan liquid/vapor example, and bubble fugacity closure. Public comparisons allow for rounded reference values. Reference rows appear only in tests; production calculations do not recognize or interpolate reference cases.

Scientific sources supplied with the task:

- Gross, J.; Sadowski, G. (2001), “Perturbed-Chain SAFT: An Equation of State Based on a Perturbation Theory for Chain Molecules,” Industrial & Engineering Chemistry Research 40, 1244–1260, DOI 10.1021/ie0003887.
- Cordier et al. (2021), “Vertical compositional variations of liquid hydrocarbons in Titan's alkanofers,” including the supplied Titan parameters and discussion of thermodynamic derivatives.
- Daniel Cordier's supplied PC-SAFT Titan Fortran 2008 source and documentation.

No external thermodynamic implementation, downloaded data, or foreign-language executable is required.