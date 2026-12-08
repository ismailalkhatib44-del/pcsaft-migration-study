# TitanPCSAFT

Self-contained Julia implementation of non-associating PC-SAFT using explicit component parameters. Requires Julia 1.10 or later and no external packages.

From the project directory, run:

    julia --project=. examples/titan.jl
    julia --project=. test/runtests.jl

Load with `using TitanPCSAFT`, or directly with `include("src/TitanPCSAFT.jl"); using .TitanPCSAFT`.

The interoperability manifest is `submission.toml`; its entry file is `src/TitanPCSAFT.jl`.

## Interfaces and units

- `evaluate_state(T, P, x, m, sigma_A, epsilon_K, mass_g_mol, kij, phase)`
- `evaluate_pressure(T, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)`
- `bubble_point(T, x_liquid, m, sigma_A, epsilon_K, mass_g_mol, kij)`

Temperature is K, pressure Pa, molar density mol/m³, energies J/mol, and entropy J/(mol K). Segment diameters are Å and input molar masses are g/mol, as required by the contract. Returned mass density is kg/m³. `epsilon_K` means ε/kB.

Use normalized, nonnegative mole fractions and a symmetric interaction matrix with zero diagonal. Tiny normalization errors up to 1e-10 are corrected. Component order is preserved. Zero mole fractions are supported. Invalid inputs raise descriptive errors.

Constants are R = 8.31446261815324 J/(mol K), NA = 6.02214076e23 mol⁻¹, and 1 Å = 1e-10 m. Consequently kB = R/NA. Interaction parameters remain constant during temperature differentiation.

## Thermodynamic conventions

`Z` includes the ideal contribution; the supplied EgiChem display instead labels Z−1 as its compressibility factor.

With α = Ares/(RT), all derivatives below hold composition and molar density fixed:

- Ares = RTα.
- Hres = RT[−TαT + Z−1].
- `Sres_J_mol_K` = −R[α + TαT], relative to ideal gas at the same temperature and density.
- `Sres_TP_J_mol_K` = `Sres_J_mol_K` + R ln Z, relative to ideal gas at the same temperature and pressure.
- Gres = RT[α + Z−1 − ln Z].
- `lnphi` contains natural logarithms of component fugacity coefficients.

The required entropy output uses the density-reference convention because it is the convention numerically represented by the supplied public table. The additional pressure-reference output implements Gross and Sadowski Eq. A.48 explicitly.

## Numerical behavior

The implementation evaluates the hard-chain and dispersion Helmholtz energies and analytical compressibility factor from Gross and Sadowski (2001), Appendix A and Table 1. Complex-step differentiation of that same Helmholtz expression supplies temperature and composition derivatives without subtraction cancellation.

Density calculations locate spinodals and bracket mechanically stable roots below the close-packing bound π/(3√2). `"vapor"` selects the lowest-density root; `"liquid"` selects the highest-density root; `"stable"` minimizes homogeneous Gibbs energy among these roots. If only one root exists, all selectors return it. This is homogeneous root selection, not a mixture flash or global composition-stability calculation.

Bubble calculations solve both fugacity-equality equations with logarithmic pressure, a logistic vapor composition, safeguarded Newton steps, and multiple starts. Identical-phase solutions are rejected. Pure endpoints use saturation fugacity equality. Failure returns `converged=false` with a status message and NaN result fields. Failure does not prove absence of equilibrium. Extremely near-critical states and extreme parameter combinations can exceed the numerical search resolution.

Fixed-density pressure accepts zero density and can return negative pressures in nonphysical or unstable regions. It does not perform phase selection.

## Migration and verification

Scientific sources are the supplied Daniel Cordier Titan Fortran implementation, Gross and Sadowski, *Ind. Eng. Chem. Res.* 40 (2001), 1244–1260, DOI 10.1021/ie0003887, and the supplied Cordier et al. (2021) Titan study.

The migration removes database dependencies, saved mutable calculation state, console side effects, and process termination. It retains the full hard-chain composition derivative, including the term omitted in printed Eq. A.35. Enthalpy uses the reduced Helmholtz derivative at fixed density, correcting the legacy pressure-path differentiation. Mass density uses the mole-fraction-weighted molar mass. Unfinished association routines and empirical ideal-gas heat-capacity adjustments are outside this project's non-associating residual-property scope.

The public reference file is used only by tests; the implementation contains no state lookup or component-name dispatch. Tests cover all twenty supplied reference states, pressure inversion, Helmholtz derivative identities, Gibbs–Duhem consistency, component permutation, dilute limits, binary equilibrium, pure saturation endpoints, and invalid inputs.

A reasoning-based review checked equations, units, derivative constraints, entropy references, root selection, and equilibrium acceptance conditions. Compilation and tests were not executed in this tool-free submission.