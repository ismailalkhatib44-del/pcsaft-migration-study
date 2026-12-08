# PCSAFT

A self-contained Julia implementation of non-associating PC-SAFT for one or two components, using explicit component parameters. The scientific kernel follows Gross and Sadowski, Industrial & Engineering Chemistry Research 40 (2001), 1244–1260, Table 1 and Appendix A.

Only Julia standard libraries are used. The source contains no compound database, external thermodynamic implementation, or public-case recognition.

## Loading and interfaces

From the project root, start Julia with:

    julia --project=.

Then load the package and evaluate a state:

    using PCSAFT
    result = evaluate_state(
        298.15, 2.0e6,
        [0.5, 0.5],
        [1.2414, 1.0],
        [3.2992, 3.7039],
        [89.223, 150.03],
        [28.0134, 16.0425],
        [0.0 0.03; 0.03 0.0],
        "stable"
    )
    result.converged
    result.rho_mol_m3
    result.lnphi

The required positional interfaces are:

    evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                   molar_mass_g_mol, kij, phase)

    evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)

    bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                 molar_mass_g_mol, kij)

For example, a binary bubble calculation is:

    bubble = bubble_point(
        330.0, [0.5, 0.5],
        [2.0020, 3.0576],
        [3.6184, 3.7983],
        [208.11, 236.77],
        [44.0956, 86.1754],
        zeros(2, 2)
    )

For pure fluids, provide vectors of length one and a 1 by 1 zero interaction matrix.

## Inputs and outputs

External quantities use K, Pa, mol/m3, kg/m3, J/mol, and J/(mol K). Segment diameters are supplied in angstrom. Segment energies are epsilon/k in K, and input molar masses are in g/mol. Returned mass density converts those masses to kg/mol.

Component vectors must have matching lengths of one or two. Compositions must be finite, nonnegative, and sum to one within 1e-8. Roundoff within that tolerance is normalized internally. Segment numbers and diameters must be positive. Segment energies may be zero for a hard-chain limiting model. Molar masses must be positive. The finite interaction matrix must be symmetric with zero diagonal; no additional bound is imposed on its off-diagonal entries.

State results contain:

- `rho_mol_m3`, `rho_mass_kg_m3`, and total `Z`.
- `Ares_J_mol`, `Hres_J_mol`, and `Sres_J_mol_K`.
- `lnphi`, in input component order.
- `Sres_PT_J_mol_K` and `Gres_J_mol`.
- `converged` and a descriptive `status`.

Fixed-density results contain `P_Pa`, total `Z`, `Ares_J_mol`, `converged`, and `status`. Zero density is supported and returns the ideal-gas limit. At positive fixed density, a negative calculated pressure can be an EOS result; this interface does not perform branch selection.

Bubble results contain `P_Pa`, normalized `y_vapor`, `rho_liquid_mol_m3`, `rho_vapor_mol_m3`, `converged`, and `status`. A pure fluid or an exact binary composition endpoint is handled by pure-component saturation.

Invalid inputs raise `ArgumentError`. Numerical failure returns `converged=false`, explanatory status text, and NaN result fields. Consumers should check `converged` before using results.

## Thermodynamic conventions

Let `a = Ares/(R*T)`. The kernel gives:

    Z = 1 + rho * da/drho
    Ares = R*T*a
    Hres = R*T*(-T*da/dT + Z - 1)
    Sres_VT = -R*(T*da/dT + a)
    Sres_PT = Sres_VT + R*log(Z)
    Gres_PT = R*T*(a + Z - 1 - log(Z))

Temperature derivatives hold molar density and composition fixed.

The frozen public entropy rows follow the fixed-temperature-and-density residual convention. Therefore `Sres_J_mol_K` returns `Sres_VT`. `Sres_PT_J_mol_K` separately returns the fixed-temperature-and-pressure convention of Appendix A.48. Gibbs-based branch selection uses `Gres_PT`.

`Z` is the total compressibility factor. The supplied public reference field displayed as a compressibility factor represents `Z-1`.

Fugacity coefficients use unrestricted composition derivatives of the full residual Helmholtz kernel:

    lnphi[k] = a + Z - 1 + da/dx[k] - sum(x .* da/dx) - log(Z)

These derivatives include the explicit composition dependence of the chain weights. Internal differentiation also includes temperature-dependent segment diameters.

Constants are `R = 8.31446261815324 J/(mol K)` and `N_A = 6.02214076e23 mol^-1`. Molecular number density in angstrom^-3 is molar density times `N_A*1e-30`. A consistent Boltzmann constant would be `R/N_A`; the implementation does not require it separately.

## Phase selection and numerical behavior

Density calculations search packing fraction below `pi/(3*sqrt(2))`. A sampled pressure derivative, supplemented by local-minimum searches, locates spinodals. Bracket-preserving scalar refinement finds pressure roots on the resulting intervals. Accepted roots must satisfy pressure tolerances and have a positive pressure derivative.

`"vapor"` chooses the lowest-density admissible root. `"liquid"` chooses the highest-density admissible root. If only one root exists, either request returns that root. `"stable"` chooses the minimum pressure-based molar Gibbs energy among homogeneous roots at the requested composition. This selection does not perform a mixture flash or a global composition-stability calculation.

Binary bubble calculations solve equal pressure and both component-fugacity equations in logarithmic densities and vapor-composition logit coordinates. Multiple EOS-based initial guesses are attempted. Acceptance requires small equilibrium residuals, distinct densities, positive pressure derivatives, and agreement with the liquid and vapor branch roots. An unsuccessful solve, including an absent saturation equilibrium or an unresolved critical limit, reports failure.

Association and explicit polar terms are outside scope. Ideal-gas heat capacities and absolute caloric properties are not supplied.

## Self-checks and submission record

Run the included checks with:

    julia --project=. -e 'using Pkg; Pkg.test()'

The checks cover all 20 supplied public states, rounded-reference tolerances, ideal-gas and hard-sphere limits, thermodynamic derivative identities, component permutation, density/pressure consistency, invalid inputs, pure saturation, and binary bubble fugacity equality.

The public rows are isolated in `data/public_states.csv` and used only by tests. Their component fixtures appear only in the test file.

Finalization consisted of a reasoning-based consistency review. No compilation, numerical test execution, or evaluator feedback was available during the frozen tool-free attempt; the included checks are unexecuted.

The interoperability manifest is `submission.toml`. Its entry file is `src/PCSAFT.jl`, module `PCSAFT`, with functions `evaluate_state`, `evaluate_pressure`, and `bubble_point`.