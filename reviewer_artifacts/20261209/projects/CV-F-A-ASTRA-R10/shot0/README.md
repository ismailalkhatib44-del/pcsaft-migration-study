# PCSAFT

Self-contained Julia implementation of non-associating PC-SAFT for one or two components. Only the Julia standard library is used.

The interoperability manifest is `submission.toml`; its entry file is `src/PCSAFT.jl`, defining module `PCSAFT`.

## Usage

Start Julia with `julia --project=.` and load `using PCSAFT`.

For a nitrogen/methane mixture:

    x = [0.5, 0.5]
    m = [1.2414, 1.0]
    sigma = [3.2992, 3.7039]
    epsilon = [89.223, 150.03]
    mass = [28.0134, 16.0425]
    kij = [0.0 0.03; 0.03 0.0]

    state = evaluate_state(
        298.15, 8e6, x, m, sigma, epsilon, mass, kij, "stable")

    pressure = evaluate_pressure(
        298.15, state.rho_mol_m3, x, m, sigma, epsilon, kij)

    bubble = bubble_point(
        110.0, x, m, sigma, epsilon, mass, kij)

Always inspect `converged`. Invalid input raises an informative error. An unsuccessful state or bubble search returns `converged=false`, an explanatory message, and NaN property outputs.

Inputs use K, Pa, mol/m³, segment counts, segment diameters in angstrom, epsilon/k in K, and molar masses in g/mol. Outputs use SI units. Compositions must be nonnegative and sum to one within 1e-8; only that rounding discrepancy is normalized. Parameters must be positive. The finite interaction matrix must be symmetric with zero diagonal.

## Thermodynamic conventions

`Z` is the total compressibility factor, including the ideal contribution of one. `Ares_J_mol` is residual molar Helmholtz energy relative to an ideal gas at the same temperature and density.

The supplied public entropy rows use the **same-temperature, same-density** residual entropy. Therefore:

- `Sres_J_mol_K = -R(a + T ∂a/∂T)` follows those public rows.
- `Sres_TP_J_mol_K = Sres_J_mol_K + R log(Z)` gives the same-temperature, same-pressure residual entropy of paper equation A.48.
- `Hres_J_mol = RT[-T ∂a/∂T + Z - 1]`.
- `Gres_J_mol = RT[a + Z - 1 - log(Z)]`.

Here `a=Ares/(RT)`, and temperature derivatives hold molar density and composition fixed. Fugacity coefficients use the conventional same-temperature, same-pressure ideal-gas reference. Both `lnphi` and `phi` are returned.

Constants are R = 8.31446261815324 J/(mol K) and N_A = 6.02214076e23 mol⁻¹. Internal molecular number density is in angstrom⁻³, obtained by multiplying molar density by N_A × 1e-30.

## Equations and numerical methods

The implementation follows Gross and Sadowski, Industrial & Engineering Chemistry Research 40 (2001), 1244–1260, supplied Table 1 and Appendix A. It includes temperature-dependent segment diameters, the hard-chain reference, both dispersion orders, Lorentz diameter combining, and the supplied symmetric binary energy correction. Association and explicit polar contributions are outside scope.

The hard-sphere Helmholtz expression is rearranged using density-independent moment ratios, avoiding division by density at the ideal-gas limit. Pressure uses the analytic density derivative. Temperature and unconstrained composition derivatives use complex-step differentiation of the Helmholtz expression. In particular, differentiating the complete chain term retains the direct composition derivative of its prefactor, which is absent from the printed A.35 expression.

Density calculations locate pressure extrema, bracket roots on the resulting intervals, and refine with safeguarded Newton iterations. Mechanically unstable roots are excluded. `"vapor"` selects the lowest-density root, `"liquid"` the highest-density root, and `"stable"` minimizes Gibbs energy among the homogeneous roots at the specified composition. When only one root exists, all three requests select it. This is homogeneous root selection, not a global mixture flash or tangent-plane stability analysis.

Bubble calculations solve pressure and chemical-potential equality simultaneously in logarithmic density variables and vapor composition log odds. Initial guesses come from the EOS, followed by multiple density initializations and damped Newton steps. Accepted solutions require positive pressure, distinct phase densities, mechanical stability, and agreement with the vapor and liquid density branches. Endpoints reduce to pure-component saturation.

The fluid domain is restricted to packing fractions below π/(3√2). Fixed-density evaluation can return negative pressures or mechanically unstable states because it evaluates the EOS directly. Bubble solutions with relative liquid/vapor density separation below 1e-4 are not accepted; critical or ill-conditioned cases can report failure. A finite multistart search is not a proof that no equilibrium exists when it fails.

## Self-checks and delivery note

Run `julia --project=. test/runtests.jl`.

Included checks cover all 20 supplied density/Z/caloric rows, six fugacity rows, nine bubble points, thermodynamic identities, the zero-density limit, component permutation, pressure closure, and invalid inputs. Reference values occur only in tests; runtime calculations remain parameterized.

This delivery was prepared without executing tools, compiling, or running tests, as required by the frozen envelope. Reasoning-based review checked coefficient transcription, units, density and temperature differentiation, the composition-prefactor derivative, entropy conventions, phase-root selection, and rejection of trivial bubble solutions. The executable checks are provided for the runner; no numerical pass is claimed.