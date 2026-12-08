This project implements non-associating PC-SAFT for explicit one- and two-component parameters using Julia standard libraries. The manifest is `submission.toml`; the entry file and module are `src/PCSAFT.jl` and `PCSAFT`.

Load with `using PCSAFT` from the active project, or with `include("src/PCSAFT.jl"); using .PCSAFT`. Julia 1.9 or newer is required.

For methane, define `m = [1.0]`, `sigma = [3.7039]`, `epsilon = [150.03]`, `Mw = [16.0425]`, `x = [1.0]`, and `kij = zeros(1,1)`. Then call:

    state = evaluate_state(298.15, 1.0e6, x, m, sigma, epsilon, Mw, kij, "stable")
    pressure = evaluate_pressure(298.15, state.rho_mol_m3, x, m, sigma, epsilon, kij)

For a nitrogen/methane bubble point:

    result = bubble_point(110.0, [0.2, 0.8],
                          [1.2414, 1.0], [3.2992, 3.7039],
                          [89.223, 150.03], [28.0134, 16.0425],
                          [0.0 0.03; 0.03 0.0])

Check `converged` before using a result. Invalid inputs raise descriptive errors. A nonlinear search failure returns `converged=false` and NaN outputs. Temperature and state pressure must be positive. Mole fractions must be nonnegative and sum to one within rounding tolerance. All component parameters and molar masses must be positive; segment counts below one are supported. The interaction matrix must be finite, symmetric, and have zero diagonal.

External units are K, Pa, mol/m³, kg/m³, J/mol, and J/(mol K). Segment diameters are supplied in angstrom and epsilon/k in K. The specified gas constant is R = 8.31446261815324 J/(mol K). Avogadro's constant is 6.02214076e23 mol⁻¹; internally number density is in angstrom⁻³. Molar masses are supplied in g/mol and affect only mass-density conversion.

`Ares_J_mol` is RT times the reduced residual Helmholtz energy. `Hres_J_mol` is the residual enthalpy. The supplied public entropy rows use an ideal-gas reference at equal temperature and density: `Sres_J_mol_K = (Ures - Ares)/T`. The additional field `Sres_TP_J_mol_K` uses equal temperature and pressure and equals `Sres_J_mol_K + R*log(Z)`, as in Appendix A.48. Fugacity coefficients use the pressure convention of A.32–A.33. Both `phi` and `lnphi` are returned.

The implementation follows Gross and Sadowski (2001), Table 1 and Appendix A, using hard-chain and dispersion contributions, Lorentz–Berthelot combining rules, and the supplied kij. Temperature and composition derivatives are calculated by an internal forward differentiation implementation. The hard-sphere free energy is rearranged to remain finite at zero density. The pressure interface returns Z itself, rather than Z−1.

Density searches locate pressure extrema and bracket mechanically stable roots below the close-packing limit π/(3√2). `"vapor"` selects the lowest density root, `"liquid"` the highest, and `"stable"` the lowest homogeneous Gibbs energy at the specified composition. The stable option does not perform a mixture phase-split or tangent-plane stability calculation.

Bubble points solve pressure equality and component chemical-potential equality with damped Newton iterations and multiple parameter-independent initial guesses. Returned phases must have positive pressure, distinct densities, positive dP/dρ, and the requested liquid/vapor density branches. Pure endpoints use pure saturation. Critical or exceptionally difficult coexistence searches can return failure.

Self-tests are provided in `test/runtests.jl`. Run `julia --project=. test/runtests.jl` or `Pkg.test()` from the project. They cover all 20 public homogeneous states, six fugacity references, nine bubble references, thermodynamic identities, component-order invariance, zero-density behavior, and invalid inputs.

The tool-free submission was reviewed by reasoning for equation transcription, unit conversion, entropy convention, differentiation, solver residuals, and Julia syntax. Compilation and self-tests were not executed before freezing.