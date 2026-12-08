# ChainSAFT

A self-contained Julia implementation of non-associating PC-SAFT for pure fluids and binary mixtures with explicit molecular parameters. It uses Julia Base only at runtime.

## Usage

From the project directory, run `julia --project=.` and enter

    using ChainSAFT

    T = 298.15
    P = 8.0e6
    x = [0.5, 0.5]
    m = [1.2414, 1.0000]
    sigma = [3.2992, 3.7039]
    epsilon = [89.223, 150.030]
    mass = [28.0134, 16.0425]
    kij = [0.0 0.030; 0.030 0.0]

    st = evaluate_state(T, P, x, m, sigma, epsilon, mass, kij, "stable")
    @show st.converged st.rho_mol_m3 st.Z st.lnphi

    fixed = evaluate_pressure(T, st.rho_mol_m3, x, m, sigma, epsilon, kij)
    @show fixed.P_Pa fixed.Ares_J_mol

For pure methane, use one-element vectors and a 1 by 1 interaction matrix.

    methane = evaluate_state(298.15, 1e6, [1.0], [1.0], [3.7039],
                             [150.03], [16.0425], zeros(1,1), "stable")

For a propane and n-hexane bubble point, use

    bubble = bubble_point(320.0, [0.4, 0.6], [2.0020, 3.0576],
                          [3.6184, 3.7983], [208.11, 236.77],
                          [44.0956, 86.1754], zeros(2,2))
    @show bubble.converged bubble.P_Pa bubble.y_vapor

Check `converged` before using numerical results. Invalid inputs raise descriptive exceptions. A bubble search that fails to establish distinct equilibrium phases returns `converged=false` with NaN outputs.

## Units and conventions

- Temperature is in K, pressure in Pa, molar density in mol/m³ and mass density in kg/m³.
- Segment number is dimensionless, segment diameter is in Å, and segment energy divided by Boltzmann's constant is in K.
- Input molar masses are in g/mol. Their mole-fraction average determines the mass-density conversion.
- The symmetric dimensionless interaction matrix has a zero diagonal. Mole fractions are nonnegative and must sum to one within 1e-8.
- `Z` includes the ideal-gas contribution. `lnphi` contains natural logarithms of fugacity coefficients in component order.
- `Ares_J_mol` and `Hres_J_mol` are molar residual energies in J/mol.
- `Sres_J_mol_K` is the residual entropy relative to the ideal gas at equal temperature and density, consistent with the supplied public values. It satisfies `Sres = (Hres - Ares)/T - R*(Z-1)`.
- `Sres_TP_J_mol_K` adds `R*log(Z)` for the equal-temperature, equal-pressure entropy departure of Appendix A.48. Both entropy fields are in J/(mol K).
- The gas constant is exactly 8.31446261815324 J/(mol K) in the implementation. Avogadro's constant is 6.02214076e23 mol⁻¹. The conversion from mol/m³ to molecules/Å³ multiplies by Avogadro's constant and 1e-30.

## Model and numerical methods

The implementation follows Gross and Sadowski, *Perturbed-Chain SAFT: An Equation of State Based on a Perturbation Theory for Chain Molecules*, Industrial & Engineering Chemistry Research 40 (2001), 1244–1260, DOI 10.1021/ie0003887.

The hard-chain and dispersion Helmholtz energies use Appendix A and the universal coefficients from Table 1. Unlike-segment energies use the geometric mean multiplied by `1-kij`. Unlike diameters use the arithmetic mean. The model has no association or explicit polar terms.

The pressure calculation analytically differentiates the reduced Helmholtz energy with respect to packing fraction. Temperature and binary composition derivatives use complex-step differentiation at fixed molar density. The binary composition derivative follows the normalized direction `(1,-1)`, including the explicit composition dependence of the chain connectivity term.

Density inversion identifies increasing isotherm branches using pressure derivatives and solves within each branch by bracketing. `"vapor"` selects the lowest mechanically stable density and `"liquid"` selects the highest. When only one root exists, either selector returns that root. `"stable"` minimizes the homogeneous Gibbs energy at the prescribed composition. This selection does not perform a multiphase flash.

The bubble solver uses coupled pressure and chemical-potential equalities with logarithmic density and composition coordinates. It tries multiple initial states and checks the resulting pressure branches and component fugacities independently. The method can fail near a critical point, where phases coalesce, or for parameters without a physical vapor-liquid equilibrium. It does not model liquid-liquid or three-phase equilibrium. Fixed-density calculations permit unstable homogeneous states within the close-packing bound.

## Verification and submission note

The discovery manifest is `submission.toml`. Its entry file is `src/ChainSAFT.jl`, defining module `ChainSAFT`.

Run `julia --project=. test/runtests.jl` to execute the included tests. They cover all 20 supplied public states, pressure inversion, free-energy derivative and Gibbs identities, permutation invariance, invalid inputs, and a binary bubble-point fugacity check.

The pre-submission review was reasoning-based. It checked density units, Table 1 coefficients, the hard-sphere moment reduction, analytical pressure derivatives, composition projection, entropy reference, and equilibrium residuals. Compilation and numerical tests have not been executed in the frozen tool-free delivery environment.