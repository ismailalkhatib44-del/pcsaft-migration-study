# PCSAFT

Self-contained Julia implementation of the non-associating Gross–Sadowski (2001) PC-SAFT equation of state for one or two components. Only Julia standard libraries are required.

The interoperability manifest is `submission.toml`; its entry file is `src/PCSAFT.jl`, defining module `PCSAFT`.

## Usage

Start Julia from the project directory with `julia --project=.` and enter:

    using PCSAFT

    x = [0.5, 0.5]
    m = [1.2414, 1.0]
    sigma = [3.2992, 3.7039]
    epsilon = [89.223, 150.030]
    molecular_weight = [28.0134, 16.0425]
    kij = [0.0 0.03; 0.03 0.0]

    state = evaluate_state(298.15, 2.0e6, x, m, sigma, epsilon,
                           molecular_weight, kij, "stable")
    fixed = evaluate_pressure(298.15, state.rho_mol_m3,
                              x, m, sigma, epsilon, kij)
    bubble = bubble_point(110.0, x, m, sigma, epsilon,
                          molecular_weight, kij)

The entry file can alternatively be loaded using `include("src/PCSAFT.jl")`, followed by `using .PCSAFT`.

All interfaces return named tuples. Invalid inputs throw descriptive errors. An unsuccessful homogeneous density calculation throws `NumericalFailure`; an unsuccessful bubble calculation returns `converged=false` and a message.

## Units and conventions

Inputs and outputs use K, Pa, mol/m3, kg/m3, J/mol, and J/(mol K), except the explicitly named segment diameter `sigma_A` in angstrom and the contract's molar-mass input in g/mol. `epsilon_K` means epsilon divided by Boltzmann's constant. Segment numbers need not be integers.

The gas constant is exactly the requested `R = 8.31446261815324 J/(mol K)`. Avogadro's constant is `6.02214076e23 mol^-1`; the corresponding Boltzmann constant is `R/NA`. Internal molecular number density is molar density multiplied by `NA*1e-30`, in inverse cubic angstrom.

Compositions must be nonnegative and sum to one within 1e-8. Accepted roundoff is normalized. Interaction matrices must be finite, symmetric, and have zero diagonal. Parameters and input arrays are copied; no component names or reference-case identification are used.

`Z` is the full compressibility factor, including the ideal contribution of one.

`Ares_J_mol` is residual Helmholtz energy relative to the ideal gas at the same temperature and density. Enthalpy is the usual residual enthalpy; ideal-gas enthalpy is independent of density.

The public entropy table uses the same-temperature, same-density ideal-gas reference. Therefore:

- `Sres_J_mol_K = -R*(a + T*da/dT)` matches that table.
- `Sres_TP_J_mol_K = Sres_J_mol_K + R*log(Z)` uses the same-temperature, same-pressure reference in paper equation A.48.

Here `a = Ares/(R*T)`, and the temperature derivative holds density and composition fixed. Fugacity coefficients use the same-temperature, same-pressure ideal-gas convention. Both `phi` and `lnphi` are returned; `lnphi` remains useful when exponentiation overflows.

## Scientific implementation

The Helmholtz kernel implements equations A.3–A.19 and Table 1 from the supplied Gross and Sadowski paper. Unlike segment diameters use the arithmetic mean, and unlike energies use `sqrt(epsilon_i*epsilon_j)*(1-kij)`.

A small internal second-order forward differentiation implementation differentiates the Helmholtz expression. Pressure, mechanical stability, temperature derivatives, and independent composition derivatives consequently share the same thermodynamic kernel. Composition is not renormalized inside derivative evaluations. In particular, differentiation includes the explicit derivative of the hard-chain composition prefactor.

The hard-sphere Helmholtz expression is algebraically rearranged to avoid divisions by density. It supplies the exact zero-density limit without an arbitrary dilute-density cutoff. Horner evaluation is used for the dispersion polynomials.

Density inversion locates pressure extrema, partitions an isotherm into monotonic intervals, and applies safeguarded Newton iteration on mechanically stable intervals. Additional slope-minimum refinement helps resolve narrow near-critical loops. Search is restricted below the closest-packing fraction `pi/(3*sqrt(2))`.

`"vapor"` selects the lowest-density mechanically stable root; `"liquid"` selects the highest. When only one such root exists, both labels return it. `"stable"` minimizes homogeneous molar Gibbs energy over these roots at the supplied composition. It does not perform a mixture flash or a global composition-stability calculation.

Binary bubble calculations solve equal pressure and equality of both component chemical potentials using logarithmic densities and a vapor-composition logit. Pure saturation seeds are continued in liquid composition with adaptive steps. Generic multiple-start Newton attempts provide a fallback. The bubble Jacobian uses central finite differences of the automatically differentiated chemical potentials. Successful results require positive pressure, mechanical stability in both phases, small pressure and chemical-potential residuals, and distinct phase densities. Pure binary endpoints are also supported.

Association, polar contributions, solids, liquid-liquid equilibrium analysis, and ideal-gas heat-capacity models are outside scope. A critical or supercritical state need not have a distinct bubble solution. Extremely close critical states, unusual multiple-loop parameterizations, and very small saturation pressures can exceed the numerical search resolution; nonconvergence is reported.

## Verification

Run the included checks with:

    julia --project=. test/runtests.jl

The tests contain all 20 supplied homogeneous reference states, six supplied fugacity examples, and nine supplied bubble examples. They also check pressure inversion, residual thermodynamic identities, component-order invariance, reduction of identical components to a pure fluid, dilute limits, a finite-difference pressure identity, and input rejection.

The reference numbers appear only in the tests, never in the equation of state or solvers.

Finalization note: this project was produced under the frozen tool-free envelope. No compilation or numerical tests were executed. Reasoning-based review covered the coefficient transcription, SI conversion, zero-density algebra, differentiation rules, independent composition derivatives, entropy-reference distinction, density-root selection, and bubble equilibrium equations. The included tests are executable checks for the runner, not a claim of observed passes.

Scientific source: J. Gross and G. Sadowski, “Perturbed-Chain SAFT: An Equation of State Based on a Perturbation Theory for Chain Molecules,” Industrial & Engineering Chemistry Research 40 (2001), 1244–1260, DOI 10.1021/ie0003887, as supplied in the task packet.