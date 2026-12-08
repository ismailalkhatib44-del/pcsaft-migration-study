# TitanPCSAFT

Self-contained Julia implementation of non-associating PC-SAFT for one or two components, using explicit parameters and Julia standard libraries. The scientific basis is Gross and Sadowski, Ind. Eng. Chem. Res. 2001, 40, 1244–1260, DOI 10.1021/ie0003887, and the supplied Daniel Cordier Titan implementation and documentation.

## Loading and usage

Use Julia 1.8 or later. From the project directory:

    julia --project=. examples/titan.jl

In Julia:

    using TitanPCSAFT
    m = [1.2414, 1.0]
    sigma = [3.2992, 3.7039]
    epsilon = [89.223, 150.03]
    mass = [28.0134, 16.0425]
    kij = [0.0 0.03; 0.03 0.0]
    x = [0.2, 0.8]
    q = evaluate_state(90.0, 1.5e5, x, m, sigma, epsilon, mass, kij, "liquid")
    p = evaluate_pressure(90.0, q.rho_mol_m3, x, m, sigma, epsilon, kij)
    b = bubble_point(110.0, x, m, sigma, epsilon, mass, kij)

The manifest is `submission.toml`; its entry file is `src/TitanPCSAFT.jl` and module is `TitanPCSAFT`. The module can also be loaded directly with `include("src/TitanPCSAFT.jl")` followed by `using .TitanPCSAFT`.

## Inputs and outputs

All vectors share component order. Mole fractions must be nonnegative and sum to one within 1e-10; only this rounding tolerance is normalized. Segment number, segment diameter, energy parameter, and molar mass must be finite and positive. Segment numbers may be fractional and may be less than one. The interaction matrix must be finite, symmetric, and have a zero diagonal.

Temperature is K, pressure Pa, molar density mol/m3, and energy J/mol. `sigma_A` is angstrom, `epsilon_K` is epsilon/k in K, and the mass input is g/mol as required by the interface. The additional mass-density output is kg/m3.

`evaluate_state` returns `rho_mol_m3`, total `Z`, `Ares_J_mol`, `Hres_J_mol`, `Sres_J_mol_K`, `lnphi`, and `converged`, plus diagnostics and mass density. Fugacity is `x[i] * P * exp(lnphi[i])`.

`evaluate_pressure` returns `P_Pa`, total `Z`, `Ares_J_mol`, and `converged`. It evaluates the specified homogeneous isotherm, including negative-pressure portions. Positive density and a packing fraction below close packing are required.

`bubble_point` returns `P_Pa`, normalized `y_vapor`, both molar phase densities, and `converged`. It solves equal pressure and component chemical potentials, checks positive pressure and mechanical stability, and requires distinct liquid and vapor densities. Binary pure endpoints are supported when a saturation state exists. Invalid inputs and failed searches raise descriptive errors.

## Thermodynamic conventions

The reduced Helmholtz energy is a = Ares/(RT). The implementation uses the hard-chain and dispersion contributions, temperature-dependent diameters, the complete Table 1 coefficients, and Lorentz–Berthelot mixing with the supplied constant kij.

`Z` includes the ideal contribution: Z = 1 + rho * da/drho. The supplied public table's displayed compressibility quantity is Z−1.

Residual enthalpy is Hres/(RT) = Z−1−T * da/dT at fixed molar density and composition.

The supplied public entropy values use the ideal gas at the same temperature and density. Accordingly:

- `Sres_J_mol_K` = −R * (a + T * da/dT).
- `Sres_PT_J_mol_K` = `Sres_J_mol_K` + R * log(Z), using the ideal gas at the same temperature and pressure, as in Appendix A.48.
- `Gres_PT_J_mol` = RT * (a + Z−1−log(Z)).

This explicit distinction preserves the public entropy reference while also providing the paper's pressure-reference entropy. Chemical potentials and fugacities follow Appendix A.33 and A.32.

Constants are R = 8.31446261815324 J/(mol K), Avogadro's number = 6.02214076e23 mol−1, and 1 angstrom = 1e-10 m. Internal number density is converted from mol/m3 to molecules/angstrom3.

## Numerical behavior

The Helmholtz kernel is shared by every interface. First-order forward differentiation supplies temperature and unconstrained composition derivatives, automatically retaining the explicit chain-composition term missing from the printed A.35. Pressure uses the analytical Appendix A expressions. Density inversion locates spinodals, brackets mechanically stable roots, and uses bisection.

At fixed composition, `"vapor"` selects the lowest stable density root and `"liquid"` the highest. If only one root exists, both select it. `"stable"` selects the root with lowest molar Gibbs energy at that composition. This is a homogeneous-root selection, not a multicomponent flash or a global phase-stability calculation.

Bubble calculations use pure-endpoint continuation, damped Newton iterations in log density and vapor logit, and parameter-based fallback starts. Iteration limits are finite. States arbitrarily close to criticality, where distinct phases merge, can produce a clear convergence failure.

Association, polar terms, solid properties, and ideal-gas heat-capacity correlations are outside the submission scope. There is no compound database, case detection, or thermodynamic result lookup in the implementation.

## Verification

Run the supplied tests with:

    julia --project=. -e 'using Pkg; Pkg.test()'

The tests cover all 20 supplied homogeneous references, six fugacity references, nine bubble references, pressure round trips, caloric identities, the dilute limit, component permutation, and invalid inputs. Public expected values appear only in tests.

Reasoning-based self-review checked coefficient transcription, polynomial indexing, density conversion, fixed-density temperature differentiation, unconstrained composition derivatives, entropy reference conventions, branch selection, and exclusion of collapsed bubble solutions. The legacy fixed-pressure enthalpy differentiation and missing explicit chain-composition derivative are corrected.

No compiler or tests were executed during the frozen tool-free attempt. The manifest, complete entry file, example, and executable self-check suite are included for the runner.