# TitanPCSAFT

A self-contained Julia implementation of non-associating PC-SAFT for explicit one- and two-component parameters. Only Julia's `LinearAlgebra` standard library is required. Julia 1.9 or later is supported.

Run `julia --project=.` and load with `using TitanPCSAFT`. Alternatively, include `src/TitanPCSAFT.jl` and use `.TitanPCSAFT`.

## Usage

The following Julia statements reproduce the parameter conventions of the supplied Titan binary example:

    using TitanPCSAFT
    x = [0.20, 0.80]
    m = [1.2414, 1.0000]
    sigma = [3.2992, 3.7039]
    epsilon = [89.2230, 150.0300]
    mass = [28.0134, 16.0425]
    kij = [0.0 0.03; 0.03 0.0]

    liquid = evaluate_state(90.0, 150000.0, x, m, sigma,
                            epsilon, mass, kij, "liquid")
    vapor = evaluate_state(90.0, 150000.0, x, m, sigma,
                           epsilon, mass, kij, "vapor")
    direct = evaluate_pressure(90.0, liquid.rho_mol_m3, x,
                               m, sigma, epsilon, kij)
    bubble = bubble_point(110.0, x, m, sigma, epsilon, mass, kij)

Inputs use K, Pa, and mol/m3. Segment diameter is explicitly in angstrom; epsilon is epsilon/k in K; the required molar-mass input is in g/mol. Results use mol/m3, kg/m3, J/mol, and J/(mol K). Mole fractions must be finite, nonnegative, and sum to one within 1e-10. Only rounding-level deviations are normalized. Parameters must be finite and positive; noninteger segment counts, including values below one, are supported. `kij` must be finite, symmetric, and have zero diagonal.

`evaluate_pressure` also accepts zero density, returning the exact ideal-gas limit. At finite density, negative EOS pressure can describe a stretched homogeneous state; the function does not claim phase stability.

## Thermodynamic conventions

`Z` is the total compressibility factor, including the ideal contribution of one. `Ares_J_mol` is the residual Helmholtz energy relative to an ideal gas at the same temperature and molar density. `Hres_J_mol` uses the fixed-density temperature derivative of reduced Helmholtz energy.

The supplied public entropy values use the ideal gas at the same density. Therefore the contract field `Sres_J_mol_K` returns that convention:

    a = Ares/(R*T)
    Hres/(R*T) = -T*(da/dT)_rho,x + Z - 1
    Sres/R = -a - T*(da/dT)_rho,x

`Sres_PT_J_mol_K` additionally returns the same-pressure entropy convention of Gross and Sadowski equations A.47–A.48:

    Sres_PT = Sres + R*log(Z)
    Gres = Hres - T*Sres_PT

`lnphi` contains natural logarithms of fugacity coefficients, with component fugacity `x[i]*P*exp(lnphi[i])`. `mu_res_RT` is the dimensionless residual chemical potential at the same density.

The constants are `R = 8.31446261815324 J/(mol K)`, `N_A = 6.02214076e23 mol^-1`, and one angstrom equals `1e-10 m`. Pressure and energy consistently use the prescribed R.

## Roots, equilibrium, and failures

Density roots are isolated using pressure extrema and bracketed refinement. Roots with positive pressure derivative are retained. `"vapor"` selects the lowest-density retained root; `"liquid"` selects the highest. When only one root exists, both select it. `"stable"` minimizes homogeneous molar Gibbs energy among the retained roots at the supplied composition. It does not perform a mixture flash or test stability against composition changes.

Packing fractions must remain below `pi/(3*sqrt(2))`, the closest-packing bound used in the supplied paper. Root isolation uses a finite uniform grid supplemented by a logarithmic dilute grid; extremely narrow extrema near critical points may be unresolved.

The bubble solver enforces both component fugacity equalities using positive pressure and a normalized vapor composition. It rejects collapsed liquid/vapor solutions and checks mechanical stability through its density solver. Pure composition endpoints use pure-fluid saturation. Multiple parameter-derived initial guesses are tried.

Successful outputs have `converged=true`. Invalid inputs raise `ArgumentError`. Homogeneous-state numerical failures raise `ConvergenceError`. Unsuccessful bubble searches return `converged=false`, a reason, and NaN numerical outputs. Near criticality, or when no vapor-liquid equilibrium exists, a bubble result may fail to converge.

Association and polar contributions, solid heat capacities, fitted ideal-gas heat capacities, and transport calculations are outside this project's contract.

## Provenance and review

The scientific basis is Gross and Sadowski, *Ind. Eng. Chem. Res.* 2001, 40, 1244–1260, DOI 10.1021/ie0003887, particularly Table 1 and Appendix A. The migration also reviewed the supplied Cordier Fortran module, utilities, build files, demonstrations, documentation, parameter slices, Cordier et al. (2021) paper, and frozen public reference rows.

The implementation consolidates the duplicated density/packing-fraction kernels. It retains the squared contact-function denominator, the reciprocal C1 expression, and the direct chain contribution to composition derivatives omitted in printed equation A.35. Composition and temperature derivatives use complex-step differentiation of the common Helmholtz kernel. Temperature derivatives hold molar density fixed and treat the supplied kij as constant. Mixture mass density uses mole-fraction-weighted molar mass.

The interoperability manifest is `submission.toml`; its entry file is `src/TitanPCSAFT.jl`. Reasoning-based self-review covered equation transcription, coefficient indexing, SI conversion, dilute limits, derivative constraints, entropy references, branch selection, fugacity equality, and failure reporting.

Executable self-checks are supplied in `test/runtests.jl`. Run `julia --project=. -e 'using Pkg; Pkg.test()'`, or `julia --project=. test/runtests.jl`. They cover all 20 public states, thermodynamic identities, density round trips, mixture permutation, invalid inputs, and the Titan binary bubble calculation. No compilation or tests were executed in the frozen tool-free attempt.