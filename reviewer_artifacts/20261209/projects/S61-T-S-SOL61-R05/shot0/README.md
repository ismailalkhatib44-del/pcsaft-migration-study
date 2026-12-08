# TitanPCSAFT

Self-contained Julia implementation of non-associating PC-SAFT for one or two components. Only Julia standard libraries are needed. Parameters are supplied explicitly; there is no compound database, network access, or external thermodynamic library.

Load with `julia --project=.` and `using TitanPCSAFT`. Alternatively, include `src/TitanPCSAFT.jl` and use `.TitanPCSAFT`.

## Example

```julia
using TitanPCSAFT

x = [0.2, 0.8]
m = [1.2414, 1.0]
sigma = [3.2992, 3.7039]
epsilon = [89.223, 150.030]
mass = [28.0134, 16.0425]
kij = [0.0 0.03; 0.03 0.0]

liquid = evaluate_state(90.0, 150000.0, x, m, sigma, epsilon,
                        mass, kij, "liquid")
pressure = evaluate_pressure(90.0, liquid.rho_mol_m3, x,
                             m, sigma, epsilon, kij)
bubble = bubble_point(110.0, x, m, sigma, epsilon, mass, kij)

if bubble.converged
    println((bubble.P_Pa, bubble.y_vapor))
end
```

Inputs use K, Pa, mol/m³, angstrom for `sigma_A`, K for `epsilon_K = epsilon/k_B`, and g/mol for the explicitly named molar-mass argument. Outputs use SI. `Z` includes the ideal-gas contribution. Composition must be nonnegative and sum to one within `1e-10`; only that small rounding discrepancy is normalized. Segment number and diameter must be positive; zero dispersion energy is supported. `kij` must be finite, symmetric, and have a zero diagonal.

Constants are `R = 8.31446261815324 J/(mol K)` and `N_A = 6.02214076e23 mol⁻¹`. Thus `k_B = R/N_A`, and number density in angstrom⁻³ is molar density multiplied by `N_A*1e-30`.

## Thermodynamic conventions

`Ares_J_mol` is residual Helmholtz energy relative to an ideal gas at the same temperature and density. `Hres_J_mol` is residual enthalpy.

The supplied public entropy values use the same-temperature, same-density ideal-gas reference. Accordingly, required output `Sres_J_mol_K` uses that convention:

- `Ares = R*T*a`
- `Hres = R*T*(-T*a_T + Z - 1)`
- `Sres = R*(-a - T*a_T)`

Here `a_T` holds molar density, composition, and the supplied `kij` fixed. The additional `Sres_PT_J_mol_K` applies the paper's same-temperature, same-pressure reference: `Sres_PT = Sres + R*log(Z)`. This distinction follows Gross and Sadowski equations A.46–A.50 and explains the convention in the frozen public table.

`lnphi` contains natural logarithms of fugacity coefficients; component fugacity is `x[i]*P*exp(lnphi[i])`. Composition derivatives are unconstrained derivatives at fixed total molar density. Their weighted projection produces residual chemical potentials.

## Algorithms and scope

The implementation uses Gross and Sadowski (2001), Table 1 and Appendix A, with Lorentz–Berthelot mixing: `sigma_ij=(sigma_i+sigma_j)/2` and `epsilon_ij=sqrt(epsilon_i*epsilon_j)*(1-kij_ij)`.

First-order forward differentiation computes temperature and composition derivatives directly from Helmholtz energy. The hard-chain derivative therefore includes the explicit chain-weight derivative omitted in printed equation A.35. The squared contact-function denominator in A.7 and reciprocal in A.11 are retained. Density-independent moment ratios and `log1p` preserve dilute-limit accuracy.

Density searches locate spinodals on a combined logarithmic and linear packing-fraction grid, then solve pressure on increasing-pressure intervals using safeguarded Newton iterations. `"vapor"` selects the smallest mechanically stable root; `"liquid"` selects the largest. With one root, both select it. `"stable"` selects the homogeneous root with minimum residual Gibbs energy. This is homogeneous-root selection, not a mixture flash or global phase-stability analysis.

The search domain is below the close-packing fraction `pi/(3*sqrt(2))`. An exceptionally narrow pair of spinodals can escape the finite scan near a critical point. Failed searches raise `CalculationError`; invalid inputs raise clear argument or domain errors.

Bubble calculations solve logarithmic fugacity equations in log pressure and vapor-composition logit, with bounded Newton steps, backtracking, and multiple initial guesses. Pure endpoints use an independent saturation calculation. Initial corresponding-state estimates never determine accepted output values. Acceptance requires fugacity agreement and distinct phase densities. Failure returns `converged=false` and a message; inspect this flag before using results.

Association, polar interactions, solid heat capacities, empirical ideal-gas heat-capacity fits, and transport models are outside scope. Fixed-density pressure can be negative in tensile or unstable regions; that mathematical EOS evaluation remains meaningful.

## Validation and delivery note

Run the supplied checks with `julia --project=. test/runtests.jl`. They cover all 20 rounded public states, pressure round trips, Helmholtz derivative and Gibbs identities, dilute behavior, input rejection, and binary fugacity equality.

The frozen attempt allowed no execution, so these tests were not run. Reasoning-based review checked units, Table 1 transcription, ideal-gas limits, independent composition derivatives, constant-density temperature derivatives, entropy-reference conversion, branch selection, endpoint handling, and failure reporting.

The interoperability manifest is `submission.toml`; its entry file is `src/TitanPCSAFT.jl`.

Scientific provenance: Gross and Sadowski, *Ind. Eng. Chem. Res.* **40** (2001), 1244–1260, DOI `10.1021/ie0003887`; Daniel Cordier's supplied Titan Fortran implementation and Cordier et al. (2021) supplied alkanofers manuscript. The Julia implementation replaces the Fortran database-dependent interface and console utility dependencies.