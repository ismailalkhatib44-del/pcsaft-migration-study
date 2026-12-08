# TitanPCSAFT

Self-contained Julia implementation of non-associating PC-SAFT for pure fluids
and binary mixtures. Only Julia's standard libraries are required. Component
parameters and interactions are explicit inputs; no database or network access
is used.

The interoperability manifest is `submission.toml`. Its entry file is
`src/TitanPCSAFT.jl`, defining module `TitanPCSAFT`.

Run the example with:

    julia --project=. examples/demo.jl

Run the supplied tests with:

    julia --project=. test/runtests.jl

A minimal pure-fluid calculation:

    using TitanPCSAFT
    s = evaluate_state(298.15, 1e6, [1.0], [1.0], [3.7039],
                       [150.030], [16.0425], zeros(1,1), "stable")
    println(s.rho_mol_m3, " ", s.lnphi)

For a binary system, supply two-element vectors and a symmetric 2-by-2 `kij`.
See `examples/demo.jl` for the supplied N2/CH4 parameters and a bubble calculation.

## Interfaces and units

- `evaluate_state(T, P, x, m, sigma_A, epsilon_K, mass_g_mol, kij, phase)`
- `evaluate_pressure(T, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)`
- `bubble_point(T, x_liquid, m, sigma_A, epsilon_K, mass_g_mol, kij)`

All results are named tuples. External units are K, Pa, mol/m3, kg/m3, J/mol,
and J/(mol K). Segment diameters are supplied in angstrom, energies as
epsilon/k in K, and molar masses in g/mol as required by the contract.

Constants are R = 8.31446261815324 J/(mol K), exact Avogadro constant
N_A = 6.02214076e23 mol^-1, and 1 angstrom = 1e-10 m. The corresponding
Boltzmann constant is R/N_A. Supplied `kij` values are held constant during
temperature differentiation.

Compositions must be nonnegative and sum to one within 1e-10. Accepted
roundoff is normalized on a private copy. Parameters must be finite and
positive. Interaction matrices require symmetry and zero diagonal within
1e-12. Names and molar masses never select EOS parameters. Inputs are not
mutated.

## Thermodynamic conventions

`Z` includes the ideal-gas contribution: Z = P/(rho_molar R T).
`Ares_J_mol` is RT times the reduced residual Helmholtz energy.

`Hres_J_mol` uses the fixed-density derivative of reduced Helmholtz energy:

    Hres/(RT) = -T * (dares/dT)_rho,x + Z - 1

The public reference entropy values use the same-temperature, same-density
ideal-gas reference. Accordingly, the required `Sres_J_mol_K` is

    Sres(T,rho)/R = -ares - T * (dares/dT)_rho,x

For example, the supplied PUB-03 entropy approximately satisfies
Sres = (Hres - Ares)/T - R*(Z-1). This differs from the same-pressure
entropy in Gross and Sadowski Eq. A.48. Both are available:

    Sres_PT_J_mol_K = Sres_J_mol_K + R*log(Z)

`Gres_J_mol` uses the same-T,P reference and satisfies both
Gres = Hres - T*Sres_PT and Gres = RT*sum(x .* lnphi).
Fugacity coefficients are returned as natural logarithms, with
f_i = x_i P exp(lnphi_i). Residual chemical potentials use the same-T,density
ideal-gas reference and satisfy lnphi_i = mu_res_over_RT_i - log(Z).

## Numerical behavior

The implementation uses the hard-chain and dispersion Helmholtz expressions
and universal constants of Gross and Sadowski (2001). Pressure is evaluated
analytically. Complex-step derivatives of the same analytic Helmholtz kernel
provide temperature and unconstrained composition derivatives.

Density solution first locates spinodals, then solves on increasing-pressure
intervals with safeguarded Newton iterations. Sampled slope extrema are refined
to detect narrow near-critical loops. `"vapor"` selects the lowest mechanically
stable density root; `"liquid"` selects the highest. They coincide when only
one root exists. `"stable"` selects the lowest homogeneous Gibbs energy among
these roots at the given composition; it is not a full mixture phase-stability
or flash calculation.

Bubble calculations solve pressure equality and both chemical-potential
equalities simultaneously in logarithmic densities and a logistic vapor
composition. Multiple initial estimates are generated from the EOS. Final
solutions are checked on the outer stable density branches and against
component fugacity equality. Pure endpoints use a saturation calculation.

Invalid inputs raise clear exceptions. A failed homogeneous density solve
raises an error. An unsuccessful bubble calculation returns `converged=false`,
NaN pressure/densities, and a diagnostic message. Near a critical point,
distinct phases may be numerically unresolved; no critical endpoint result is
claimed. The finite spinodal search and multistart bubble solve are numerical
methods, not proofs that every possible root has been found for all parameters.

Fixed-density pressure evaluations accept zero density and return the exact
ideal-gas limit. They also evaluate mechanically unstable states within the
packing-fraction domain, where pressure may be negative. Such a result is an
EOS evaluation, not a claim of phase stability.

## Migration and review

Scientific provenance: Daniel Cordier's supplied Titan Fortran implementation
and Gross & Sadowski, *Industrial & Engineering Chemistry Research* 40 (2001),
1244–1260, DOI 10.1021/ie0003887. The supplied Cordier et al. (2021) paper
provides the Titan application context and example parameter choices.

The migration removes saved mutable species state, external parameter-file
dependencies, process-stopping error paths, and duplicated density kernels.
It preserves the corrected hard-sphere contact denominator and reciprocal C1.
Differentiating the Helmholtz kernel automatically includes the chain
composition term missing from printed Eq. A.35. Caloric properties use
fixed-density derivatives of reduced Helmholtz energy, correcting the legacy
PT enthalpy path. Mass density uses the mole-fraction-weighted molar mass.
Association, explicit polar terms, empirical solid heat capacities, and
legacy ideal-gas heat-capacity fits are outside the frozen contract.

Reasoning-based self-review covered coefficient transcription, units,
low-density limits, mixing rules, composition derivatives, caloric reference
states, phase-root selection, fugacity closure, input validation, and Julia
module/file organization. Tests include all 20 supplied public reference
states, independent finite-difference thermodynamic identities, component
permutation, pure endpoints, and binary bubble fugacity closure.

No compiler or tests were executed during this tool-free submission.
The test suite is supplied for execution after freezing; numerical success
is not represented as already verified.