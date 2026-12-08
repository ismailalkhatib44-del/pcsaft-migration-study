# TitanPCSAFT

A self-contained Julia implementation of non-associating PC-SAFT, using explicit component parameters. Julia 1.9 or later and standard libraries are sufficient. No database, external executable, or package download is required.

From the project directory, start `julia --project=.` and enter:

    using TitanPCSAFT

    x = [0.2, 0.8]
    m = [1.2414, 1.0]
    sigma = [3.2992, 3.7039]
    epsilon = [89.223, 150.030]
    mass = [28.0134, 16.0425]
    kij = [0.0 0.03; 0.03 0.0]

    liquid = evaluate_state(90.0, 150000.0, x, m, sigma,
                            epsilon, mass, kij, "liquid")
    pressure = evaluate_pressure(90.0, liquid.rho_mol_m3,
                                 x, m, sigma, epsilon, kij)
    bubble = bubble_point(110.0, x, m, sigma, epsilon, mass, kij)

For a pure fluid, use one-element vectors and `zeros(1, 1)` for `kij`.

Inputs and outputs follow the frozen contract:

- Temperature: K; pressure: Pa; molar density: mol/m³.
- `sigma_A`: Å; `epsilon_K`: epsilon/k in K; molar-mass input: g/mol.
- Energies: J/mol; entropies: J/(mol K); optional mass density: kg/m³.
- `Z` includes the ideal contribution. The public table's displayed `Z-1` is not returned as `Z`.
- `lnphi` contains natural logarithms of fugacity coefficients, in component order.
- Composition must be finite, nonnegative, and sum to one within 1e-10. Only roundoff within that tolerance is normalized.
- `kij` is symmetric with zero diagonal and is held constant during temperature differentiation. Segment counts and diameters are positive; zero segment energy is permitted as a repulsive limiting case.

`R = 8.31446261815324` J/(mol K), `N_A = 6.02214076e23` mol⁻¹, and one Å is 1e-10 m. Pressure uses R directly; the consistent molecular Boltzmann constant would be R/N_A.

The primary entropy output `Sres_J_mol_K` compares the real fluid with an ideal gas at the same temperature and molar density. This matches the supplied public values: Sres = (Hres - Ares)/T - R(Z - 1). The additional `Sres_PT_J_mol_K` compares at the same temperature and pressure and adds R log(Z), as in Gross–Sadowski A.48. `Gres_J_mol` uses the same-T,P convention.

The implementation follows Gross and Sadowski (2001), Table 1 and Appendix A, with the corrections already identified in Daniel Cordier's Titan source: the squared denominator in the contact function, the reciprocal in C1, and the explicit chain contribution in composition differentiation. Temperature derivatives hold molar density fixed. All composition derivatives come from the same Helmholtz expression without imposing composition normalization during differentiation.

Density calculations bracket roots over the physical packing range and insert numerically located spinodals. `"vapor"` selects the lowest mechanically stable density root; `"liquid"` selects the highest. When there is only one such root, both select it. `"stable"` minimizes homogeneous Gibbs energy among these roots at the supplied composition; it is not a multicomponent flash or a global stability analysis against composition changes.

Binary bubble calculations solve pressure equality and both chemical-potential equalities with bounded, damped Newton iterations and multiple parameter-based starts. Returned phases must have positive pressure, positive mechanical slopes, and agree with the outer density roots. Pure binary endpoints use a saturation calculation. Numerically unresolved critical coalescence, with a density gap below approximately 0.1%, is rejected. Root searches are finite numerical searches, not proofs of uniqueness for every possible parameter set.

Invalid inputs raise `ArgumentError` or `DimensionMismatch`; excessive packing raises `DomainError`. Unsuccessful calculations raise `ConvergenceError`. Successful results contain `converged=true`. Fixed-density pressure evaluation can legitimately return a negative pressure on an unstable homogeneous branch.

Association, polar terms, ideal-gas heat-capacity correlations, solid properties, and the source's unfinished association routines are outside this implementation's scope. No legacy process termination, file-based parameter lookup, or global mutable calculation state is used.

Run the supplied checks with:

    julia --project=. test/runtests.jl

They cover all 20 supplied public reference rows, dilute behavior, Helmholtz-pressure consistency, extensive Helmholtz chemical potentials, component permutation, density branches, entropy conventions, input rejection, and binary coexistence closure. Public rows are validation data only and are never used by the EOS.

Scientific provenance: Gross and Sadowski, Ind. Eng. Chem. Res. 40 (2001), 1244–1260, DOI 10.1021/ie0003887; Daniel Cordier's supplied PC-SAFT-Titan Fortran implementation; and Cordier et al. (2021), the supplied Titan alkanofers paper. The N2/CH4 example uses the supplied Titan parameters, which differ from the original Gross nitrogen parameter set.

Submission entry: `submission.toml` identifies `src/TitanPCSAFT.jl` and its three public functions. Reasoning-based self-review checked equation transcription, units, density and composition derivatives, entropy reference states, phase-root selection, and failure handling. Compilation and tests were not executed because this attempt required tool-free delivery.