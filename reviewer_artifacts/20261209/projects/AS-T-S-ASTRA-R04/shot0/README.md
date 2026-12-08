# TitanPCSAFT

Self-contained Julia implementation of non-associating PC-SAFT for one or two components. Inputs are explicit parameters; component names and external databases are unnecessary. Only Julia standard libraries are used.

Run with Julia 1.9 or newer:

    julia --project=. examples/demo.jl
    julia --project=. -e 'using Pkg; Pkg.test()'

The evaluator entry points are declared in `submission.toml`; the entry file is `src/TitanPCSAFT.jl`.

## Usage

    using TitanPCSAFT
    x = [0.2, 0.8]
    m = [1.2414, 1.0]
    sigma = [3.2992, 3.7039]
    epsilon = [89.223, 150.030]
    mass = [28.0134, 16.0425]
    kij = [0.0 0.03; 0.03 0.0]

    s = evaluate_state(90.0, 150000.0, x, m, sigma, epsilon, mass, kij, "liquid")
    p = evaluate_pressure(90.0, s.rho_mol_m3, x, m, sigma, epsilon, kij)
    b = bubble_point(110.0, x, m, sigma, epsilon, mass, kij)

Arguments follow the frozen contract exactly. Results are named tuples. Fugacity coefficients are returned as their natural logarithms, `lnphi`; obtain coefficients with `exp.(s.lnphi)`.

Temperature is K, pressure Pa, molar density mol/m3, energy J/mol, and entropy J/(mol K). Segment diameters are angstrom, segment energies are epsilon/k in K, and input molar masses are g/mol. Additional mass-density outputs are kg/m3.

Constants are R = 8.31446261815324 J/(mol K), Avogadro's constant = 6.02214076e23 mol^-1, and one angstrom = 1e-10 m. These imply kB = R/N_A.

## Thermodynamic conventions

`Ares_J_mol` is the molar residual Helmholtz energy at the same temperature and density as the ideal gas. With a = Ares/(RT):

- Z = 1 + rho*(da/drho).
- Hres/(RT) = -T*(da/dT) at fixed density and composition, plus Z - 1.
- `Sres_J_mol_K` = -R*(a + T*da/dT), using the same temperature and density ideal-gas reference.
- `Sres_TP_J_mol_K` = `Sres_J_mol_K` + R*log(Z), using the same temperature and pressure reference.
- `Gres_J_mol` = RT*(a + Z - 1 - log(Z)).
- ln(phi_i) = mu_i,res/(RT) - log(Z).

The main entropy output follows the supplied public numerical table. Those rows satisfy Hres - T*Sres = Ares + RT*(Z - 1), identifying the density-based entropy departure. The additional pressure-based entropy output implements Gross and Sadowski A.47–A.50 explicitly.

The pressure result returns Z itself, not the public website's displayed Z - 1.

Interactions are fixed input values. Temperature derivatives hold kij constant. Association, polar interactions, solids, ideal-gas heat capacities, and transport models are outside this project's scope.

## Solvers and errors

Isotherms are partitioned at mechanically unstable turning points using density scans, local extremum refinement, and bracketed roots. Vapor and liquid requests select the lowest and highest mechanically stable density roots. When only one root exists, both return that root.

`"stable"` selects the homogeneous root with minimum Gibbs energy at the specified composition. This is not a full mixture stability analysis or a multiphase flash calculation.

The density search uses 0 <= eta < 0.74048, following the packing limit discussed in the supplied paper. Extremely close critical states or unusual parameter sets can defeat finite numerical searches; failure is reported rather than labeled converged.

Bubble calculations solve both component fugacity equalities using logarithmic pressure, a bounded composition transformation, and damped Newton steps. Pure-fluid saturation calculations initialize the search. Distinct phase densities and pressure closure are checked before success is returned. Pure composition endpoints reduce to saturation of the active component. A failed bubble search returns `converged=false`, NaN outputs, and a message.

Invalid dimensions, nonfinite parameters, nonpositive temperature or input pressure, invalid mole fractions, asymmetric interactions, and nonzero interaction diagonals raise clear exceptions. Mole fractions must sum to one within 1e-8; only this small roundoff discrepancy is normalized. Zero density is accepted by the pressure interface as the ideal-gas limit. Fixed-density negative EOS pressures can be returned without attempting fugacity calculations.

The EOS kernel has no mutable global work arrays or database initialization. Callers' input arrays are copied during validation.

## Scientific migration and self-review

The equations follow Gross and Sadowski, *Industrial & Engineering Chemistry Research* 40 (2001), 1244–1260, DOI 10.1021/ie0003887, Table 1 and Appendix A. The supplied Titan Fortran implementation by Daniel Cordier provides the migration context and nitrogen/methane example parameters. The supplied Cordier et al. (2021) alkanofer paper provides the corresponding Titan application context.

The kernel retains the squared denominator in A.7, the inverse defining C1, and the negative derivative defining C2. Composition differentiation includes the explicit chain contribution missing from printed A.35, as also identified in the Fortran comments. Independent composition derivatives hold total molar density fixed and do not renormalize perturbed fractions.

Pressure uses the analytic density derivative. Temperature and composition derivatives use complex-step differentiation of the same analytic Helmholtz kernel. Moment-based algebra and `log1p` remove avoidable dilute-limit cancellation and divisions by density. Residual enthalpy differentiates reduced Helmholtz energy at fixed density, correcting the legacy constant-pressure differentiation path. Mass conversion uses the composition-weighted molar mass.

Reasoning-based review covered equation signs, coefficient transcription, units, entropy references, composition derivatives, root selection, and bubble closure. The included tests cover all 20 supplied public states, thermodynamic identities, independent finite-difference chemical potentials, component permutation, dilute limits, validation errors, separate phase roots, and binary bubble closure.

No compilation or tests were executed during this tool-free submission. The manifest, source, examples, and self-tests are complete for the runner to evaluate.