# PCSAFT

Self-contained Julia implementation of the non-associating Gross–Sadowski
PC-SAFT model for one or two components. It uses explicit parameters and
has no runtime dependencies, compound database, or external calls.

The interoperability manifest is `submission.toml`; its entry file is
`src/PCSAFT.jl`, containing module `PCSAFT`.

## Usage

Start Julia with `julia --project=.` and load `using PCSAFT`. Alternatively,
include `src/PCSAFT.jl` and load `using .PCSAFT`.

Example with nitrogen and methane:

    using PCSAFT
    m = [1.2414, 1.0]
    sigma = [3.2992, 3.7039]
    epsilon = [89.223, 150.03]
    mass = [28.0134, 16.0425]
    kij = [0.0 0.03; 0.03 0.0]
    x = [0.5, 0.5]

    s = evaluate_state(298.15, 8e6, x, m, sigma, epsilon,
                       mass, kij, "stable")
    p = evaluate_pressure(298.15, s.rho_mol_m3, x,
                          m, sigma, epsilon, kij)
    b = bubble_point(110.0, x, m, sigma, epsilon, mass, kij)

Always inspect `converged` before using results. Failed equilibrium searches
return `converged=false`, a reason, and NaN pressure/densities. Invalid input
dimensions, compositions, parameters, or phase names raise clear errors.

All vectors follow component order. Compositions must be nonnegative and
sum to one within 1e-8; accepted roundoff is normalized. Interaction matrices
must be symmetric with zero diagonal, within an absolute tolerance of 1e-12.

## Units and thermodynamic conventions

External units are K, Pa, mol/m³, kg/m³, J/mol, and J/(mol K).
The segment diameter input `sigma_A` is angstrom, the energy input
`epsilon_K` is epsilon/k in K, and molar masses are supplied in g/mol.

Constants are R = 8.31446261815324 J/(mol K) and
N_A = 6.02214076e23 mol⁻¹. Internally k_B = R/N_A, molecular density is
in angstrom⁻³, and its conversion from mol/m³ is N_A × 1e-30.

`Z` is the total compressibility factor P/(rho R T).
`Ares_J_mol` is RT times the reduced residual Helmholtz energy.
`Hres_J_mol` includes the residual pressure-volume contribution.

The supplied public entropy observations use the ideal gas at the same
temperature and density as their reference. Accordingly,
`Sres_J_mol_K = -R(ares + T * dares/dT)` at fixed density and composition.

The additional `Sres_TP_J_mol_K` uses the ideal gas at the same temperature
and pressure, as in paper equations A.47–A.48:

    Sres_TP = Sres_J_mol_K + R * log(Z)
    Gres_J_mol = Hres_J_mol - T * Sres_TP

Both `phi` and `lnphi` are returned. Logarithms are preferable for very
large fugacity coefficients. Molar masses affect mass density only.

## Numerical method and scope

The Helmholtz expression implements the hard-sphere, chain, and dispersion
terms of the supplied 2001 paper. It retains the full-precision supplied
Fortran coefficients and correctly applies the inverse in equation A.11.
All density, temperature, and unconstrained composition derivatives use
a small internal forward differentiation implementation.

Density searches locate spinodals and solve within mechanically stable
pressure intervals using safeguarded Newton iteration and bisection.
Additional minimization of sampled pressure-slope minima helps resolve
closely spaced spinodals.

`"vapor"` selects the lowest-density mechanically stable root and
`"liquid"` the highest. If only one exists, both select that root.
`"stable"` minimizes residual molar Gibbs energy among density roots at the
specified composition; it does not perform a composition-changing flash.

Bubble calculations solve the two component log-fugacity equalities in
log pressure and vapor composition, with branch checks and damped steps.
Pure composition endpoints use a saturation calculation. Successful bubble
results require distinct positive phase densities and small pressure and
fugacity residuals. A supercritical system without a distinct bubble
equilibrium returns failure.

The density domain ends at eta = pi/(3 sqrt(2)), the paper's closest-packing
limit. Fixed-density calculations may return negative pressure for tensile
states; input pressure for homogeneous state calculations must be positive.
Association, electrostatic, and polar terms are outside scope.

## Validation and delivery note

Run the included checks with:

    julia --project=. -e 'using Pkg; Pkg.test()'

The test suite contains the 20 supplied density/caloric observations,
six fugacity observations, nine bubble observations, a pure bubble endpoint,
input validation, an arbitrary explicit-parameter state, component-order
invariance, and independent thermodynamic derivative identities.

This tool-free submission was reviewed by reasoning only. No Julia execution,
compilation, or tests were performed before freezing it. The reasoning review
checked differentiation rules, unit conversions, entropy reference conventions,
coefficient multipliers, composition derivatives, physical root selection,
and equilibrium failure reporting.