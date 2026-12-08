# PCSAFT

Self-contained Julia implementation of the non-associating Gross–Sadowski
PC-SAFT equation of state for one or two explicitly parameterized components.
Only the Julia standard library is required.

The interoperability manifest is `submission.toml`; its entry file is
`src/PCSAFT.jl`, defining module `PCSAFT`.

## Usage

Run Julia from the project directory:

    julia --project=.

Then:

    using PCSAFT

    m = [1.0000, 2.0020]
    sigma = [3.7039, 3.6184]
    epsilon = [150.030, 208.110]
    masses = [16.0425, 44.0956]
    kij = zeros(2, 2)
    x = [0.4, 0.6]

    s = evaluate_state(
        423.15, 2.0e6, x, m, sigma, epsilon, masses, kij, "stable"
    )

    p = evaluate_pressure(
        423.15, s.rho_mol_m3, x, m, sigma, epsilon, kij
    )

    println(s.rho_mol_m3, " mol/m3")
    println(s.lnphi)

A binary bubble calculation:

    b = bubble_point(
        300.0,
        [0.4, 0.6],
        [2.0020, 3.0576],
        [3.6184, 3.7983],
        [208.110, 236.770],
        [44.0956, 86.1754],
        zeros(2, 2)
    )
    if b.converged
        println(b.P_Pa, " Pa; vapor composition = ", b.y_vapor)
    else
        println(b.message)
    end

The source can also be loaded directly with
`include("src/PCSAFT.jl"); using .PCSAFT`.

## Inputs and conventions

- Temperature: K; pressure: Pa.
- Molar density: mol/m3; mass density: kg/m3.
- Segment number `m`: positive, dimensionless.
- `sigma_A`: positive segment diameter in angstrom.
- `epsilon_K`: epsilon/k in K; nonnegative. Zero permits testing the
  repulsive limiting model.
- `molar_mass_g_mol`: positive molar masses in g/mol, as required by the
  contract's explicitly named input.
- Mole fractions: nonnegative vectors summing to one within 1e-8.
  Accepted roundoff in their sum is normalized internally.
- `kij`: finite symmetric matrix with zero diagonal, in component order.
  It is temperature independent.
- Energies: J/mol; entropy: J/(mol K).

Constants are R = 8.31446261815324 J/(mol K) and
N_A = 6.02214076e23 mol^-1. Molecular number density in angstrom^-3 is
molar density times N_A times 1e-30. Boltzmann's constant, if needed, is R/N_A.

`Z` includes the ideal-gas contribution. `Ares_J_mol` is residual Helmholtz
energy relative to an ideal gas at the same temperature and density.
`Sres_J_mol_K` uses that same-temperature, same-density ideal-gas reference,
matching the supplied public entropy column. The additional
`Sres_TP_J_mol_K` uses the same-temperature, same-pressure ideal-gas reference
of Appendix A.48. Enthalpy and Gibbs energy follow A.46 and A.50.

With `a = Ares/(R*T)` and `aT = (da/dT)` at fixed density and composition:

    Sres_J_mol_K    = R*(-T*aT - a)
    Sres_TP_J_mol_K = Sres_J_mol_K + R*log(Z)
    Hres_J_mol     = R*T*(-T*aT + Z - 1)
    Gres_J_mol     = Hres_J_mol - T*Sres_TP_J_mol_K

Equivalently, the same-density entropy obeys:

    T*Sres_J_mol_K = Hres_J_mol - R*T*(Z - 1) - Ares_J_mol

The state function returns logarithmic fugacity coefficients as `lnphi`.
This avoids overflow and loss of useful information from extremely small
fugacity coefficients. It also returns mass density, residual Gibbs energy,
packing fraction, pressure residual, and the enumerated density roots.

## Numerical implementation

The implementation follows the supplied 2001 paper, especially
A.3–A.19, A.22, A.32–A.33, and A.46–A.50. It retains the more precise
dispersion constants in the supplied Fortran routine. Segment diameters,
Lorentz–Berthelot mixing rules, and both dispersion orders are parameterized;
no fluid names or reference cases occur in the implementation.

One residual Helmholtz function supplies density, temperature, and
independent composition derivatives through a small internal second-order
forward differentiation type. Temperature derivatives hold density fixed.
Composition derivatives include the explicit chain term and are projected
according to A.33. Density factors in the hard-sphere Helmholtz expression
are cancelled analytically, and log1p is used to retain dilute-limit accuracy.

The reciprocal correction to A.11 stated in the Fortran documentation is
included. Deriving the properties from Helmholtz energy also avoids
propagating the missing explicit composition term in printed A.35 and the
incorrect superscript on the left side of A.38.

Density searches isolate spinodals, refine narrow derivative extrema, and
solve on increasing-pressure intervals with safeguarded Newton iteration.
Packing fractions above close packing, pi/(3*sqrt(2)), are excluded.
`"vapor"` selects the smallest mechanically stable root; `"liquid"` selects
the largest. With one root, both select that root. `"stable"` selects the
minimum Gibbs energy among homogeneous roots at the specified composition.
It does not perform a global mixture flash or tangent-plane stability test.

Binary bubbles solve pressure equality and both chemical-potential
equalities simultaneously in logarithmic density and vapor-composition
variables. Multiple starts, bounded steps, and backtracking are used.
Solutions are checked against independently enumerated liquid and vapor
density roots. Coincident homogeneous solutions are rejected. Pure fluids
and binary composition endpoints use bracketed saturation calculations.

Invalid inputs raise clear exceptions. A failed state or density solve raises
`ConvergenceError`; an unsuccessful bubble solve returns `converged=false`,
NaN scalar results, an empty vapor-composition vector, and a diagnostic.
Finite search resolution and floating-point conditioning can prevent
convergence very close to a critical point or at extreme parameter values.
A failed bubble calculation does not prove the absence of phase coexistence.

## Bounded repair

The disclosed failures identify an entropy reference-state mismatch.
Their differences are consistent, within public display precision, with
the R*log(Z) conversion in A.47. The public entropy column represents
Sres(T,v), while the prior required output returned Sres(T,P).

The repair removes R*log(Z) from `Sres_J_mol_K` and preserves the pressure
reference explicitly as `Sres_TP_J_mol_K`. This is a general thermodynamic
reference conversion, with no fitted or case-specific adjustment.
The EOS, derivatives, density searches, fugacity coefficients, and bubble
solver are unchanged. Tests now include all 20 public entropy values and
check both entropy reference conventions.

## Self-checks and delivery status

Run the included checks with:

    julia --project=. test/runtests.jl

They cover all 20 public density, energy, and entropy rows; the hard-sphere
and zero-density limits; independent finite-difference thermodynamic
identities; fugacity derivatives; component permutation; pure-component
endpoints; pure saturation; binary bubble equilibrium; and invalid inputs.

The repair was reviewed algebraically against A.47–A.50 and the disclosed
entropy differences. No tools, compilation, or tests were executed during
this bounded tool-free repair. The included tests are executable checks
for the runner, not a claim of observed passes.

Scientific source: J. Gross and G. Sadowski, “Perturbed-Chain SAFT: An Equation
of State Based on a Perturbation Theory for Chain Molecules,” Industrial &
Engineering Chemistry Research 40 (2001), 1244–1260,
DOI 10.1021/ie0003887; and the supplied Joachim Gross Fortran reference source.