# TitanPCSAFT

Self-contained Julia implementation of non-associating PC-SAFT for pure
fluids and binary mixtures, using explicit parameters and Julia standard
libraries. Requires Julia 1.9 or later.

From the project directory:

    julia --project=. examples/titan.jl
    julia --project=. test/runtests.jl

Interactive example:

    using TitanPCSAFT
    m = [1.2414, 1.0]
    sigma = [3.2992, 3.7039]
    epsilon = [89.223, 150.030]
    mass = [28.0134, 16.0425]
    kij = [0.0 0.03; 0.03 0.0]
    x = [0.2, 0.8]

    state = evaluate_state(90.0, 150000.0, x, m, sigma, epsilon,
                           mass, kij, "liquid")
    pressure = evaluate_pressure(90.0, state.rho_mol_m3,
                                  x, m, sigma, epsilon, kij)
    bubble = bubble_point(110.0, x, m, sigma, epsilon, mass, kij)

Always inspect `converged` before using a result.

## Interface and units

The discovery manifest is `submission.toml`; the entry file is
`src/TitanPCSAFT.jl`, defining module `TitanPCSAFT`.

All vectors use the same component order. Inputs are temperature in K,
pressure in Pa, molar density in mol/m³, segment number `m`, segment
diameter `sigma_A` in angstrom, segment energy divided by Boltzmann's
constant `epsilon_K` in K, and molar mass in g/mol. Molar masses follow the
contract's explicitly named g/mol argument and are converted internally
for the additional mass-density output.

`kij` must be finite, symmetric, and have zero diagonal. It is treated as
constant with respect to temperature. Mole fractions must be nonnegative
and sum to one within 1e-8; only this small normalization discrepancy is
removed. Inputs are copied, never modified.

The state function returns all contracted outputs, `lnphi`,
`mu_res_over_RT`, `rho_kg_m3`, `eta`, calculated `P_Pa`, and a status string.
Natural logarithms are used throughout.

The pressure function accepts zero density and returns the exact vacuum
limit. It also permits negative calculated pressure on mathematical
homogeneous isotherms. It rejects negative density and packing fractions
at or above π/(3√2). The state function requires positive imposed pressure.

The bubble function requires two component slots, including at pure
composition endpoints. It returns pressure, normalized vapor composition,
both molar densities, and convergence status. Interior solutions also
include both log fugacity coefficient vectors and the equilibrium residual.

Invalid inputs raise descriptive exceptions. An unsuccessful equilibrium
search returns `converged=false` and NaN outputs, or a clear numerical
exception if the EOS itself cannot be evaluated.

## Thermodynamic conventions

The core computes reduced residual Helmholtz energy
`a = Ares/(R*T)` and the total compressibility factor `Z`.
The public reference column described as “Compressibility factor” is
`Z-1`; this implementation returns `Z`.

Temperature derivatives hold total molar density and composition fixed:

    Ares = R*T*a
    Hres = R*T*(-T*da/dT + Z - 1)
    Sres = -R*(a + T*da/dT)
    lnphi_i = mu_res_i/(R*T) - log(Z)

`Sres_J_mol_K` uses the same-temperature, same-density ideal-gas
reference, as represented by the supplied public numbers. For example,
those numbers satisfy `Hres = Ares + T*Sres + R*T*(Z-1)` to their displayed
precision. The additional `Sres_PT_J_mol_K` uses the same-pressure
reference of Gross–Sadowski Appendix A.48:

    Sres_PT = Sres + R*log(Z)

This distinction is necessary when comparing residual entropy tables.

Constants are `R = 8.31446261815324 J/(mol K)`,
`N_A = 6.02214076e23 mol⁻¹`, and one cubic angstrom = `1e-30 m³`.
Equivalently, Boltzmann's constant is `R/N_A`. Pressure consistently uses
the specified gas constant rather than the legacy rounded constants.

## Numerical approach and scope

Hard-chain and dispersion terms use Gross and Sadowski (2001), Table 1
and Appendix A. Lorentz–Berthelot combining rules are applied with
`epsilon_ij/k = sqrt(epsilon_i/k * epsilon_j/k)*(1-kij)`.

Pressure uses the explicit analytic density derivative. Temperature and
independent composition derivatives use a complex-step evaluation of the
same analytic Helmholtz kernel. No finite-difference thermodynamic
derivatives or external automatic-differentiation package are required.
The bubble Newton Jacobian alone uses central differences of its residuals.

Density inversion locates spinodals on a logarithmic and uniform packing
fraction grid and brackets roots on the resulting intervals. Vapor and
liquid requests select the lowest and highest mechanically stable roots.
When only one such root exists, both requests return that root. Stable
selects minimum molar Gibbs energy among homogeneous roots at the given
composition; it is not a global mixture flash or composition-stability
analysis.

Bubble calculations solve pressure and component chemical-potential
equalities together using damped Newton iterations and several parameter
based initial estimates. Successful results must have distinct packing
fractions, positive pressures, mechanical stability, fugacity equality,
and agreement with the liquid and vapor density branches. Endpoint
calculations use pure-fluid saturation.

Finite grid resolution can miss extremely narrow spinodal intervals.
Near criticality, vanishing phase separation makes bubble calculations
ill-conditioned; a failed search does not prove that equilibrium is
absent. The implementation does not model association, polar interactions,
solids, heat capacities, sound speeds, or the full Titan transport model.

## Migration review and validation

Scientific provenance: Daniel Cordier's supplied Titan Fortran 2008
implementation and examples; Gross and Sadowski, *Industrial & Engineering
Chemistry Research* 40 (2001), 1244–1260,
DOI 10.1021/ie0003887; and the supplied Cordier et al. (2021) alkanofer
paper. The example uses the supplied Titan N2/CH4 parameters and kij=0.03.

Reasoning-based review checked:

- Table 1 coefficient signs, mixture sums, and angstrom/SI conversions.
- The squared denominator in the contact function, following A.7.
- The reciprocal in C1 and the negative sign in its density derivative.
- The chain composition derivative, including the explicit derivative
  of `x_i*(m_i-1)*log(g_ii)` omitted from printed A.35.
- Fixed-density temperature differentiation of reduced Helmholtz energy
  for enthalpy, correcting the legacy PT caloric differentiation.
- Composition-weighted mass density, trace compositions, and the
  zero-density limit.
- Exclusion of unstable roots and identical-phase bubble solutions.
- Separation of the public entropy convention from the PT convention.

The new project replaces duplicated EOS routines and saved mutable state
with one kernel. Fortran console utilities, database parsing, unfinished
association code, and empirical ideal-gas/solid heat-capacity routines are
outside the contracted scope and are not dependencies.

`test/runtests.jl` includes all 20 frozen public rows, pressure closure,
independent finite-difference thermodynamic identities, component
permutation, dilute limits, input rejection, Titan density branches, and
binary fugacity equality. Reference data appear only in tests.

No compilation or tests were executed during this tool-free submission.
The checks described above were reasoning-based; the included tests are
provided for execution after artifact extraction.