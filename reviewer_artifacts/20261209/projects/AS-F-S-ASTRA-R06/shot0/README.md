# PCSAFT

Self-contained Julia implementation of the non-associating PC-SAFT equation
of Gross and Sadowski, Industrial & Engineering Chemistry Research 40
(2001), 1244–1260, DOI 10.1021/ie0003887. Supports one- and two-component
homogeneous states and binary isothermal bubble points using explicit parameters.
Only Julia standard libraries are used.

## Loading and examples

From the project directory:

    julia --project=.

Then:

    using PCSAFT
    m = [1.0]
    sigma = [3.7039]
    epsilon = [150.03]
    mass = [16.0425]
    kij = zeros(1, 1)

    state = evaluate_state(298.15, 1e6, [1.0], m, sigma, epsilon,
                           mass, kij, "stable")
    @assert state.converged
    state.rho_mol_m3
    state.lnphi

    fixed = evaluate_pressure(298.15, state.rho_mol_m3,
                              [1.0], m, sigma, epsilon, kij)

Binary propane/hexane example:

    m = [2.0020, 3.0576]
    sigma = [3.6184, 3.7983]
    epsilon = [208.11, 236.77]
    mass = [44.0956, 86.1754]
    kij = zeros(2, 2)
    bubble = bubble_point(330.0, [0.5, 0.5], m, sigma, epsilon, mass, kij)
    @assert bubble.converged
    bubble.P_Pa
    bubble.y_vapor

The source can also be loaded directly with:

    include("src/PCSAFT.jl")
    using .PCSAFT

## Interface and units

The exact discovery interface is specified in `submission.toml`.
All functions return named tuples.

- Temperature: K.
- Pressure: Pa.
- Molar density: mol/m3.
- Molar mass input: g/mol.
- Segment diameter input `sigma_A`: angstrom.
- Energy parameter input `epsilon_K`: epsilon/k in K.
- `m`: positive segment number, including positive values below one.
- `x`: nonnegative mole fractions summing to one.
- `kij`: finite symmetric matrix with zero diagonal.
- Energies: J/mol; entropy: J/(mol K).
- `lnphi`: natural logarithms of component fugacity coefficients.
- `Z`: full compressibility factor, including its ideal-gas contribution.

Composition roundoff within 1e-8 is normalized. Larger normalization errors,
invalid dimensions, nonpositive temperature or input pressure, and invalid
parameters raise descriptive exceptions. Fixed-density calculations accept zero
density and reject negative density or packing fractions at or above
pi/(3 sqrt(2)).

Constants are R = 8.31446261815324 J/(mol K) and
N_A = 6.02214076e23 mol^-1. The implied Boltzmann constant is
1.380649e-23 J/K. Internally, number density in angstrom^-3 is
rho_mol_m3 * N_A * 1e-30.

Molar masses affect only the additional mass-density output. They do not enter
the EOS or equilibrium equations.

## Thermodynamic conventions

Let a = Ares/(RT), with derivatives taken at fixed molar density and composition.

    Z = 1 + rho * da/drho
    Ares = R*T*a
    Hres = R*T*(-T*da/dT + Z - 1)
    Sres(T,rho) = R*(-a - T*da/dT)
    Sres(T,P) = Sres(T,rho) + R*log(Z)

The supplied public table's entropy values use the same-temperature,
same-density ideal-gas reference. Accordingly, the required `Sres_J_mol_K`
returns Sres(T,rho). The additional `Sres_TP_J_mol_K` returns the pressure-based
departure entropy in Appendix A.48. This distinction is observable, especially
for dense states.

The additional `Gres_J_mol` uses the same-temperature, same-pressure ideal-gas
reference:

    Gres = R*T*(a + Z - 1 - log(Z))
    Gres = Hres - T*Sres(T,P)
    sum(x .* lnphi) = Gres/(R*T)

Composition differentiation treats mole fractions as independent variables
before applying the chemical-potential identity A.33. Differentiation of the
full Helmholtz expression retains the direct chain-weight derivative
-(m_k-1)*log(g_kk), absent from the printed A.35. The dispersion derivative
comes from A.10; the hard-sphere label printed on A.38 is not used.

## Numerical methods and interpretation

Hard-chain and dispersion energies follow Appendix A.4–A.19 and Table 1.
The hard-sphere energy is algebraically rewritten using diameter-moment ratios
to avoid zero-density divisions. Logarithms use `log1p` where appropriate.

A small internal forward-mode differentiation implementation provides temperature,
density, and unconstrained composition derivatives of Helmholtz energy.
The pressure expression A.24–A.31 is implemented separately, providing a useful
independent consistency check.

The density solver locates spinodals using a combined logarithmic and linear
packing-fraction grid, refines local slope minima, and solves pressure on
mechanically stable intervals using safeguarded Newton iteration.

- `"vapor"` selects the lowest stable density root.
- `"liquid"` selects the highest stable density root.
- `"stable"` selects the root with the lowest molar Gibbs energy at the supplied
  composition.

If only one stable root exists, all three requests select that root.
Here “stable” compares homogeneous density roots at fixed composition; it does
not perform global mixture phase-stability analysis.

The binary bubble solver solves equal pressure and both component chemical
potentials in logarithmic densities and vapor-composition coordinates. Pure
saturation calculations provide initial estimates; supercritical extrapolations
are used only as guesses. Multiple additional guesses are available.
Final acceptance checks pressure, component fugacity equality, positive
compressibilities, mechanical stability, distinct densities, and the extreme
liquid/vapor density branches. Pure composition endpoints use pure saturation.

Every numerical solver is bounded. Failure returns `converged=false` with a
message and NaN property fields. Always inspect `converged`. No equilibrium
value is returned solely from an initial estimate. Near-critical coexistence
with density ratios within 1.0001 is deliberately not certified; exceptionally
narrow loops, extreme parameter magnitudes, or very small coexistence pressures
may also fail to resolve in Float64.

Fixed-density evaluation returns the homogeneous EOS even when its calculated
pressure is negative or the state is mechanically unstable. Its `converged`
flag certifies finite evaluation, not phase stability.

Association, explicit polar terms, temperature-dependent kij, critical-point
calculations, and global liquid-liquid or multiphase stability analysis are
outside this implementation's scope.

## Self-checks and delivery note

Run the supplied tests with:

    julia --project=. test/runtests.jl

The tests contain all 20 public reference states, pressure inversion,
thermodynamic identities, finite-difference derivative checks, component
permutation, zero-density and pure-composition limits, invalid-input checks,
and bubble-point fugacity equality. Public rows appear only in the tests;
the implementation contains no compound-name or case-identifier dispatch.

Manifest: `submission.toml`.
Entry file: `src/PCSAFT.jl`.
Reasoning-based review covered coefficient transcription, SI conversions,
zero-density behavior, independent composition derivatives, entropy reference
conventions, and rejection of identical-phase bubble solutions.

No tools, compilation, or tests were executed during this frozen tool-free
submission. The included tests are executable checks, not claimed passing results.