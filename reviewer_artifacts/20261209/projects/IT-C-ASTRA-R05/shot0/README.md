# TitanPCSAFT

Self-contained Julia implementation of non-associating PC-SAFT for one or
two components, using explicit parameters and Julia Base only. Julia 1.9
or newer is supported. Association and polar contributions are outside scope.

The interoperability manifest is `submission.toml`; the entry file is
`src/TitanPCSAFT.jl`, defining module `TitanPCSAFT`.

## Usage

Start Julia with `julia --project=.` and enter:

    using TitanPCSAFT

    x = [0.2, 0.8]
    m = [1.2414, 1.0]
    sigma = [3.2992, 3.7039]
    energy = [89.223, 150.030]
    mass = [28.0134, 16.0425]
    kij = [0.0 0.03; 0.03 0.0]

    state = evaluate_state(90.0, 150000.0, x, m, sigma, energy,
                           mass, kij, "liquid")
    pressure = evaluate_pressure(90.0, state.rho_mol_m3,
                                 x, m, sigma, energy, kij)
    bubble = bubble_point(110.0, x, m, sigma, energy, mass, kij)

Run the complete example with:

    julia --project=. examples/titan.jl

All component vectors share the same order. Inputs are temperature in K,
pressure in Pa, molar density in mol/m3, segment diameter in angstrom,
segment energy divided by Boltzmann's constant in K, and molar mass in
g/mol. Outputs use SI, including optional mass density in kg/m3.
Interaction parameters are dimensionless, symmetric, and have zero diagonal.
They are held constant during temperature differentiation.

Compositions must be finite, nonnegative, and sum to one within 1e-10.
Rounding within that tolerance is normalized. Zero fractions are supported.
Segment counts and diameters must be positive; energies may be zero for
the hard-chain limit. Input arrays are copied and never modified.

## Thermodynamic conventions

The implementation uses:

- R = 8.31446261815324 J/(mol K).
- Avogadro constant = 6.02214076e23 mol^-1.
- One angstrom = 1e-10 m.
- Internal number density = molar density times Avogadro constant times 1e-30.
- The full compressibility factor Z, including the ideal-gas contribution 1.

Let a = Ares/(RT), with derivatives at fixed composition. Then:

    Z = 1 + rho * (partial a / partial rho)_T
    Ares = R*T*a
    Sres = -R*(a + T*(partial a / partial T)_rho)
    Hres = R*T*(Z - 1 - T*(partial a / partial T)_rho)

Ares and Sres are departures from the ideal gas at the same temperature,
density and composition. This entropy convention matches the supplied
public table. Entropy departure from an ideal gas at the same temperature
and pressure would instead be Sres + R*log(Z).

`lnphi` contains natural logarithms of fugacity coefficients; component
fugacity is x[i]*P*exp(lnphi[i]). Composition derivatives are taken at fixed
total molar density before applying the chemical-potential projection.

## Numerical behavior

The Helmholtz model retains the supplied hard-sphere, hard-chain and
dispersion expressions, universal coefficients, temperature-dependent
segment diameters, and arithmetic/geometric unlike-pair mixing rules.
Moment-ratio expressions and `log1p` preserve the dilute limit.
Pressure is analytic; thermal and composition derivatives use complex-step
differentiation of the same Helmholtz expression.

Density inversion locates spinodals and brackets roots within monotone
pressure intervals, with safeguarded Newton refinement. `"vapor"` chooses
the lowest mechanically stable density, `"liquid"` the highest, and
`"stable"` the root with minimum Gibbs energy at the specified composition.
If there is only one root, all three choices return it. This homogeneous
root selection is not a global mixture stability analysis or flash.

The bubble solver enforces both component fugacity equalities using
logarithmic pressure and vapor composition odds. Pure saturation and
dimensional EOS scales provide initial guesses; no reference result is
used in calculations. Pure composition endpoints are supported.
Trials that collapse to a homogeneous state are rejected.

Invalid inputs raise descriptive errors. State and pressure numerical
failures raise `ConvergenceError` or `DomainError`. An unsuccessful bubble
search returns `converged=false`, NaN numerical fields and a message.
Check `converged` before consuming bubble results.

The fixed-density interface also evaluates unstable or negative-pressure
EOS states. Density inversion searches packing fractions below 0.9999999.
No finite search guarantees every exotic parameterization. Bubble states
with liquid/vapor density ratios at or below 1.0001 are deliberately
excluded as indistinguishable near-critical phases. Liquid-liquid and
three-phase equilibria are not implemented.

## Verification and provenance

Run the included checks with:

    julia --project=. test/runtests.jl

The test suite contains all 20 supplied public reference states, pressure
round trips, thermodynamic derivative identities, chemical-potential
derivatives, component-order invariance, the Titan liquid/vapor example,
binary bubble fugacity equality, dilute limits, and invalid-input checks.
Reference tolerances account for displayed rounding.

The model equations and coefficients were reviewed against Daniel
Cordier's supplied Titan `mod_pcsaft.f08`, its examples and database slice.
That source attributes the non-associating model to Gross and Sadowski,
Industrial & Engineering Chemistry Research 40 (2001), 1244–1260.
The supplied public table's displayed compressibility quantity is Z-1;
the tests compare against its explicitly derived full Z.

The migration uses the contract's modern constants, fixed-density
Helmholtz temperature derivatives for residual thermodynamics, composition
weighted molar mass, and bracketed phase roots. It does not carry over
the unfinished association routine, database dependency, console library,
or empirical heat-capacity adjustments.

Finalization: a reasoning-based review covered units, coefficient
transcription, dilute limits, thermodynamic identities, derivative
constraints, root selection, input validation and bubble degeneracy.
No compiler or tests were executed in the frozen tool-free attempt.