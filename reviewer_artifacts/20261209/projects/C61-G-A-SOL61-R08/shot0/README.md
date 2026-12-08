# PCSAFT

Self-contained Julia implementation of the non-associating Gross–Sadowski
2001 PC-SAFT model for one or two components. Component parameters are
explicit inputs. No component-name database, external package, executable,
or thermodynamic lookup table is used.

The interoperability manifest is `submission.toml`; its entry file is
`src/PCSAFT.jl`, defining module `PCSAFT`.

Run Julia with this project active:

    julia --project=.

Then load and evaluate a methane state:

    using PCSAFT
    m = [1.0]
    sigma = [3.7039]
    epsilon = [150.03]
    mass = [16.0425]
    kij = zeros(1, 1)
    state = evaluate_state(298.15, 1.0e6, [1.0],
                           m, sigma, epsilon, mass, kij, "stable")

Fixed-density pressure:

    pressure = evaluate_pressure(298.15, 411.07, [1.0],
                                 m, sigma, epsilon, kij)

Binary nitrogen–methane bubble point:

    m = [1.2414, 1.0]
    sigma = [3.2992, 3.7039]
    epsilon = [89.223, 150.03]
    mass = [28.0134, 16.0425]
    kij = [0.0 0.03; 0.03 0.0]
    bubble = bubble_point(110.0, [0.5, 0.5],
                          m, sigma, epsilon, mass, kij)

Check `converged` before using numerical results. Invalid inputs raise
`ArgumentError` or `DomainError`. An unsuccessful state or equilibrium
search returns `converged=false`, a reason, and NaN result fields.

## Inputs and units

Temperature is K; pressure is Pa; molar density is mol/m3. Segment number
`m` is dimensionless, `sigma_A` is angstrom, and `epsilon_K` is epsilon/k
in K. Molar mass is supplied in g/mol. Returned mass density is kg/m3,
energies are J/mol, and entropies are J/(mol K).

All vectors share component order. Mole fractions must be nonnegative and
sum to one within 1e-8; that rounding tolerance is normalized internally.
`kij` must be finite, symmetric, and have zero diagonal. Segment parameters
and molar masses must be finite and positive.

Constants are R = 8.31446261815324 J/(mol K), Avogadro's constant
6.02214076e23 mol^-1, and kB = R/NA. Internally, number density is expressed
in angstrom^-3, with number_density = molar_density * NA * 1e-30.
The segment packing limit is pi/(3 sqrt(2)).

## Thermodynamic conventions

The implementation returns the total compressibility factor Z, including
the ideal contribution of one. The supplied public display reports Z-1.

`Ares_J_mol` is residual Helmholtz energy at the specified T and density.
`Hres_J_mol` is residual enthalpy.

The supplied public entropy rows use the entropy residual relative to the
ideal gas at the same T and density. Therefore the required
`Sres_J_mol_K` uses that convention:

    Sres(T,rho) = -R * (a + T * da/dT)

Here a = Ares/(R T), and the derivative holds density and composition fixed.
Appendix A instead expresses entropy relative to the ideal gas at the same
T and P. This additional result is returned as `Sres_PT_J_mol_K`:

    Sres(T,P) = Sres(T,rho) + R * log(Z)

`Gres_PT_J_mol` uses the Appendix A pressure convention and satisfies
Gres = Hres - T*Sres_PT. Fugacities satisfy
sum(x .* lnphi) = Gres_PT/(R T).

## Numerical implementation

The Helmholtz formulation follows Appendix A, using the full coefficient
precision in the supplied Fortran source. Lorentz–Berthelot combining
rules and the stated symmetric binary correction are applied.

Pressure and its density derivative are analytic. Density searches split
the isotherm at detected spinodals and use safeguarded Newton iteration
inside brackets. `"vapor"` selects the least dense mechanically stable
root, `"liquid"` the densest, and `"stable"` the homogeneous root with
minimum Gibbs energy. With one admissible root, all three choices select
it. Homogeneous root selection does not perform a mixture stability test
against phase splitting.

A small internal forward differentiation implementation computes
temperature and independent composition derivatives of the same Helmholtz
energy. Mole fractions are differentiated independently before applying
the chemical-potential projection. This also supplies trace-component
fugacity coefficients at compositions containing zero fractions.

Bubble calculations solve both log-fugacity equalities using logarithmic
pressure and a normalized vapor composition. Damping, multiple parameter-
based initial estimates, and distinct-density checks reject the homogeneous
trivial solution. Binary pure endpoints use a scalar saturation search.
No distinct bubble point is reported above the applicable phase boundary.

Finite numerical searches can fail near degenerate critical states or
outside the admissible density range; such failures are explicitly
reported. Association, polar contributions, solid equilibria, and general
flash calculations are outside this project's scope.

## Review and tests

Reasoning-based review checked dimensional conversions, the ideal-gas
limit, coefficient multipliers, unconstrained composition derivatives,
temperature derivatives at fixed density, Gibbs/fugacity identities,
root selection, and equilibrium residuals. Equation A.11's printed
missing reciprocal is corrected, as explicitly documented in the supplied
Fortran source. Legacy common blocks, fixed array limits, uninitialized
caloric outputs, and the standalone driver's inconsistent argument wiring
are replaced by local typed data and explicit return values.

Run the included scientific checks with:

    julia --project=. -e 'using Pkg; Pkg.test()'

The tests cover all 20 public homogeneous states, six public fugacities,
nine public bubble points, independent thermodynamic finite differences,
component permutation, arbitrary explicit parameters, and input rejection.
Reference values occur only in the test file.

This delivery was reviewed by reasoning in the frozen tool-free envelope.
Compilation and numerical tests were not executed during submission.