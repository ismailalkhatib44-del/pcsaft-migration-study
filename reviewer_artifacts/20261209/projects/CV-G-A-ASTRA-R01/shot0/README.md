# PCSAFT

Self-contained Julia implementation of the non-associating Gross–Sadowski
PC-SAFT equation of state for one or two explicitly parameterized components.
Only Julia standard libraries are used. No compound database, reference-state
lookup, network access, or external thermodynamic implementation is required.

The interoperability manifest is `submission.toml`; its entry file is
`src/PCSAFT.jl`, defining module `PCSAFT`.

## Usage

Start Julia with this directory as the active project:

    julia --project=.

Then:

    using PCSAFT

    m = [1.2414, 1.0]
    sigma = [3.2992, 3.7039]
    epsilon = [89.223, 150.03]
    mw = [28.0134, 16.0425]
    kij = [0.0 0.03; 0.03 0.0]

    state = evaluate_state(298.15, 2e6, [0.5,0.5],
                           m, sigma, epsilon, mw, kij, "stable")

    pressure = evaluate_pressure(298.15, state.rho_mol_m3,
                                 [0.5,0.5], m, sigma, epsilon, kij)

    bubble = bubble_point(110.0, [0.2,0.8],
                          m, sigma, epsilon, mw, kij)

All results are named tuples. Check `converged` before using a result.
Bubble failures contain NaN pressure/densities and an explanatory `message`.
A homogeneous density calculation that finds no admissible root throws a clear
error. Invalid input dimensions, compositions, parameters, or phase names
raise errors.

The source can alternatively be loaded with:

    include("src/PCSAFT.jl")
    using .PCSAFT

## Inputs and units

Temperatures are K, pressures Pa, molar densities mol/m³, energies J/mol,
and entropies J/(mol K). Segment diameters `sigma_A` are angstrom;
`epsilon_K` is epsilon/k in K. Molar masses are supplied in g/mol as required
by the interface; returned mass density is kg/m³.

Mole fractions must be finite, nonnegative, and sum to one within 1e-8.
Only rounding discrepancies are normalized. Zero component fractions are
supported. The interaction matrix must be finite, symmetric, and have zero
diagonal. Negative interaction parameters are allowed.

The constants are R = 8.31446261815324 J/(mol K) and
Avogadro's number = 6.02214076e23 mol⁻¹. Boltzmann's constant is R/Avogadro.
Internally, number density is in molecules/angstrom³. The packing domain
ends below pi/(3 sqrt(2)).

## Residual-property conventions

`Z` is the total compressibility factor, including the ideal contribution.
The supplied public display's “compressibility factor” column is Z−1.

`Ares_J_mol` is residual Helmholtz energy relative to an ideal gas at the same
temperature, density, and composition. `Hres_J_mol` is residual enthalpy.

The public reference entropy values use the same-density ideal-gas reference.
Accordingly, the required `Sres_J_mol_K` field is

    Sres(T,rho)/R = -T * (d alpha_res/dT at fixed rho,x) - alpha_res.

The additional `Sres_TP_J_mol_K` field implements the pressure-referenced
entropy in paper equations A.47–A.48:

    Sres(T,P) = Sres(T,rho) + R * log(Z).

This distinction is necessary to reproduce the supplied public entropy values
while also exposing the paper's pressure-reference convention. For example,
the public methane state at 298.15 K and 10 bar lists approximately
−0.2367 J/(mol K); adding R log(0.9813) gives approximately
−0.3936 J/(mol K) for the pressure-referenced quantity.

`Gres_J_mol` uses the same-pressure ideal-gas reference and satisfies

    Gres = Hres - T*Sres_TP = R*T*sum(x .* lnphi).

Both `lnphi` and `phi` are returned. Molar mass affects mass-density conversion,
not the EOS or equilibrium solution.

## Equations and numerical methods

The implementation follows Gross and Sadowski, Industrial & Engineering
Chemistry Research 40 (2001), 1244–1260, DOI 10.1021/ie0003887, particularly
Appendix A, together with the supplied Gross Fortran coefficient precision.

The Helmholtz expression combines the hard-sphere reference, chain formation,
and first- and second-order dispersion terms. Lorentz–Berthelot mixing uses

    sigma_ij = (sigma_i + sigma_j)/2
    epsilon_ij/k = (1-kij)*sqrt(epsilon_i/k)*sqrt(epsilon_j/k).

Pressure is evaluated from the explicit density derivative. A rearrangement
of the hard-sphere expression removes divisions by density, providing the
zero-density limit. Polynomial values and derivatives use Horner evaluation.

Temperature and independent composition derivatives use complex-step
differentiation of the analytic Helmholtz expression. Temperature derivatives
hold molecular density fixed. Composition derivatives do not renormalize the
perturbed composition. This includes the explicit chain-composition term
missing from the printed A.35 expression.

Density solving first locates pressure extrema and then brackets pressure
roots on monotone intervals. Mechanically unstable roots are excluded.
“vapor” selects the lowest stable density; “liquid” selects the highest.
When only one root exists, both select that root. “stable” minimizes Gibbs
energy among these homogeneous roots at the given composition; it is not a
global mixture flash or a liquid–liquid stability analysis.

Binary bubble calculations solve pressure equality and both component
chemical-potential equalities simultaneously. Variables are logarithmic
packing fractions and vapor-composition log odds. EOS-derived initial
estimates, additional starts, damped Newton steps, and line searches are used.
Final verification requires positive pressures, positive mechanical slopes,
normalized vapor composition, distinct phase densities, and small equilibrium
residuals. Pure fluids and binary endpoints use saturation fugacity equality.

A finite scan can miss exceptionally narrow spinodal intervals. Extremely
near-critical phases may be numerically indistinguishable. These calculations
can report failure; convergence is not guaranteed for every mathematical
parameter combination. Association, electrostatic terms, global flash
calculations, and solid phases are outside scope.

## Migration review and checks

The implementation removes COMMON blocks, fixed component-array capacity,
interactive input, and hidden file dependencies. It does not retain the
legacy demonstration driver's argument-order and implicit-typing problems
or its uninitialized caloric outputs.

The A.11 reciprocal correction documented in the Fortran source is included.
Chemical potentials are derived from the Helmholtz function rather than
transcribing the incomplete printed A.35 or the mislabeled A.38.
The public entropy convention and the paper's pressure-referenced entropy
are exposed separately.

A reasoning-based review checked coefficient transcription, density conversion,
the ideal-gas limit, the pressure derivative, independent composition
derivatives, temperature derivative constraints, Gibbs identities, root
selection, and rejection of homogeneous bubble solutions.

The included executable self-checks cover all 20 public density/caloric rows,
six fugacity rows, nine bubble rows, finite-difference thermodynamic
identities, component permutation, zero density, dilute behavior, and input
validation. Run them with:

    julia --project=. test/runtests.jl

Compilation and tests were not run in the frozen tool-free delivery environment.