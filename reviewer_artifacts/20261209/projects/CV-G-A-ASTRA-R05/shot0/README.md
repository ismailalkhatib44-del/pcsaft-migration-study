# PCSAFT

A self-contained Julia implementation of the non-associating Gross–Sadowski
PC-SAFT equation for one or two explicitly parameterized components. Only Julia
standard libraries are used. No parameter database, external executable,
network service, or thermodynamic library is required.

The interoperability manifest is `submission.toml`; its entry file is
`src/PCSAFT.jl`, defining module `PCSAFT`.

Run Julia from this directory with `julia --project=.` and use:

    using PCSAFT
    x = [0.5, 0.5]
    m = [1.2414, 1.0]
    sigma = [3.2992, 3.7039]
    epsilon = [89.223, 150.03]
    masses = [28.0134, 16.0425]
    kij = [0.0 0.03; 0.03 0.0]

    state = evaluate_state(298.15, 2.0e6, x, m, sigma, epsilon,
                           masses, kij, "stable")
    pressure = evaluate_pressure(298.15, state.rho_mol_m3, x,
                                 m, sigma, epsilon, kij)
    bubble = bubble_point(110.0, [0.2, 0.8], m, sigma, epsilon,
                          masses, kij)

The manifest can also be loaded directly using `include("src/PCSAFT.jl")`
followed by `using .PCSAFT`.

## Units and references

Inputs use K, Pa, and mol/m3. Segment diameters are in angstrom and energy
parameters are epsilon/k in K. Molar masses are in g/mol, as required by the
contract. Mass-density output is kg/m3; energies are J/mol and entropies
J/(mol K). Returned `Z` is the full compressibility factor, including one.

Constants are R = 8.31446261815324 J/(mol K),
Avogadro's constant = 6.02214076e23 mol^-1, and k = R/Avogadro.
Internal number density is molecules/angstrom^3.

The disclosed public entropy values use an ideal gas at the same temperature
and density:

    Sres_J_mol_K = -R * (a + T * da/dT)

Here a = Ares/(RT), with the derivative at fixed density and composition.
This is distinguishable from the pressure-reference entropy in paper Eq. A.48.
For example, the supplied dense methane row is consistent with
(Hres - Ares - RT*(Z-1))/T. Both conventions are available:

    Sres_TP_J_mol_K = Sres_J_mol_K + R * log(Z)
    Gres_J_mol = Hres_J_mol - T * Sres_TP_J_mol_K

Ares uses the same-density ideal-gas reference. Hres uses the ideal-gas
enthalpy at the same temperature. Fugacity coefficients use the conventional
pressure reference.

## Numerical behavior

Compositions must be nonnegative and sum to one within 1e-8; only roundoff is
normalized. Dimensions, finite values, positive physical parameters, and
symmetric zero-diagonal interaction matrices are checked. Invalid inputs raise
clear errors. Numerical failures return `converged=false`; check this field
before using results.

The implementation uses the supplied Fortran's full-precision dispersion
coefficients and the paper's mixing rules. Helmholtz energy and analytical
pressure are evaluated independently. Complex-step derivatives of the
Helmholtz expression provide caloric properties and unconstrained composition
derivatives for fugacity. Composition differentiation holds molecular density
fixed and includes the explicit chain-composition term.

Density solving locates mechanical extrema, brackets roots on increasing
pressure branches, and refines them by bisection. `"vapor"` selects the lowest
mechanically stable density; `"liquid"` selects the highest. If only one root
exists, both select it. `"stable"` chooses the smallest Gibbs energy among
homogeneous roots at the specified composition. It does not perform a mixture
flash or test global stability against composition changes.

Bubble calculations enforce pressure equality and both component fugacity
equalities. They use multiple estimates derived from liquid fugacities and
safeguarded Newton iteration in log-pressure and vapor-composition logit.
Endpoint compositions use pure-fluid saturation. Trivial homogeneous solutions
are rejected. Strongly nonideal systems can have multiple phase boundaries;
the routine returns the first admissible vapor–liquid solution found, without
asserting global stability against liquid–liquid separation.

The fluid domain is restricted to packing fractions below pi/(3*sqrt(2)).
Fixed-density evaluation accepts zero density and can report negative pressure
or mechanical instability. Very near criticality, the finite extrema search
and minimum phase separation can cause a reported nonconvergence. Association,
explicit polar terms, solids, and ideal-gas heat-capacity models are outside
scope.

## Migration review and checks

Scientific reference: Gross and Sadowski, Industrial & Engineering Chemistry
Research 40 (2001), 1244–1260, DOI 10.1021/ie0003887, supplied with the task.

The implementation preserves the EOS rather than the unsafe standalone
Fortran driver. It removes COMMON blocks, fixed component-array capacity,
uninitialized caloric outputs, ambiguous density variables, and unrestricted
Newton density iteration. The documented missing inverse in printed Eq. A.11
is corrected. Differentiating the Helmholtz expression includes the explicit
chain derivative omitted from printed Eq. A.35.

Reasoning-based review covered coefficient transcription, angstrom/SI
conversion, the ideal-density limit, pure-fluid hard-sphere reduction,
fixed-density temperature/composition differentiation, pressure derivatives,
Gibbs/entropy identities, branch selection, and rejection of trivial bubble
solutions.

Executable checks are provided in `test/runtests.jl`: all 20 disclosed
homogeneous states, six fugacity rows, nine bubble points, thermodynamic
identities, component permutation, input rejection, and zero-density limits.
Run `julia --project=. test/runtests.jl` or `julia --project=. -e 'using Pkg; Pkg.test()'`.

No compilation or tests were executed during this tool-free submission.
The reasoning review and supplied runnable checks are not claims of measured
test results.