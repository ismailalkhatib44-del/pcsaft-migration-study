# PCSAFTFrozen

Self-contained Julia implementation of the non-associating Gross–Sadowski
PC-SAFT equation of state for one or two explicitly parameterized components.
Only Julia standard libraries are used. There is no component database,
external executable, or thermodynamic lookup implementation.

Load with Julia 1.9 or later:

    julia --project=.

Then:

    using PCSAFTFrozen

Alternatively, include src/PCSAFTFrozen.jl and use .PCSAFTFrozen.

All three contract entry points are listed in submission.toml.

Inputs use K, Pa, mol/m3, and molar masses in g/mol. Segment diameters
sigma_A are in angstrom; epsilon_K means epsilon/k in K. Outputs use
mol/m3, kg/m3, J/mol, and J/(mol K). Constants are
R = 8.31446261815324 J/(mol K),
N_A = 6.02214076e23 mol^-1, and k_B = R/N_A.
One angstrom cubed is 1e-30 m3.

Example homogeneous methane state:

    s = evaluate_state(
        298.15, 1e6, [1.0], [1.0], [3.7039], [150.03],
        [16.0425], zeros(1, 1), "stable")
    s.converged
    s.rho_mol_m3
    s.Z
    exp.(s.lnphi)

Fixed-density evaluation:

    p = evaluate_pressure(
        298.15, s.rho_mol_m3, [1.0], [1.0], [3.7039],
        [150.03], zeros(1, 1))
    p.P_Pa

Example nitrogen–methane bubble point:

    b = bubble_point(
        110.0, [0.5, 0.5],
        [1.2414, 1.0], [3.2992, 3.7039], [89.223, 150.03],
        [28.0134, 16.0425], [0.0 0.03; 0.03 0.0])
    b.converged
    b.P_Pa
    b.y_vapor

Composition vectors must contain finite, nonnegative mole fractions summing
to one within 1e-8. Accepted rounding differences are normalized. All
parameter vectors must have matching lengths, and m, sigma_A, epsilon_K,
and molar mass must be positive. kij must be finite, symmetric, and have
a zero diagonal. Invalid inputs raise ArgumentError or DimensionMismatch.

For homogeneous states, "vapor" selects the lowest mechanically stable
density root and "liquid" the highest. If there is only one root, both
selectors return it. "stable" selects the lowest residual Gibbs energy
among the detected mechanically stable roots at the supplied composition.
This selection does not perform a mixture stability analysis or flash.

Ares is the residual molar Helmholtz energy at the evaluated T and density.
Hres and Sres are departures from the ideal gas at the same T and P:

    a = Ares/(R*T)
    Hres/(R*T) = -T*(partial a/partial T at fixed density,x) + Z - 1
    Sres/R = -a - T*(partial a/partial T at fixed density,x) + log(Z)
    Gres/(R*T) = a + Z - 1 - log(Z)

The returned Z includes the ideal contribution. The public calculator's
displayed Z-1 must therefore have one added before comparison.

The implementation uses the supplied full precision Fortran coefficients,
temperature-dependent hard diameters, and Lorentz–Berthelot mixing rules.
It preserves the inverse required by the documented correction to equation
A.11. Pressure and its density derivative use analytical expressions.
A local forward differentiator computes temperature and unconstrained
composition derivatives of the same Helmholtz energy. This includes the
explicit composition derivative of the chain term.

Density solving detects isotherm turning points and solves bracketed
pressure roots with safeguarded Newton steps. Bubble solving uses
logarithmic fugacity equalities, bounded vapor composition, independently
solved phase densities, damped Newton steps, and multiple EOS-derived
initial guesses. Pure binary endpoints use a pure-fluid saturation solve.
Successful bubble results require distinct positive phase densities.

Always inspect converged. Failed solves return converged=false, NaN
properties, and a diagnostic message. Fixed-density evaluation can return
negative EOS pressure on an unstable isotherm; its convergence flag only
indicates a finite evaluation. Density above the segment close-packing
domain is rejected. Extremely narrow branches near critical points can
escape the finite turning-point scan, and bubble convergence is not
guaranteed for every parameter set. Association and polar contributions
are outside this project's scope.

The supplied entropy reference rows are not all consistent with the supplied
Ares, Hres, and Z under Appendix A's definitions. For example, PUB-03's
rounded Ares = -46.8815 J/mol, Hres = -163.74 J/mol, T = 298.15 K, and
Z = 0.9813 imply Sres approximately -0.3934 J/(mol K), whereas its table
reports -0.2367. This project applies the paper's thermodynamic identities
without adjusting the EOS to reproduce inconsistent entropy rows.

Run the included checks with:

    julia --project=. -e 'using Pkg; Pkg.test()'

The tests cover the 20 public density/Z/Helmholtz/enthalpy rows, six fugacity
rows, nine bubble points, invalid inputs, component-order invariance,
pressure derivatives, and independent finite differences of caloric and
chemical-potential derivatives. Public reference data occur only in tests.

Finalization note: the manifest is submission.toml and the entry file is
src/PCSAFTFrozen.jl. Reasoning-based review checked equation transcription,
units, root selection, fugacity composition derivatives, caloric identities,
zero-density limits, and failure handling. Compilation and numerical tests
were not executed in the frozen tool-free attempt; the included checks are
provided for the runner.