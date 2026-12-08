# PCSAFTFrozen

Self-contained Julia implementation of non-associating Gross–Sadowski
PC-SAFT for one or two explicitly parameterized components. Only Julia
standard libraries are used.

Load with Julia 1.9 or later using `using PCSAFTFrozen` under
`julia --project=.`. Alternatively, include `src/PCSAFTFrozen.jl`
and use `.PCSAFTFrozen`. The three contract entry points are listed
in `submission.toml`.

Inputs use K, Pa, mol/m3, and molar masses in g/mol. `sigma_A` is in
angstrom and `epsilon_K` is epsilon/k in K. Outputs use mol/m3, kg/m3,
J/mol, and J/(mol K). Constants are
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

Composition vectors must contain finite, nonnegative mole fractions
summing to one within 1e-8. Accepted rounding differences are normalized.
Parameter vectors must have matching lengths and positive entries.
`kij` must be finite, symmetric, and have a zero diagonal. Invalid
inputs raise ArgumentError or DimensionMismatch.

For homogeneous states, `"vapor"` selects the lowest mechanically stable
density root and `"liquid"` the highest. With one root, both return it.
`"stable"` selects the lowest residual Gibbs energy among the detected
mechanically stable roots at the supplied composition. This is a
homogeneous root selection, without a mixture stability analysis or flash.

The repaired entropy output uses the ideal-gas reference at the same
temperature, density, and composition. This is the convention identified
by the disclosed public entropy rows. In the prior artifact, the returned
entropy included R*log(Z); the disclosed differences correspond to this
reference-state conversion. Equation A.47 explicitly distinguishes the
two entropy departures.

Writing a = Ares/(R*T) and aT for its temperature derivative at fixed
density and composition, the outputs are:

    Ares_J_mol       = R*T*a
    Hres_J_mol       = R*T*(-T*aT + Z - 1)
    Sres_J_mol_K     = R*(-a - T*aT)
    Sres_TP_J_mol_K  = Sres_J_mol_K + R*log(Z)
    Gres_J_mol       = R*T*(a + Z - 1 - log(Z))

`Sres_J_mol_K` equals minus the temperature derivative of the molar
residual Helmholtz energy at fixed density. `Sres_TP_J_mol_K` is the
entropy departure from an ideal gas at the same T and P, as in A.48.
Consequently, `Gres_J_mol = Hres_J_mol - T*Sres_TP_J_mol_K`.
Hres is independent of this entropy reference distinction because ideal
gas enthalpy depends on temperature alone.

The returned Z includes the ideal contribution. The public calculator
displays Z-1.

The EOS uses the supplied full precision Fortran coefficients,
temperature-dependent hard diameters, Lorentz–Berthelot mixing, and the
documented inverse correction to A.11. Pressure and its density
derivative use analytical expressions. A local forward differentiator
computes temperature and unconstrained composition derivatives of the
same Helmholtz energy, including the explicit chain composition term.

Density solving detects isotherm turning points and solves bracketed
pressure roots with safeguarded Newton steps. Bubble solving uses
logarithmic fugacity equalities, bounded vapor composition, independently
solved phase densities, damped Newton steps, and multiple EOS-derived
initial guesses. Pure binary endpoints use a pure-fluid saturation solve.
Successful bubble results require distinct positive phase densities.

Always inspect `converged`. Failed solves return `converged=false`, NaN
properties, and a diagnostic message. Fixed-density evaluation can return
negative pressure on an unstable isotherm; its convergence flag indicates
a finite evaluation. Density above the segment close-packing domain is
rejected. Extremely narrow branches near critical points can escape the
finite turning-point scan. Bubble convergence is not guaranteed for every
parameter set. Association and polar contributions are outside scope.

Run the included checks with:

    julia --project=. -e 'using Pkg; Pkg.test()'

Tests cover all 20 public density/Z/Helmholtz/enthalpy/entropy rows,
six fugacity rows, nine bubble points, invalid inputs, component-order
invariance, pressure derivatives, and independent finite differences of
caloric and chemical-potential derivatives. Reference data appear only
in tests.

Finalization note: the manifest is `submission.toml`; the entry file is
`src/PCSAFTFrozen.jl`. The repair changes the entropy reference convention
and exposes the T,P entropy separately. Equation A.47, the disclosed
entropy differences, and both caloric identities were reviewed by
reasoning. No tools, compilation, or numerical tests were run during
this frozen repair attempt; executable checks are included for the runner.