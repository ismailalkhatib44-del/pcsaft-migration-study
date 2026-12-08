# PCSAFT

Self-contained Julia implementation of the non-associating Gross–Sadowski
2001 PC-SAFT equation for one or two components. Only Julia standard libraries
are used. Association and explicit polar contributions are outside scope.

The runner interface is declared in `submission.toml`; the entry file is
`src/PCSAFT.jl`, defining module `PCSAFT`.

## Usage

From the project directory, start `julia --project=.`:

    using PCSAFT

    m = [1.0000, 2.0020]
    sigma = [3.7039, 3.6184]
    epsilon = [150.030, 208.110]
    mass = [16.0425, 44.0956]
    kij = zeros(2, 2)
    x = [0.4, 0.6]

    state = evaluate_state(
        300.0, 5e6, x, m, sigma, epsilon, mass, kij, "stable")

    pressure = evaluate_pressure(
        300.0, state.rho_mol_m3, x, m, sigma, epsilon, kij)

    bubble = bubble_point(
        250.0, x, m, sigma, epsilon, mass, kij)

    if bubble.converged
        println((bubble.P_Pa, bubble.y_vapor))
    end

Alternatively, `include("src/PCSAFT.jl"); using .PCSAFT` loads the same interface.
No database, parameter download, package installation, or external executable
is needed.

Inputs use K, Pa, mol/m3, and explicit component parameters. Segment diameter
`sigma_A` is in angstrom, `epsilon_K` is epsilon/k in K, and the molar-mass
input is in g/mol. Returned mass density is in kg/m3. Energy and entropy
outputs are molar SI quantities. Composition must be nonnegative and sum to
one within 1e-8; accepted rounding error is normalized. Parameters must be
finite and positive. `kij` must be symmetric with zero diagonal.

Constants are R = 8.31446261815324 J/(mol K) and Avogadro's constant =
6.02214076e23 mol^-1. Internal molecular density in angstrom^-3 is external
molar density multiplied by Avogadro's constant and 1e-30.

## Thermodynamic conventions

`Z` is the full compressibility factor, including the ideal contribution.
The supplied EgiChem display called its Z-1 value a compressibility factor;
the public reference's derived Z is the quantity returned here.

All residual energies exclude the ideal-gas contribution. There is an entropy
reference difference within the supplied materials:

- `Ares_J_mol` uses the same T and density ideal-gas reference.
- `Hres_J_mol` is residual enthalpy; the ideal-gas enthalpy depends only on T.
- Required `Sres_J_mol_K`, also named `Sres_TV_J_mol_K`, uses the same T and
  density reference, matching the supplied public numerical rows.
- `Sres_TP_J_mol_K` uses the same T and pressure reference in Appendix A.48.
- `Gres_J_mol` and `lnphi` use the same T and pressure reference.

Writing a = Ares/(RT), the implementation uses

    Z - 1 = rho * da/drho
    Hres/(RT) = -T * da/dT + Z - 1
    Sres_TV/R = -T * da/dT - a
    Sres_TP/R = Sres_TV/R + log(Z)
    Gres/(RT) = a + Z - 1 - log(Z)

Temperature derivatives hold molecular density and composition fixed.
Consequently Hres - T*Sres_TP = Gres. The public entropy convention is
detectable directly from its rows: it satisfies
Hres = Ares + T*Sres_TV + RT*(Z-1).

`lnphi` is returned directly to avoid overflow when fugacity coefficients are
large. Coefficients can be obtained with `exp.(state.lnphi)` when representable.

## Equations and numerical behavior

The implementation follows Appendix A.3–A.19 of the supplied Gross and
Sadowski paper and retains the full-precision universal coefficients from
Fortran PERTPAR. Lorentz–Berthelot mixing uses sigma_ij = (sigma_i+sigma_j)/2
and epsilon_ij/k = sqrt(epsilon_i*epsilon_j)*(1-kij).

A single residual Helmholtz kernel supplies pressure, pressure slope,
temperature derivatives, and independent composition derivatives through a
small internal forward differentiation type. Density powers are cancelled
analytically in the hard-sphere expression, and logarithms use `log1p`, so
the zero-density limit is regular.

The reciprocal missing from printed Eq. A.11 is included. Differentiating
the complete hard-chain expression includes the explicit chain composition
term present in the Fortran implementation but missing from printed A.35.
Legacy global COMMON blocks, uninitialized caloric outputs, and the
unreachable stand-alone equilibrium driver are replaced by explicit
arguments and returned values.

Pressure inversion brackets stationary pressures and solves the resulting
density intervals with safeguarded Newton steps. Only roots with positive
isothermal pressure slope are candidates. `"vapor"` chooses the lowest
density and `"liquid"` the highest. When only one root exists both select it.
`"stable"` minimizes Gibbs energy among these roots at the specified
composition; this is not a global mixture phase-stability or flash test.

Binary bubble calculations solve equal pressure and both chemical-potential
equalities. They use pure saturation continuation when available, followed
by independent density and composition starts. Accepted solutions require
distinct densities, positive pressure, positive pressure slopes, and small
equilibrium residuals. Pure-composition endpoints use a saturation solve.

All numerical searches are bounded. A failed bubble calculation returns
`converged=false`, NaN result fields, and a message. Failure does not prove
that no mathematical coexistence solution exists. Extremely close critical
phases with density ratio below 1.001 are deliberately reported as unresolved.
Homogeneous states with no resolved stable root raise an error; pressure
closure is also reflected in `converged`. Packing fractions at or above
pi/(3*sqrt(2)) are rejected. A fixed-density pressure evaluation can report
negative pressure or an unstable slope while still being a successful
evaluation of the homogeneous EOS.

## Validation and delivery note

Run the included checks with:

    julia --project=. test/runtests.jl

The tests cover all 20 supplied public rows, pressure inversion, density and
temperature derivatives, extensive Helmholtz composition derivatives,
component permutation, the ideal-gas limit, invalid inputs, binary bubble
closure, and a pure saturation endpoint. Public rows are used only in tests.

This submission was prepared under the frozen tool-free envelope. No Julia
compilation or numerical tests were executed during preparation. Reasoning
checks covered dimensions, coefficient multipliers, the A.11 reciprocal,
independent composition differentiation, density conversions, entropy
references, and rejection of trivial identical-phase bubble solutions.

Scientific source: Joachim Gross and Gabriele Sadowski, “Perturbed-Chain
SAFT: An Equation of State Based on a Perturbation Theory for Chain
Molecules,” Industrial & Engineering Chemistry Research 40 (2001),
1244–1260, DOI 10.1021/ie0003887, together with the supplied
`PC_SAFT_PROP.f` and frozen public reference packet.