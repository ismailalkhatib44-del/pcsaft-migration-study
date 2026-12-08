# PCSAFT

Self-contained Julia implementation of the non-associating Gross–Sadowski
PC-SAFT equation of state for one or two components. Only Julia standard
libraries are needed. Component parameters are explicit; there is no compound
database or reference-case recognition.

The runner interface is declared in `submission.toml`. Its entry file is
`src/PCSAFT.jl`, module `PCSAFT`.

## Use

From the project directory, start Julia with `julia --project=.` and use:

```julia
using PCSAFT

# Nitrogen / methane; explicit parameters from the supplied fixture.
x = [0.5, 0.5]
m = [1.2414, 1.0]
sigma = [3.2992, 3.7039]
epsilon = [89.223, 150.03]
mass = [28.0134, 16.0425]
kij = [0.0 0.03; 0.03 0.0]

state = evaluate_state(
    298.15, 2e6, x, m, sigma, epsilon, mass, kij, "stable"
)
pressure = evaluate_pressure(
    298.15, state.rho_mol_m3, x, m, sigma, epsilon, kij
)
bubble = bubble_point(
    110.0, x, m, sigma, epsilon, mass, kij
)

state.converged
state.phi
bubble.converged
bubble.P_Pa
bubble.y_vapor
```

Alternatively, `include("src/PCSAFT.jl"); using .PCSAFT` loads the entry file
directly. Pure-fluid inputs are length-one vectors and a `zeros(1,1)` interaction
matrix.

Temperatures are K, pressures Pa, molar densities mol/m³, and mass densities
kg/m³. Energies are J/mol and entropies J/(mol K). Segment diameters are supplied
in angstrom, segment energy parameters as epsilon/k in K, and component molar
masses in g/mol. Segment numbers and mole fractions are dimensionless.

Inputs must be finite, temperature and prescribed pressure positive, segment
numbers, diameters and molar masses positive, and energy parameters nonnegative.
Mole fractions must be nonnegative and sum to one within 1e-8; only roundoff
within this tolerance is normalized. `kij` must be symmetric with zero diagonal
within 1e-12. Input arrays are not mutated.

## Thermodynamic conventions

Let `a = Ares/(n R T)` and let `aT` be its temperature derivative at fixed molar
density and composition.

- `Ares_J_mol = R T a`.
- `Hres_J_mol = R T (-T aT + Z - 1)`.
- `Sres_J_mol_K = -R (a + T aT)`.

The last expression is residual entropy relative to an ideal gas at the same
temperature and density. This is the convention of the supplied public entropy
rows. Appendix A also supplies the pressure-reference entropy; it is returned
separately as `Sres_TP_J_mol_K = Sres_J_mol_K + R log(Z)`.
`Gres_J_mol = R T (a + Z - 1 - log(Z))` uses the same-temperature,
same-pressure ideal-gas reference.

`Z` is the total compressibility factor, not the public display's `Z-1`.
Fugacities satisfy `f_i = x_i phi_i P`. Both `phi` and `lnphi` are returned,
including finite-dilution coefficients for components with zero mole fraction.

Constants are `R = 8.31446261815324 J/(mol K)` and
`N_A = 6.02214076e23 mol⁻¹`; internally number density is in angstrom⁻³.
Boltzmann's constant is consequently `R/N_A`.

## Equations and numerical behavior

The implementation follows Gross and Sadowski, *Industrial & Engineering
Chemistry Research* 40 (2001), 1244–1260, especially Appendix A, using the
full-precision dispersion constants from the supplied Fortran.

The correction identified in the Fortran comments is applied: the full
right-hand expression defining `C1` in A.11 is inverted. Lorentz diameter
mixing and Berthelot energy mixing with `(1-kij)` are used.

Pressure, fugacity and caloric quantities are derived from the same residual
Helmholtz function. Local forward differentiation supplies temperature and
unconstrained composition derivatives; second-order scalar differentiation
supplies pressure and its density derivative. This also retains the explicit
composition derivative of the chain weights. No finite differences are used
for thermodynamic properties. The bubble solver uses finite differences only
for its two-variable iteration Jacobian.

Density-independent moment ratios and `log1p` avoid dilute-limit division by
zero and logarithm cancellation. Fixed-density evaluation supports zero density
and rejects densities at or above the close-packing boundary.

Density calculations partition the isotherm at detected spinodals, then use
bracketed Newton iterations on increasing-pressure branches. `"vapor"` selects
the lowest mechanically stable root, `"liquid"` the highest, and `"stable"`
the root with minimum molar Gibbs energy at the prescribed composition.
This homogeneous selection is not a global mixture flash or a composition
stability analysis. With a single density root, all three selections coincide.

Binary bubble calculations solve both log-fugacity equalities using log pressure
and a logistic vapor composition, safeguarded density roots, line searches and
multiple initial estimates. Homogeneous solutions are rejected by requiring
distinct liquid and vapor densities. Pure-component endpoints use a bracketed
saturation calculation.

Invalid input raises `ArgumentError` or `DomainError`. Unsuccessful state or
bubble calculations return `converged=false`, a message, and NaN result fields.
Always inspect `converged`. At fixed density, `converged` means the EOS evaluated
successfully; a negative pressure or density derivative can describe an unstable
region. Root and bubble searches are bounded numerical procedures and may fail
near critical degeneracies or for parameter sets without a physical solution.

## Checks and frozen-delivery note

`test/runtests.jl` includes all 20 supplied homogeneous reference rows, the six
disclosed fugacity examples, and all nine disclosed bubble examples. Additional
checks cover Helmholtz pressure derivatives, both entropy conventions,
enthalpy/Gibbs identities, component-order invariance, the zero-density limit,
a dilute state, and invalid inputs.

Run `julia --project=. -e 'using Pkg; Pkg.test()'` to execute them.

The source was reviewed by reasoning against the supplied equations and
contract, including SI conversion, dispersion-coefficient indexing, independent
composition derivatives, the A.11 inverse, entropy-reference conversion, root
selection and rejection of trivial bubble solutions. No tools, compilation or
tests were executed during this frozen one-shot delivery; the tests are supplied
for the runner and subsequent scientific validation.