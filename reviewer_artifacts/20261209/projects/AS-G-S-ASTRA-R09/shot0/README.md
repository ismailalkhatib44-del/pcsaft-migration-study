# PCSAFT

A self-contained Julia implementation of the non-associating Gross–Sadowski
PC-SAFT equation of state for one or two explicitly parameterized components.
Only Julia standard libraries are used. Julia 1.9 or later is required.

The interoperability manifest is `submission.toml`; its entry file is
`src/PCSAFT.jl`, defining module `PCSAFT`.

## Usage

Start Julia with this directory as the active project:

    julia --project=.

For a nitrogen–methane homogeneous state:

    using PCSAFT

    x = [0.5, 0.5]
    m = [1.2414, 1.0]
    sigma = [3.2992, 3.7039]
    epsilon = [89.223, 150.030]
    mass = [28.0134, 16.0425]
    kij = [0.0 0.03; 0.03 0.0]

    s = evaluate_state(298.15, 8e6, x, m, sigma, epsilon, mass, kij, "stable")
    @assert s.converged
    println(s.rho_mol_m3)
    println(s.lnphi)

    p = evaluate_pressure(298.15, s.rho_mol_m3, x, m, sigma, epsilon, kij)
    println(p.P_Pa)

For a propane–hexane bubble point:

    b = bubble_point(
        330.0, [0.4, 0.6],
        [2.0020, 3.0576],
        [3.6184, 3.7983],
        [208.110, 236.770],
        [44.0956, 86.1754],
        zeros(2, 2),
    )
    println(b.converged)
    println(b.P_Pa)
    println(b.y_vapor)

The source can also be loaded directly with `include("src/PCSAFT.jl")`,
followed by `using .PCSAFT`.

## Units and references

Inputs are temperature in K, pressure in Pa, density in mol/m³, segment
number `m`, segment diameter `sigma_A` in angstrom, energy `epsilon_K =
epsilon/k` in K, and molar mass in g/mol. Returned mass density is kg/m³.
Mole fractions must be nonnegative and sum to one within 1e-8; rounding
within this tolerance is normalized. The finite `kij` matrix must be
symmetric with zero diagonal. Inputs are copied.

Constants are R = 8.31446261815324 J/(mol K), exact Avogadro constant
N_A = 6.02214076e23 mol⁻¹, and Julia's value of pi. One angstrom is
1e-10 m. Internally, number density in angstrom⁻³ equals molar density
times N_A times 1e-30. No legacy gas constant is used.

Writing a = Ares/(RT), the implementation returns:

- `Ares_J_mol = RT*a`, relative to the ideal gas at the same T and density.
- `Hres_J_mol = RT*(-T*a_T + Z - 1)`.
- `Sres_J_mol_K = R*(-T*a_T - a)`, the entropy residual at the same T
  and density. This is the convention represented by the supplied public
  entropy values.
- `Sres_TP_J_mol_K = Sres_J_mol_K + R*log(Z)`, the entropy departure
  relative to the ideal gas at the same T and pressure.
- `Gres_J_mol = RT*(a + Z - 1 - log(Z))`, using the T,P reference.
- `lnphi`, with component fugacity f_i = x_i*P*exp(lnphi_i).

The temperature derivative a_T holds molar density and composition fixed.
Distinguishing the two entropy references is necessary: Appendix A.47
connects them. In particular, Hres - T*Sres_TP equals Gres, and
sum(x_i*lnphi_i) equals Gres/(RT).

## Scientific implementation

The residual Helmholtz energy implements Gross and Sadowski,
Industrial & Engineering Chemistry Research 40 (2001), 1244–1260,
DOI 10.1021/ie0003887, particularly Appendix A.3–A.19.

The implementation uses the supplied Fortran's full precision universal
coefficients, including the multipliers in its second-order coefficient
table. Mixing uses sigma_ij = (sigma_i + sigma_j)/2 and
epsilon_ij/k = sqrt((epsilon_i/k)*(epsilon_j/k))*(1-kij).

All properties derive from one Helmholtz expression. A small internal
second-order forward derivative type supplies density derivatives;
complex-step differentiation supplies temperature and independent
composition derivatives. No external differentiation package is required.
Composition perturbations are deliberately not renormalized; the chemical
potential projection applies the mole-number constraint afterward.

The density-factorized hard-sphere expression and `log1p` preserve the
zero-density limit. The reciprocal required by the correction to printed
equation A.11 is included. Differentiating the complete chain term also
includes its direct composition derivative, which is absent from the
printed A.35 expression but present in the supplied Fortran.

The migration replaces COMMON blocks, fixed-size work arrays, the
unreachable example driver, and uninitialized caloric outputs with explicit
arguments and returned values. Properties are evaluated at the final
density. Association, polar contributions, parameter fitting, and
temperature-dependent interaction parameters are outside this project.

## Solvers and failure behavior

Density solving locates isotherm spinodals and brackets roots on
mechanically stable intervals below pi/(3*sqrt(2)) packing fraction.
Derivative-minimum refinement helps resolve narrow spinodal pairs.
Safeguarded Newton steps stay inside their density brackets.

`"vapor"` selects the lowest stable density root; `"liquid"` selects the
highest. When only one root exists, either selection returns that root.
`"stable"` minimizes Gibbs energy over the mechanically stable
same-composition density roots. This is a homogeneous root selection,
not a multicomponent flash or a test against composition-driven demixing.

Bubble calculations solve pressure and both component fugacity equalities
in logarithmic pressure and vapor-composition variables. Each trial uses
bracketed density roots. An EOS-derived liquid-fugacity estimate initializes
the calculation; a pressure scan and bracketed scalar iteration provide a
fallback. Binary endpoints, and optional one-component inputs, use a pure
saturation solve.

Identical-phase solutions are rejected. A converged bubble has positive
pressure, normalized vapor composition, a liquid density greater than
the vapor density, and small logarithmic fugacity residuals. The solver
seeks a vapor–liquid bubble, not liquid–liquid equilibrium or global
multiphase stability. It can report failure near critical degeneracy or
when no bubble exists; `converged=false` does not prove nonexistence.

Invalid inputs raise clear argument/domain errors. Unsuccessful state or
bubble solves return `converged=false` with a message. Callers should
always inspect this flag. Fixed-density evaluation permits negative EOS
pressure and reports mechanical stability separately.

## Verification and delivery note

Run the included checks with:

    julia --project=. test/runtests.jl

The tests cover all 20 supplied public rows, pressure round trips,
independent finite differences of Helmholtz energy, both entropy
conventions, Gibbs–fugacity consistency, component permutation, zero and
dilute density, zero mole fractions, pure saturation, binary fugacity
equality, and invalid inputs. Public-row tolerances allow rounded displayed
values; thermodynamic identity tests use substantially tighter tolerances.

This delivery was reviewed by reasoning only, as required by the tool-free
envelope. No compiler, runtime, or test execution was available, and no
tests are claimed to have passed. The review checked coefficient indexing,
density conversion, Helmholtz derivatives, unconstrained composition
differentiation, entropy reference conventions, root selection, and
nontrivial equilibrium acceptance.