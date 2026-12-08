# GrossPCSAFT

A self-contained Julia implementation of non-associating PC-SAFT for pure
fluids and binary mixtures. It implements the Gross and Sadowski (2001)
hard-chain and dispersion contributions using explicit component parameters.

The submission manifest is `submission.toml`. The entry file is
`src/GrossPCSAFT.jl`, which defines module `GrossPCSAFT`.

## Usage

Start Julia in the project directory with `julia --project=.` and run

    using GrossPCSAFT

    m = [1.2414, 1.0000]
    sigma = [3.2992, 3.7039]
    epsilon = [89.223, 150.030]
    mass = [28.0134, 16.0425]
    kij = [0.0 0.030; 0.030 0.0]
    x = [0.5, 0.5]

    state = evaluate_state(298.15, 8.0e6, x, m, sigma, epsilon,
                           mass, kij, "stable")
    println(state)

    pressure = evaluate_pressure(298.15, state.rho_mol_m3,
                                 x, m, sigma, epsilon, kij)
    println(pressure.P_Pa)

    bubble = bubble_point(110.0, x, m, sigma, epsilon, mass, kij)
    if bubble.converged
        println((bubble.P_Pa, bubble.y_vapor))
    end

For a pure fluid, supply one-element vectors and a 1 by 1 zero matrix.

    methane = evaluate_state(298.15, 1.0e6, [1.0], [1.0],
                             [3.7039], [150.03], [16.0425],
                             zeros(1, 1), "stable")

The runtime uses Julia Base only. Julia 1.6 or later is recommended.

## Inputs and outputs

Temperature is in K, pressure in Pa, molar density in mol/m³, and mass
density in kg/m³. Segment diameter is in Å, epsilon/k in K, and the molar
mass input is in g/mol. Segment counts and binary interactions are
dimensionless. Mole fractions must be nonnegative and sum to one.
The interaction matrix must be symmetric with a zero diagonal.

All interfaces return named tuples.

- `evaluate_pressure` returns `P_Pa`, `Z`, `Ares_J_mol`, the isothermal
  pressure derivative, packing fraction, mechanical stability and convergence.
  A specified density can lie in a mechanically unstable region of the EOS.
- `evaluate_state` returns molar and mass densities, `Z`, residual molar
  energies and entropy, and natural logarithms of fugacity coefficients
  in `lnphi`. Use `exp.(state.lnphi)` to obtain fugacity coefficients.
- `bubble_point` returns pressure, normalized vapor mole fractions and both
  phase molar densities. It also handles binary compositions at pure endpoints.

`Z` denotes the full compressibility factor, including the ideal contribution.
The public EgiChem reference reports `Z-1` in its displayed field.

## Thermodynamic conventions

The reduced residual Helmholtz energy is `a = Ares/(RT)`. Its temperature
derivative is evaluated at fixed molar density and composition.

    Ares = RT a
    Hres = RT (Z - 1 - T da/dT)
    Sres = -R (a + T da/dT)
    Sres_TP = Sres + R log(Z)
    Gres = RT (a + Z - 1 - log(Z))

`Sres_J_mol_K` uses the equal-temperature, equal-density ideal-gas
reference consistent with the supplied public results. The additional
`Sres_TP_J_mol_K` follows the equal-pressure entropy convention of
Appendix A.48 and the original H_EOS routine. Energies are in J/mol
and entropies in J/(mol K).

Constants are R = 8.31446261815324 J/(mol K),
Avogadro's constant = 6.02214076e23 mol⁻¹, and 1 Å³ = 1e-30 m³.
The implementation uses Julia's mathematical constant pi.

## Numerical methods

The Helmholtz kernel uses density-independent mixture moments and the
extended-precision dispersion coefficients from the supplied PERTPAR
routine. The compressibility correction is the reciprocal specified in
the Fortran correction to Appendix A.11.

Pressure and its density derivative follow analytically from the Helmholtz
expression. Complex-step differentiation supplies temperature and
composition derivatives. The binary composition derivative includes the
explicit derivative of the hard-chain weighting factors.

Density inversion locates monotonic intervals using pressure derivatives
and applies safeguarded Newton iteration. The vapor and liquid selectors
choose the lowest and highest mechanically stable roots respectively.
When only one such root exists, both selectors return it. The stable
selector minimizes molar Gibbs energy among homogeneous roots at the
specified composition.

The binary bubble solver enforces equality of the two component fugacities
using log pressure and vapor log odds. It rejects coincident phases and
uses multiple initial estimates when necessary.

Invalid inputs raise descriptive exceptions. Unresolved homogeneous density
calculations raise an error. An unsuccessful bubble calculation returns
`converged=false` and NaN properties. Near criticality, distinct phase roots
can become numerically inseparable. The homogeneous root comparison does
not perform a global multiphase stability analysis.

## Verification

Run the included tests with `julia --project=. test/runtests.jl`.

The tests cover the 20 supplied public reference states, pressure inversion,
Helmholtz derivatives, energy identities, component permutation, pure and
dilute limits, binary fugacity equality and invalid inputs. Reference data
are confined to the test file.

A reasoning-based self-review checked the coefficient scaling, reciprocal
compressibility correction, moment reduction, density and composition
derivatives, SI conversions, entropy conventions and interface names.
Compilation and numerical tests were not executed during the frozen
tool-free submission.

## Scientific source

J. Gross and G. Sadowski, Perturbed-Chain SAFT, Industrial and Engineering
Chemistry Research 40 (2001), 1244–1260. DOI 10.1021/ie0003887.
The supplied `PC_SAFT_PROP.f` provides the original implementation and
higher-precision universal coefficients.