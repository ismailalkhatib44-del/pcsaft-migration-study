# TitanPCSAFT

A self-contained Julia implementation of non-associating PC-SAFT for one or
two components. It uses explicit parameters and Julia Base only. Association,
polar contributions, solid heat capacities, and ideal-gas heat-capacity
correlations are outside this project's scope.

The equations and universal coefficients follow Gross and Sadowski (2001),
*Industrial & Engineering Chemistry Research* 40, 1244–1260,
doi:10.1021/ie0003887, as represented in Daniel Cordier's supplied Titan
Fortran implementation. Cordier's supplied documentation requests citation
of Cordier et al. (2017), doi:10.1038/s41550-017-0102, or the supplied
2021 Titan alkanofers work. No FOUL console-library code is included.

## Load and use

Run Julia 1.6 or later from this project's directory:

```julia
using TitanPCSAFT

# Component order: N2, CH4
m = [1.2414, 1.0000]
sigma = [3.2992, 3.7039]       # angstrom
epsilon = [89.223, 150.030]   # epsilon/k_B, K
mass = [28.0134, 16.0425]     # g/mol, as required by the interface
kij = [0.0 0.03; 0.03 0.0]
x = [0.2, 0.8]

s = evaluate_state(90.0, 150000.0, x, m, sigma, epsilon,
                   mass, kij, "liquid")
p = evaluate_pressure(90.0, s.rho_mol_m3, x, m, sigma, epsilon, kij)

b = bubble_point(110.0, x, m, sigma, epsilon, mass, kij)
if b.converged
    println((pressure=b.P_Pa, vapor=b.y_vapor))
end
```

For example, execute the included demo with
`julia --project=. examples/demo.jl`.

The runner's manifest is `submission.toml`; its entry file is
`src/TitanPCSAFT.jl`, and its module is `TitanPCSAFT`. The manifest exposes
`evaluate_state`, `evaluate_pressure`, and `bubble_point` with exactly the
specified positional arguments. Results are named tuples.

## Units and conventions

Temperature is K, pressure Pa, molar density mol/m³, mass density kg/m³,
molar energies J/mol, and molar entropy J/(mol K). The two explicit input
exceptions are `sigma_A` in angstrom and `molar_mass_g_mol` in g/mol.
Molar mass only converts molar density to mass density.

Constants are R = 8.31446261815324 J/(mol K),
N_A = 6.02214076e23 mol⁻¹, and 1 angstrom = 1e-10 m.
Thus k_B = R/N_A. Interaction parameters are held constant during temperature
derivatives. Mixing uses the arithmetic mean of segment diameters and
sqrt(epsilon_i epsilon_j)(1-kij_ij) for segment energies.

Writing a = Ares/(RT), with derivatives at fixed composition:

- Z = 1 + rho (∂a/∂rho)_T.
- Ares = RT a, relative to ideal gas at the same T and molar density.
- Ures = -RT² (∂a/∂T)_rho.
- Hres = Ures + RT(Z-1).
- Sres = -R[a + T(∂a/∂T)_rho], relative to ideal gas at the same
  T and molar density, matching the supplied public reference convention.
- lnphi_i = a + Z-1 + ∂a/∂x_i - Σ_j x_j ∂a/∂x_j - ln Z.
  Composition derivatives here are independent coordinates at fixed molar
  density, followed by the stated projection.

For entropy departure relative to ideal gas at the same T and P, add
R ln Z to the returned Sres. Hres is also the usual enthalpy departure at
the same T and P. `lnphi` is the fugacity coefficient logarithm, not an
activity coefficient.

## Numerical behavior

A local forward differentiation implementation supplies exact algebraic
first derivatives and the density curvature. Stable density branches are
bracketed using isotherm spinodals, with additional refinement near slope
extrema. Density roots use safeguarded Newton iteration.

`"vapor"` selects the lowest mechanically stable density root and `"liquid"`
the highest. With one root, both selectors return it. `"stable"` selects
the root with the lowest homogeneous molar Gibbs energy at the specified
composition; it does not perform a mixture flash or test stability against
phases with different compositions.

The binary bubble solver uses logarithmic pressure, vapor composition odds,
fugacity equality, finite-difference Jacobians, and a damped Newton iteration.
Pure saturation calculations initialize it when available. A density contrast
check excludes the trivial homogeneous solution. Exact composition endpoints
use pure-fluid saturation.

Mole fractions must be finite, nonnegative, and sum to one within 1e-8;
only rounding differences within that tolerance are normalized. Parameters
must be finite and positive, and kij must be finite, symmetric, and have
a zero diagonal. Inputs are copied and never modified.

The pressure function accepts zero density as the vacuum limit and can
evaluate mechanically unstable densities. Its `converged` flag denotes a
successful EOS evaluation; the separate `mechanically_stable` field reports
the pressure slope. Density inversion searches 0 < eta < 0.999999.
Numerical failures in homogeneous calculations produce a clear error.
An unsuccessful bubble calculation returns `converged=false`, NaN pressure
and densities, and a reason. This can indicate absence of an equilibrium
or failure of the numerical search; it is not proof that no equilibrium exists.

## Validation and frozen-delivery note

Run the supplied checks with:

```text
julia --project=. -e 'using Pkg; Pkg.test()'
```

Tests cover all 20 supplied public reference states, pressure inversion,
the Helmholtz pressure derivative, chemical potentials from particle-number
derivatives, thermodynamic identities, binary bubble fugacity equality,
pure endpoints, the vacuum limit, and invalid inputs. Reference numbers
appear only in tests and do not participate in the implementation.

This submission was reviewed by reasoning under the tool-free delivery
envelope; it has not been compiled or executed here. The review checked
coefficient transcription, segment mixing, SI conversions, the hard-sphere
contact denominator, density and composition differentiation, the entropy
reference, branch selection, and exclusion of homogeneous bubble solutions.