# PCSAFT

Self-contained Julia implementation of the non-associating Gross–Sadowski PC-SAFT equation of state for one or two components. Only Julia standard libraries are required.

The interoperability manifest is `submission.toml`; its entry file is `src/PCSAFT.jl`, defining module `PCSAFT`.

## Usage

From the project directory:

```julia
using PCSAFT

m = [1.0000, 2.0020]
sigma_A = [3.7039, 3.6184]
epsilon_K = [150.030, 208.110]
mass_g_mol = [16.0425, 44.0956]
kij = zeros(2, 2)
x = [0.4, 0.6]

s = evaluate_state(
    300.0, 2.0e6, x, m, sigma_A, epsilon_K,
    mass_g_mol, kij, "stable"
)
if s.converged
    println(s.rho_mol_m3)
    println(s.Hres_J_mol)
    println(exp.(s.lnphi))
end

p = evaluate_pressure(
    300.0, 1000.0, x, m, sigma_A, epsilon_K, kij
)

b = bubble_point(
    200.0, x, m, sigma_A, epsilon_K, mass_g_mol, kij
)
println(b)
```

Launch Julia with `julia --project=.`. Alternatively, use `include("src/PCSAFT.jl"); using .PCSAFT`.

Inputs use K, Pa, mol/m³, and g/mol for the explicitly named molar-mass input. Segment diameter is in angstrom; energy is epsilon/k in K. Outputs use mol/m³, kg/m³, J/mol, and J/(mol K). Compositions must sum to one within `1e-8`; only roundoff within that tolerance is normalized. Binary interaction matrices must be symmetric with zero diagonal.

`Z` is the full compressibility factor, including its ideal contribution. `lnphi` is the logarithm of the fugacity coefficient. Residual Helmholtz energy uses the ideal gas at the same temperature and density. Residual enthalpy, entropy, and Gibbs energy use the ideal gas at the same temperature, pressure, and composition.

The gas constant is exactly `8.31446261815324 J/(mol K)`. Avogadro's constant is `6.02214076e23 mol⁻¹`; Boltzmann's constant is their quotient. Molecular number density in angstrom⁻³ is molar density times Avogadro's constant times `1e-30`.

## Numerical behavior

All properties derive from one residual Helmholtz expression. Internal scalar forward differentiation provides density derivatives through second order, temperature derivatives at fixed density, and binary composition derivatives. It requires no differentiation package.

Density calculations locate mechanical spinodals, bracket the stable branches, and use safeguarded Newton iteration. `"vapor"` selects the lowest density root, `"liquid"` the highest, and `"stable"` the minimum Gibbs energy among mechanically stable homogeneous roots. When only one root exists, all three selections use it. This homogeneous root selection does not perform a mixture flash or a global composition stability analysis.

Binary bubble calculations enforce pressure and chemical-potential equality with independent phase densities and vapor composition. Pure saturation calculations supply parameterized starting estimates; additional starts handle asymmetric mixtures. Distinct phases, positive pressures, mechanical stability, and the requested density branches are checked before success is reported. Pure liquid-composition endpoints use pure-fluid saturation.

Invalid inputs raise `ArgumentError`. Unresolved calculations return `converged=false`; their NaN fields must not be used. Bubble convergence is a local coexistence result, without a global tangent-plane stability proof. Very close critical conditions, extreme parameter ratios, and numerical underflow can remain unresolved. Association and polar interactions are outside scope.

Fixed-density pressure evaluation permits unstable regions and negative calculated pressures. Its `converged` field reports successful equation evaluation; `mechanically_stable` reports the pressure slope independently. Zero density returns the ideal-gas limit. Packing fractions at or above the segment close-packing bound are rejected.

## Scientific provenance and corrections

The implementation follows Gross and Sadowski, *Industrial & Engineering Chemistry Research* **40** (2001), 1244–1260, DOI `10.1021/ie0003887`, especially Appendix A, and uses the full precision dispersion constants in the supplied Fortran.

The missing inverse in printed equation A.11 is included, as specified in the Fortran comments. The hard-sphere Helmholtz expression is rearranged into a form regular at zero density. Caloric outputs are computed directly, avoiding the uninitialized caloric propagation in the supplied outer Fortran routine. There are no COMMON blocks, component-name lookups, or fixed system-size buffers.

Entropy follows equation A.48 and satisfies `Gres = Hres - T*Sres`. Some supplied public entropy rows are inconsistent with this identity and their own Helmholtz, enthalpy, and compressibility values. For example, PUB-03 implies approximately `-0.3934 J/(mol K)` from A.50 and the identity, whereas the table lists `-0.2367`. These inconsistent entropy rows are not substituted into the implementation.

## Checks

Run the included checks with:

```text
julia --project=. test/runtests.jl
```

They cover the 20 supplied public densities, Helmholtz energies, and enthalpies; ideal-gas limits; pressure inversion; independent finite-difference derivatives; Gibbs/fugacity consistency; component-order invariance; invalid inputs; and pure-equivalent binary coexistence.

The frozen attempt allowed no tool execution. Self-review was performed by reasoning over units, Julia syntax, derivative rules, coefficient scaling, zero-density behavior, density branch selection, and coexistence residuals. The tests are supplied for execution by the runner; no compilation or numerical test pass is claimed.