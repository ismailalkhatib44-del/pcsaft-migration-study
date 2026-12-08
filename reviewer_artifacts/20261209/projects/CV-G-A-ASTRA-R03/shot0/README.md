# GrossPCSAFT

Self-contained Julia implementation of non-associating PC-SAFT for one or two explicitly parameterized components. Only Julia standard libraries are used.

The interoperability manifest is `submission.toml`; its entry file is `src/GrossPCSAFT.jl`, defining module `GrossPCSAFT`.

## Usage

Start Julia with `julia --project=.` and use:

```julia
using GrossPCSAFT

m = [1.2414, 1.0]
sigma = [3.2992, 3.7039]
epsilon = [89.223, 150.03]
mass = [28.0134, 16.0425]
kij = [0.0 0.03; 0.03 0.0]

s = evaluate_state(298.15, 2e6, [0.5, 0.5],
                   m, sigma, epsilon, mass, kij, "stable")
s.rho_mol_m3
exp.(s.lnphi)

p = evaluate_pressure(298.15, s.rho_mol_m3, [0.5, 0.5],
                      m, sigma, epsilon, kij)

b = bubble_point(110.0, [0.2, 0.8], m, sigma, epsilon, mass, kij)
b.converged
b.P_Pa
b.y_vapor
```

The same module can be loaded without package installation:

```julia
include("src/GrossPCSAFT.jl")
using .GrossPCSAFT
```

No parameter database, network access, or package download is required.

## Units and conventions

External units are K, Pa, mol/m³, kg/m³, J/mol, and J/(mol K). The explicitly named inputs `sigma_A` and `molar_mass_g_mol` use angstrom and g/mol. `epsilon_K` means epsilon divided by Boltzmann's constant.

Constants are R = 8.31446261815324 J/(mol K) and NA = 6.02214076e23 mol⁻¹. Internal molecular number density is molar density times NA × 10⁻³⁰, in Å⁻³. Boltzmann's constant is implicitly R/NA.

`Z` is the absolute compressibility factor, including the ideal contribution of one. Compositions must be nonnegative and sum to one within 10⁻⁸; only rounding drift within that tolerance is normalized. Component parameters must be finite, with positive segment numbers and diameters, nonnegative energies, and positive molar masses. Binary interactions must form a finite symmetric matrix with zero diagonal.

`Ares_J_mol` is relative to the ideal gas at the same temperature and density. `Hres_J_mol` is the residual enthalpy.

The public reference entropy column follows the **same-temperature, same-density** convention:
Sres/R = −T ∂a/∂T − a, where a = Ares/(RT).
This is returned as `Sres_J_mol_K`. It satisfies
Hres = Ares + T Sres + RT(Z−1).

The scientific paper also distinguishes a same-pressure entropy convention. That value is returned separately as `Sres_TP_J_mol_K = Sres_J_mol_K + R log(Z)`. `Gres_TP_J_mol` satisfies Hres − T Sres_TP and equals RT times the mole-fraction-weighted sum of lnphi.

Fugacity coefficients are returned logarithmically as `lnphi` to avoid unnecessary exponential overflow.

## Numerical behavior

The implementation evaluates Gross–Sadowski hard-chain and dispersion Helmholtz energies, retaining the full-precision universal coefficients in the supplied Fortran. Pressure and its density derivative are analytic. Temperature and unconstrained composition derivatives use complex-step differentiation of the same Helmholtz expression.

Density inversion locates spinodals, brackets monotonic intervals, and refines mechanically stable roots using safeguarded Newton iteration. `"vapor"` selects the lowest density root; `"liquid"` selects the highest. With one root, both selectors return that root. `"stable"` minimizes homogeneous Gibbs energy among the available density roots at the requested composition. It is not a global mixture flash or tangent-plane stability calculation.

Bubble calculations solve pressure and component chemical-potential equality simultaneously in logarithmic density and vapor-composition coordinates. Multiple parameter-derived initial guesses are used. Final checks require positive pressure, positive pressure derivatives, normalized composition, distinct densities, fugacity equality, and agreement with the outer density branches. Binary pure endpoints reduce to a two-variable saturation calculation.

The density domain ends below close packing, π/(3√2). Fixed-density calculations may report negative pressure or mechanical instability as valid evaluations of a homogeneous EOS; the returned `mechanically_stable` flag distinguishes these from stable states.

Invalid inputs throw clear errors. Unresolved state inversion throws an error. Unresolved bubble calculations return `converged=false` and NaN pressure/densities. Extremely narrow near-critical branches can escape the finite spinodal search, and bubble solutions whose densities differ by less than 0.1% are deliberately not certified. No claim of guaranteed convergence for every mathematical parameter set is made.

## Migration review and validation

The scientific basis is the supplied Gross and Sadowski (2001), *Industrial & Engineering Chemistry Research* 40, 1244–1260, especially Appendix A, and Gross's supplied Fortran.

The implementation applies the documented reciprocal correction to C1 in A.11. The radial distribution expression uses the squared denominator from A.7. Differentiating the complete chain Helmholtz term retains its explicit composition derivative, which is absent from the printed A.35. The migration eliminates COMMON blocks, uninitialized outputs, fixed component storage, inconsistent driver declarations, and the legacy unbounded phase-equilibrium iteration.

Reasoning-based self-review covered unit conversions, polynomial coefficient indexing, density derivatives, unconstrained composition derivatives, caloric reference states, zero-density limits, phase-root selection, bubble residuals, and Julia module/dependency structure. No tools, compilation, or numerical execution were available during the frozen attempt; the tests below are supplied for the runner, not claimed as executed.

Run `julia --project=. test/runtests.jl` or `julia --project=. -e 'using Pkg; Pkg.test()'`.

The tests include all 20 public density/Z/caloric rows, six fugacity rows, nine bubble rows, thermodynamic identities, zero-density behavior, component permutation, and invalid-input checks. Public data appear only in the tests, never in the EOS or initialization logic.