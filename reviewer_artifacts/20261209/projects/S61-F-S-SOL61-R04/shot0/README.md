# PCSAFT

Self-contained Julia implementation of non-associating PC-SAFT for one or two components, based on Gross and Sadowski (2001), Table 1 and Appendix A. It uses only Julia Base; the optional tests use the standard-library `Test` module.

The interoperability manifest is `submission.toml`. Its entry file is `src/PCSAFT.jl`, module `PCSAFT`.

## Usage

From the project directory, start Julia with `julia --project=.`:

```julia
using PCSAFT

m = [1.0]
sigma = [3.7039]
epsilon = [150.030]
mass = [16.0425]
kij = zeros(1, 1)

s = evaluate_state(298.15, 1.0e6, [1.0],
                   m, sigma, epsilon, mass, kij, "stable")
@show s.converged s.rho_mol_m3 s.Z s.lnphi
@show s.Ares_J_mol s.Hres_J_mol s.Sres_J_mol_K

p = evaluate_pressure(298.15, s.rho_mol_m3, [1.0],
                      m, sigma, epsilon, kij)
@show p.P_Pa
```

Binary bubble-point example:

```julia
m = [2.0020, 3.0576]
sigma = [3.6184, 3.7983]
epsilon = [208.110, 236.770]
mass = [44.0956, 86.1754]
kij = zeros(2, 2)

b = bubble_point(300.0, [0.5, 0.5],
                 m, sigma, epsilon, mass, kij)
@show b.converged b.P_Pa b.y_vapor
```

The entry file can also be loaded directly:

```julia
include("src/PCSAFT.jl")
using .PCSAFT
```

## Inputs and conventions

External units are K, Pa, mol/m3, kg/m3, J/mol, and J/(mol K). `sigma_A` is in angstrom; `epsilon_K` means epsilon divided by Boltzmann's constant, in K. Molar masses are supplied in g/mol.

Constants are `R = 8.31446261815324 J/(mol K)` and `N_A = 6.02214076e23 mol^-1`; equivalently, Boltzmann's constant is `R/N_A = 1.380649e-23 J/K`. Molecular number density in angstrom^-3 is molar density times `N_A * 1e-30`.

Parameter and composition vectors must have equal lengths, either one or two. Positive finite `m`, `sigma_A`, `epsilon_K`, and molar masses are required. Mole fractions must be finite, nonnegative, and sum to one within `1e-8`; accepted fractions are normalized to remove roundoff. `kij` must be finite, symmetric, and have a zero diagonal within `1e-12`. No fitted parameter database or case recognition is used.

The combining rules are arithmetic segment diameters and geometric energies multiplied by `(1-kij)`. Binary interactions are constant with temperature.

`Z` includes the ideal-gas contribution. The supplied public calculator's displayed compressibility field is `Z-1`.

Let `a = Ares/(RT)` and `a_T` denote its temperature derivative at fixed molar density and composition. Outputs use:

- `Ares = RT*a`.
- `Ures = -RT^2*a_T`.
- `Hres = Ures + RT*(Z-1)`.
- `Sres_J_mol_K = -R*(a + T*a_T)`.
- `Sres_P_J_mol_K = Sres_J_mol_K + R*log(Z)`.
- `Gres = RT*(a + Z-1-log(Z))`.

The required entropy field is residual entropy relative to an ideal gas at the same temperature and density. This reproduces the supplied public table's convention. For example, its methane row at 298.15 K and 10 bar satisfies approximately `Sres = (Hres-Ares)/T - R*(Z-1)`. The additional pressure-based entropy follows paper equations A.47–A.48. `Sres_V_J_mol_K` is an explicit alias for the required entropy field.

Fugacity coefficients are returned as `lnphi`. Composition derivatives are unconstrained partial derivatives before applying the chemical-potential projection of A.33. Zero mole fractions are permitted for homogeneous states and pure bubble endpoints.

## Numerical behavior

A single Helmholtz expression generates density, temperature, and composition derivatives through internal second-order forward differentiation. Density-independent moment ratios and `log1p` preserve the zero-density limit.

Density roots are bracketed on mechanically stable monotone portions of the isotherm. Spinodal searches include refinement of sampled derivative extrema near criticality. The supported density domain ends just below the paper's close-packing bound `eta = pi/(3*sqrt(2))`.

`"vapor"` selects the lowest mechanically stable density root; `"liquid"` selects the highest. When only one root exists, both select it. `"stable"` selects the root with the lowest molar Gibbs energy at the supplied composition. For a mixture this is homogeneous root selection, not a flash or a global phase-stability calculation.

The bubble solver solves both component fugacity equations using damped Newton steps, with successive substitution as a fallback and multiple parameter-dependent initial guesses. It requires normalized vapor composition, pressure-consistent density roots, and distinct mechanically stable liquid and vapor densities. Pure endpoints use equality of pure-fluid Gibbs energies.

Invalid inputs raise `ArgumentError`. Unsuccessful state and bubble calculations return `converged=false` and NaN thermodynamic results. Always check this field. Critical or difficult equilibria can fail to converge. A converged bubble result establishes the stated vapor-liquid equations; liquid-liquid competition is not assessed.

Fixed-density pressure evaluation permits zero density and negative calculated pressure. It reports mechanical stability separately.

## Self-checks and frozen-delivery note

Run the supplied checks with:

```julia
using Pkg
Pkg.test()
```

`test/runtests.jl` checks the 20 supplied public rows with tolerances accounting for displayed rounding, input validation, the dilute limit, pressure round trips, component-order invariance, pure-mixture limits, thermodynamic identities, and bubble fugacity equality.

For this frozen tool-free delivery, compilation and numerical tests were not executed. Reasoning-based review covered coefficient transcription, SI conversions, the regular zero-density form, first and second derivative rules, unconstrained composition derivatives, entropy reference conventions, stable-root selection, and rejection of collapsed bubble solutions.