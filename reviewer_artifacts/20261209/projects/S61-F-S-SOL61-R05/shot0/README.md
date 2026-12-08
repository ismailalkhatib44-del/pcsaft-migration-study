# PCSAFT

A self-contained Julia implementation of the non-associating PC-SAFT model of Gross and Sadowski, *Industrial & Engineering Chemistry Research* 40 (2001), 1244–1260. It supports explicit parameters for one or two components, with no runtime dependencies beyond Julia Base.

The interoperability manifest is `submission.toml`; the entry file is `src/PCSAFT.jl`, defining module `PCSAFT`.

## Usage

Run Julia with this directory as its active project:

```julia
using PCSAFT

m = [1.0000, 2.0020]
sigma = [3.7039, 3.6184]       # angstrom
epsilon = [150.030, 208.110]  # epsilon/k, K
masses = [16.0425, 44.0956]   # g/mol
kij = [0.0 0.0; 0.0 0.0]
x = [0.25, 0.75]

state = evaluate_state(423.15, 8.0e6, x, m, sigma, epsilon,
                       masses, kij, "stable")
fixed = evaluate_pressure(423.15, state.rho_mol_m3,
                          x, m, sigma, epsilon, kij)
bubble = bubble_point(230.0, x, m, sigma, epsilon, masses, kij)

@assert state.converged
println(state.lnphi)
println(state.rho_mass_kg_m3)
```

All external thermodynamic quantities use SI: K, Pa, mol/m³, kg/m³, J/mol, and J/(mol K). The explicitly named `sigma_A` input uses angstrom; the contract's molar-mass input uses g/mol. Component vectors share an order. Compositions must be nonnegative and sum to one within `1e-8`; only that rounding discrepancy is normalized. Parameters `m`, `sigma_A`, `epsilon_K`, and molar masses must be finite and positive. `kij` must be a finite symmetric matrix with zero diagonal.

Constants are `R = 8.31446261815324 J/(mol K)` and `N_A = 6.02214076e23 mol⁻¹`. Molecular number density in angstrom⁻³ is molar density times `N_A * 1e-30`. The implied Boltzmann constant is `R/N_A`.

## Thermodynamic conventions

`Z` is the total compressibility factor, including the ideal contribution of one. `Ares_J_mol` is the Helmholtz departure from an ideal gas at the same temperature and molar density. Enthalpy follows Appendix A, equation A.46.

**`Sres_J_mol_K` is the entropy departure at the same temperature and molar density.** This matches the supplied public reference values. The additional field `Sres_TP_J_mol_K` is the departure at the same temperature and pressure and equals `Sres_J_mol_K + R*log(Z)`, as in equation A.47. Fugacity coefficients and `Gres_J_mol` use the temperature/pressure convention. Fugacity coefficients are returned as `lnphi`; exponentiate these when ordinary coefficients are needed.

Temperature and unconstrained composition derivatives use internal forward differentiation. Pressure is evaluated analytically from the Helmholtz expression. Hard-sphere moment ratios and `log1p` provide a regular zero-density limit.

## Phase selection and failures

Density calculations locate pressure turning points and solve on intervals with positive isothermal pressure slope. `"vapor"` selects the lowest stable density root, `"liquid"` the highest, and `"stable"` the root with the lowest homogeneous Gibbs energy at the specified composition. If only one root exists, all three selectors return it. This root selection does not perform a mixture phase-stability analysis or a flash.

Fixed-density evaluation permits zero density and mechanically unstable or negative-pressure states. Its `converged` flag means the EOS evaluation is finite, not that the specified state is stable. Packing fractions at or above the close-packing bound are rejected.

The binary bubble solver enforces both component fugacity equalities using log pressure and vapor log odds, with EOS-based multiple starts and distinct liquid/vapor densities. Pure-composition endpoints use a bracketed pure-fluid saturation calculation. It is a local vapor/liquid equilibrium solver; it does not certify global stability against liquid/liquid splitting. Difficult or absent equilibria return `converged=false` and a diagnostic message. Invalid inputs raise clear errors. Always check `converged`.

## Self-checks and frozen delivery note

Run the supplied standard-library tests with:

```sh
julia --project=. test/runtests.jl
```

The tests cover all 20 supplied public reference states, SI pressure recovery, caloric and fugacity identities, the dilute limit, invalid inputs, density branches, pure saturation, and a binary bubble equilibrium. Reference values appear only in tests; the implementation has no compound identifiers or case lookup tables.

A reasoning-based review checked equation coefficients, combining rules, density conversion, pressure derivatives, unconstrained composition derivatives, temperature derivatives, entropy conventions, phase-root selection, and exclusion of trivial bubble solutions. No compilation or execution was performed in the tool-free attempt. The runner must execute the provided checks after freezing this artifact.