# PCSAFT

Self-contained, non-associating Gross–Sadowski PC-SAFT for one or two explicitly parameterized components. Requires Julia 1.9 or later and no nonstandard dependencies.

The discovery manifest is `submission.toml`; the entry file is `src/PCSAFT.jl`, defining module `PCSAFT`.

## Usage

Run Julia with `julia --project=.` and use:

```julia
using PCSAFT

x = [0.5, 0.5]
m = [1.2414, 1.0000]
sigma = [3.2992, 3.7039]
epsilon = [89.223, 150.030]
mass = [28.0134, 16.0425]
kij = [0.0 0.03; 0.03 0.0]

s = evaluate_state(298.15, 8e6, x, m, sigma, epsilon, mass, kij, "stable")
s.converged || error(s.message)

p = evaluate_pressure(298.15, s.rho_mol_m3, x, m, sigma, epsilon, kij)

b = bubble_point(
    300.0, [0.5, 0.5],
    [2.0020, 3.0576], [3.6184, 3.7983], [208.110, 236.770],
    [44.0956, 86.1754], zeros(2, 2)
)
```

Inputs use K, Pa, angstrom for `sigma_A`, K for `epsilon_K = epsilon/k`, and g/mol for molecular mass. Compositions must be nonnegative and sum to one, allowing rounding tolerance. Individual zero mole fractions are supported. `kij` must be finite and symmetric with zero diagonal.

Outputs use mol/m³, kg/m³, J/mol, and J/(mol K). Fugacity coefficients are returned as `lnphi` in component order. `Z` includes the ideal-gas contribution; the public reference's displayed compressibility field is `Z - 1`.

Invalid inputs throw descriptive errors. Failed density or bubble searches return `converged=false`; numerical singularities can produce a clear error. A fixed-density calculation can legitimately return negative pressure on a homogeneous EOS branch.

## Thermodynamic conventions

The implementation uses `R = 8.31446261815324 J/(mol K)` and exact Avogadro constant `N_A = 6.02214076e23 mol^-1`. Molecular number density in angstrom^-3 is `rho_mol_m3 * N_A * 1e-30`.

With dimensionless residual Helmholtz energy `a = Ares/(RT)`:

- `Ares_J_mol = RT*a`, relative to the ideal gas at the same temperature and density.
- `Hres_J_mol = RT*(-T*a_T + Z - 1)`.
- `Sres_J_mol_K = -R*(a + T*a_T)`, relative to the ideal gas at the same temperature and density.
- `Sres_TP_J_mol_K = Sres_J_mol_K + R*log(Z)`.
- `Gres_J_mol = RT*(a + Z - 1 - log(Z))`, relative to the ideal gas at the same temperature and pressure.

Temperature derivatives hold density and composition fixed.

The supplied public entropy values use the fixed-density reference. This is distinguishable from Appendix A.48's fixed-pressure reference by `R*log(Z)`. Both outputs are provided explicitly; the contract's `Sres_J_mol_K` follows the public values.

## Equations and numerics

Source: Gross and Sadowski, *Industrial & Engineering Chemistry Research* 40 (2001), 1244–1260, DOI 10.1021/ie0003887, supplied in the task packet.

The implementation uses Table 1, the hard-chain Helmholtz contribution, both dispersion orders, temperature-dependent diameters, and Lorentz–Berthelot combining rules. There are no association or polar contributions and no component-name lookup.

Pressure follows Appendix A.24–A.31. A small internal forward-mode derivative implementation differentiates the Helmholtz expression for temperature and unconstrained composition derivatives, and differentiates pressure for mechanical stability. Consequently, differentiation includes the explicit chain-weight derivative omitted from the printed A.35. The dispersion composition derivative is taken from A.10, avoiding the erroneous hard-sphere label on A.38.

Moment ratios and `log1p` give a regular dilute limit, including exactly zero density.

Density searches locate spinodals and solve pressure on mechanically stable intervals below the close-packing limit. `"vapor"` selects the smallest available stable density, `"liquid"` the largest, and `"stable"` the root with lowest homogeneous molar Gibbs energy at the specified composition. When only one root exists, all three choices select it. `"stable"` does not perform a mixture flash or establish stability against composition changes.

Binary bubble calculations solve both fugacity equalities in log pressure and vapor-composition log odds, using safeguarded finite-difference Newton steps, fugacity substitution, and multiple parameter-based initializations. Density branches are solved independently. Pure composition endpoints use pure-fluid saturation. Identical-phase solutions are rejected.

The finite spinodal grid and multistart solver do not guarantee discovery of every branch or equilibrium for extreme parameters, very low saturation pressures, or states extremely close to criticality. Distinct phase densities separated by less than approximately one part in 100,000 are not accepted as a binary bubble point. Bubble results establish local vapor–liquid equilibrium, without a global liquid–liquid or multiphase stability analysis.

## Self-checks

Run `julia --project=. test/runtests.jl`.

The included tests cover all 20 supplied rounded public reference rows, pressure inversion, independent finite-difference thermodynamic identities, composition permutation, dilute limits, invalid inputs, binary fugacity equality, and a pure-composition saturation endpoint. Reference data appear only in tests.

This submission was prepared without tools or execution. Reasoning-based review checked the constants, SI conversions, Helmholtz/pressure consistency, composition derivatives, entropy reference distinction, phase selection, and failure handling. Compilation and numerical test results are not claimed.