# PCSAFT

Self-contained Julia implementation of non-associating PC-SAFT for one or two components, using Gross and Sadowski (2001), DOI 10.1021/ie0003887, Table 1 and Appendix A. Only Julia standard libraries are used. Parameters are explicit; there is no compound database or fixture-specific calculation.

The interoperability manifest is `submission.toml`; its entry file is `src/PCSAFT.jl`, module `PCSAFT`.

## Usage

From the project directory, start `julia --project=.`:

```julia
using PCSAFT

m = [1.2414, 1.0]
sigma = [3.2992, 3.7039]       # angstrom
epsilon = [89.223, 150.03]    # epsilon/k, kelvin
mass = [28.0134, 16.0425]     # g/mol
kij = [0.0 0.03; 0.03 0.0]
x = [0.5, 0.5]

s = evaluate_state(298.15, 8e6, x, m, sigma, epsilon, mass, kij, "stable")
@assert s.converged
s.rho_mol_m3, s.Z, s.Ares_J_mol, s.Hres_J_mol, s.Sres_J_mol_K, s.lnphi

p = evaluate_pressure(298.15, s.rho_mol_m3, x, m, sigma, epsilon, kij)
@assert p.converged

b = bubble_point(300.0, [0.4, 0.6],
                 [2.0020, 3.0576], [3.6184, 3.7983],
                 [208.11, 236.77], [44.0956, 86.1754], zeros(2,2))
if b.converged
    println((b.P_Pa, b.y_vapor, b.rho_liquid_mol_m3, b.rho_vapor_mol_m3))
else
    println(b.reason)
end
```

Pure-fluid inputs use length-one vectors and a 1×1 `kij` matrix. Zero mole fractions are supported, including binary bubble-point endpoints.

## Units and conventions

External units are K, Pa, mol/m³, kg/m³, J/mol, and J/(mol K). The diameter input `sigma_A` is in angstrom; energy input `epsilon_K` is epsilon/k in K. Molar masses are supplied in g/mol as required by the interface.

Constants are R = 8.31446261815324 J/(mol K), NA = 6.02214076e23 mol⁻¹, and k = R/NA. Internal molecular number density in Å⁻³ equals external molar density times NA×10⁻³⁰.

For reduced residual Helmholtz energy a = Ares/(nRT):

- Z = 1 + rho·a_rho.
- Ares_J_mol = RT·a.
- Hres_J_mol = RT·[-T·a_T + Z − 1].
- Sres_J_mol_K = R·[-a − T·a_T].
- Sres_TP_J_mol_K = Sres_J_mol_K + R·log(Z).
- Gres_TP_J_mol = RT·[a + Z − 1 − log(Z)].

The supplied public entropy table uses the ideal-gas reference at the same temperature and density. `Sres_J_mol_K` therefore follows that convention. `Sres_TP_J_mol_K` supplies the reference at the same temperature and pressure, matching Appendix A.48. Helmholtz energy uses the same-temperature, same-density reference.

Temperature derivatives hold molecular density and composition fixed. Fugacity coefficients are supplied as their natural logarithms, `lnphi`. Their composition derivatives treat mole fractions as independent variables before applying the chemical-potential subtraction in Appendix A.33. Differentiating the full chain expression also retains the explicit composition derivative of its chain weights.

## Numerical behavior

Input dimensions, finite positive parameters, temperatures, pressures, molar masses, composition, and symmetric zero-diagonal `kij` are validated. Compositions must sum to one within 1e-8 and are normalized within that tolerance. Inputs are copied.

Fixed-density pressure accepts vacuum and mechanically unstable homogeneous states. Its `converged` flag means the direct EOS calculation is finite, not that the supplied density is an equilibrium state. Densities at or above the segment packing limit pi/(3sqrt(2)) are rejected.

Density inversion scans dilute and dense packing fractions, refines sampled spinodals, brackets pressure roots, and retains roots with positive isothermal pressure slope. `"vapor"` chooses the lowest density, `"liquid"` the highest, and `"stable"` the lowest homogeneous molar Gibbs energy at the supplied composition. When only one root exists, all three choices return it. Mixture `"stable"` is a selection among homogeneous density roots; it does not perform a global composition stability or flash calculation.

Bubble calculations solve pressure equality and both component chemical-potential equalities with damped Newton iterations and multiple parameter-based initializations. A successful result additionally requires positive pressure, distinct densities, mechanical stability, the outer liquid/vapor density branches, and a fugacity residual check. Pure endpoints use equality of pure-fluid fugacity. No saturation estimate is accepted as a final mixture result without these checks.

Unresolved states return `converged=false`, NaN result fields, and a `reason`. Invalid inputs raise clear errors. Finite scans and multiple starts cannot guarantee discovery of every narrowly separated near-critical root or every equilibrium for extreme parameters.

## Self-checks

Run the supplied tests with:

```text
julia --project=. test/runtests.jl
```

Tests cover all 20 public states with tolerances accommodating displayed rounding, independent finite-difference thermodynamic identities, component permutation, dilute and vacuum limits, zero-composition endpoints, binary bubble fugacity equality, pure saturation, and invalid inputs.

A reasoning-based review checked coefficient transcription, SI conversion, analytical pressure derivatives against the Helmholtz expression, independent composition derivatives, entropy reference conventions, density branch selection, and rejection of trivial bubble solutions. Compilation and runtime tests were not performed in the frozen tool-free attempt.