# PCSAFT

Self-contained Julia implementation of non-associating Gross–Sadowski PC-SAFT for one or two components. Only Julia standard libraries are required.

The manifest is `submission.toml`; the entry file is `src/PCSAFT.jl`, defining module `PCSAFT`.

## Usage

Launch Julia with `julia --project=.`:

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
    println(s.Sres_J_mol_K)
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

Alternatively, use `include("src/PCSAFT.jl"); using .PCSAFT`.

Inputs use K, Pa, mol/m³, and g/mol for the explicitly named molar-mass input. Segment diameter is in angstrom; energy is epsilon/k in K. Outputs use mol/m³, kg/m³, J/mol, and J/(mol K). Compositions must sum to one within `1e-8`; roundoff within that tolerance is normalized. Binary interaction matrices must be symmetric with zero diagonal.

`Z` includes its ideal contribution. `lnphi` is the logarithm of the fugacity coefficient.

The gas constant is exactly `8.31446261815324 J/(mol K)`. Avogadro's constant is `6.02214076e23 mol⁻¹`; Boltzmann's constant is their quotient. Molecular number density in angstrom⁻³ is molar density times Avogadro's constant times `1e-30`.

## Entropy convention and repair

The disclosed entropy discrepancies identify a reference-state mismatch. The public `Sres_J_mol_K` values use the ideal gas at the same temperature, density, and composition. With `a = Ares/(RT)` and a temperature derivative at fixed density, this entropy is:

```text
Sres_J_mol_K = R*(-T*da/dT - a)
```

The prior artifact returned the entropy relative to an ideal gas at the same temperature and pressure, adding `R*log(Z)`. Equation A.47 of the supplied paper relates these two conventions. Removing that reference conversion from the required entropy output addresses the disclosed failures through a general thermodynamic formula.

The same-pressure entropy remains available as `Sres_TP_J_mol_K`:

```text
Sres_TP_J_mol_K = Sres_J_mol_K + R*log(Z)
Gres_J_mol = Hres_J_mol - T*Sres_TP_J_mol_K
```

`Ares_J_mol` uses the same-temperature, same-density ideal-gas reference. `Gres_J_mol` and fugacity coefficients use the same-temperature, same-pressure reference. Ideal-gas enthalpy depends only on temperature, so this entropy reference conversion does not change `Hres_J_mol`.

## Numerical behavior

All properties derive from one residual Helmholtz expression. Internal scalar forward differentiation provides density derivatives through second order, temperature derivatives at fixed density, and binary composition derivatives.

Density calculations locate mechanical spinodals, bracket stable branches, and use safeguarded Newton iteration. `"vapor"` selects the lowest density root, `"liquid"` the highest, and `"stable"` the minimum Gibbs energy among mechanically stable homogeneous roots. When only one root exists, all three selections use it. This homogeneous selection does not perform a mixture flash or global composition stability analysis.

Binary bubble calculations enforce pressure and chemical-potential equality with independent phase densities and vapor composition. Pure saturation supplies parameterized starting estimates; additional starts handle asymmetric mixtures. Distinct phases, positive pressures, mechanical stability, and density branches are checked before success is reported. Pure composition endpoints use pure-fluid saturation.

Invalid inputs raise `ArgumentError`. Unresolved calculations return `converged=false` with NaN fields. Bubble convergence is a local coexistence result without a global tangent-plane stability proof. Near-critical conditions, extreme parameter ratios, and numerical underflow can remain unresolved. Association and polar interactions are outside scope.

Fixed-density evaluation permits unstable regions and negative calculated pressures. Its `converged` field reports successful equation evaluation; `mechanically_stable` reports the pressure slope independently. Zero density returns the ideal-gas limit. Packing fractions at or above the segment close-packing bound are rejected.

## Scientific provenance

The implementation follows Gross and Sadowski, *Industrial & Engineering Chemistry Research* **40** (2001), 1244–1260, DOI `10.1021/ie0003887`, especially Appendix A. Dispersion constants use the full precision supplied Fortran values.

The missing inverse in printed A.11 is included as specified in the Fortran comments. The hard-sphere Helmholtz expression is rearranged to be regular at zero density. Caloric outputs are computed directly, avoiding uninitialized caloric propagation in the supplied outer routine. There are no component-name lookups or case-specific adjustments.

## Checks

Run:

```text
julia --project=. test/runtests.jl
```

The tests cover all 20 supplied public densities, Helmholtz energies, enthalpies, and entropies; both entropy reference conventions; ideal-gas limits; pressure inversion; independent finite-difference derivatives; Gibbs/fugacity consistency; component-order invariance; invalid inputs; and pure-equivalent binary coexistence.

This repair was reviewed algebraically against A.47–A.50 and the disclosed failure pattern. No tools, compilation, or tests were executed during this frozen repair attempt. The manifest, source, and executable self-checks are included for the runner.