# PCSAFT

Self-contained Julia implementation of nonassociating PC-SAFT for one or two components. All calculations use explicit parameters. No compound database, external package, service, executable, or thermodynamic lookup table is used by the implementation.

The evaluator entry is described by `submission.toml`: module `PCSAFT`, file `src/PCSAFT.jl`, and functions `evaluate_state`, `evaluate_pressure`, and `bubble_point`. Julia 1.8 or later is supported.

## Repair

The disclosed failures identify an entropy reference-state mismatch. The previous implementation returned entropy relative to an ideal gas at the same temperature and pressure. The supplied public entropy values instead use an ideal gas at the same temperature and molar volume. Their differences agree with the `R*ln(Z)` conversion in Gross and Sadowski equation A.47, within the displayed reference precision.

The repair removes that conversion from `Sres_J_mol_K`. Documentation and entropy identity checks now use the supplied volume-based convention. The Helmholtz expression, derivatives, enthalpy, fugacity coefficients, density searches, and equilibrium algorithms are unchanged.

## Inputs and outputs

Arguments are in the same component order. Mole fractions must be finite, nonnegative, and sum to one within `1e-8`; accepted compositions are normalized to remove rounding error. Exact zero fractions are supported.

- `T_K`: positive temperature in K.
- `P_Pa`: positive pressure in Pa.
- `rho_mol_m3`: molar density in mol/m³; zero is accepted by the pressure function.
- `m`: positive dimensionless segment numbers, including values below one.
- `sigma_A`: positive segment diameters in angstrom.
- `epsilon_K`: positive segment energies divided by Boltzmann's constant, in K.
- `molar_mass_g_mol`: positive molar masses in g/mol.
- `kij`: finite symmetric matrix with zero diagonal. Symmetry and diagonal rounding tolerances are `1e-12`.
- `phase`: `"stable"`, `"vapor"`, or `"liquid"`.

`evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K, molar_mass_g_mol, kij, phase)` returns a named tuple containing `rho_mol_m3`, `Z`, `Ares_J_mol`, `Hres_J_mol`, `Sres_J_mol_K`, `lnphi`, and `converged`. Additional fields give `P_Pa`, `rho_mass_kg_m3`, and the requested phase. `lnphi[i]` is the natural logarithm of the fugacity coefficient; the coefficient itself is `exp(lnphi[i])`.

`Sres_J_mol_K` uses an ideal gas at the same temperature, molar volume, and composition. To obtain entropy relative to an ideal gas at the same temperature and pressure, use `state.Sres_J_mol_K + R*log(state.Z)`.

`evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)` returns `P_Pa`, `Z`, `Ares_J_mol`, and `converged`. A fixed-density evaluation can return negative pressure in an unstable region of the isotherm. Densities at or above the closest-packing limit are rejected.

`bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K, molar_mass_g_mol, kij)` returns `P_Pa`, normalized `y_vapor`, `rho_liquid_mol_m3`, `rho_vapor_mol_m3`, and `converged`. It also supports a single component or an exact binary composition endpoint through a pure saturation calculation.

Invalid inputs raise `ArgumentError`. An unresolved numerical calculation returns the required numerical fields as `NaN`, `converged=false`, and an explanatory `message`. Check `converged` before using numerical results.

## Usage

From this project directory, start Julia with `julia --project=.` and run:

```julia
using PCSAFT

m = [1.0]
sigma = [3.7039]
epsilon = [150.03]
mass = [16.0425]
kij = zeros(1, 1)

s = evaluate_state(298.15, 1.0e6, [1.0], m, sigma, epsilon,
                   mass, kij, "stable")
if s.converged
    p = evaluate_pressure(298.15, s.rho_mol_m3, [1.0],
                           m, sigma, epsilon, kij)
    println((density=s.rho_mol_m3, Z=s.Z, lnphi=s.lnphi,
             pressure_check=p.P_Pa))
end

b = bubble_point(110.0, [0.25, 0.75], [1.2414, 1.0],
                  [3.2992, 3.7039], [89.223, 150.03],
                  [28.0134, 16.0425], [0.0 0.03; 0.03 0.0])
if b.converged
    println((pressure=b.P_Pa, vapor_composition=b.y_vapor))
end
```

A dependency-free evaluator can instead use `include("src/PCSAFT.jl")` followed by `using .PCSAFT`.

## Equations and conventions

The model follows Gross and Sadowski, *Industrial & Engineering Chemistry Research* 40 (2001), 1244–1260, specifically Appendix A and Table 1. It contains the hard-chain reference and first- and second-order dispersion contributions, with Lorentz–Berthelot combining rules and explicit binary interaction parameters. Association and polar terms are outside scope.

Constants are `R = 8.31446261815324 J/(mol K)`, `N_AV = 6.02214076e23 mol⁻¹`, and `k_B = R/N_AV`. Internal lengths are in angstrom; molecular number density is `rho_mol_m3 * N_AV * 1e-30` in angstrom⁻³. The maximum physical packing fraction is `π/(3√2)`.

Let `a = Ares/(RT)`. An internal differentiation scalar evaluates first derivatives in log density, temperature, and independent mole fractions, together with curvature in log density. The same Helmholtz expression supplies all thermodynamic derivatives:

- `Z = 1 + ∂a/∂ln(rho)`.
- `Ares = RT*a`.
- `Hres = RT*(-T*a_T + Z - 1)`.
- `Sres(v,T) = R*(-T*a_T - a)`, returned as `Sres_J_mol_K`.
- `Sres(P,T) = Sres(v,T) + R*ln(Z)`.
- `lnphi_i = a + Z - 1 + a_xi - sum(x_j*a_xj) - ln(Z)`.

The temperature derivative holds molecular density and composition fixed. Composition derivatives hold temperature and molecular density fixed and treat mole fractions as independent variables before applying the weighted-sum correction. Differentiating the full chain sum includes its explicit component term, which is absent from the displayed A.35. Contact denominators follow A.7; differentiating C1 automatically gives the negative sign of A.31.

For the returned entropy convention,
`Hres - T*Sres_J_mol_K = Ares + RT*(Z - 1)`.
Residual Gibbs energy at the same temperature and pressure remains
`Gres = Ares + RT*(Z - 1 - ln(Z)) = RT*sum(x .* lnphi)`.
It also equals `Hres - T*Sres(P,T)`.

The returned `Z` is total compressibility. The supplied public reference's displayed compressibility field is `Z-1`, so validation uses its derived total `Z`.

Density-independent moment ratios remove the zero-density divisions in A.6. Contact logarithms use `log1p(g-1)` for dilute-limit accuracy.

## Numerical behavior

Pressure turning points are located using the pressure slope and refinement of sampled slope extrema. Pressure roots are bracketed between turning points and refined by safeguarded Newton iteration. The pressure residual tolerance is approximately `2e-10` relative.

Vapor and liquid select the lowest and highest mechanically stable density roots, respectively. When only one such root exists, both labels select that root. `"stable"` selects the minimum residual Gibbs energy among homogeneous roots at the specified composition; it does not perform a mixture flash or a global liquid-liquid stability analysis.

The binary bubble solver enforces both component fugacity equalities using log pressure and vapor-composition log odds, numerical Jacobians, damping, and multiple parameter-derived initial estimates. Accepted solutions have log-fugacity residuals at most `1e-8`, distinct liquid and vapor densities, and branches whose homogeneous Gibbs energies are minimal at their respective compositions. Pure saturation uses equal Gibbs energies of distinct pressure roots.

The searches are bounded and use Float64 arithmetic. Near-critical phase collapse, an unresolved branch, or an equilibrium outside the physical density domain produces an explicit unsuccessful result. The bubble calculation is a vapor-liquid solver, not a general multiphase flash.

## Self-checks and finalization record

Run the included checks with `julia --project=. test/runtests.jl`, or use Julia's standard `Pkg.test()` workflow. The test suite uses only the standard-library `Test` module.

Checks cover all 20 supplied public states with tolerances allowing reference rounding, pressure/state consistency, dilute and zero-density limits, finite-difference thermodynamic identities, both entropy reference conventions, residual Gibbs identities, component permutation, zero fractions, segment numbers below one, pure saturation, density-branch selection, binary bubble equilibrium residuals, and invalid inputs. Public identifiers and expected values occur only in the validation files.

The finalized manifest is `submission.toml`; its entry file is `src/PCSAFT.jl`. The entropy correction and corresponding identities were reviewed analytically against the supplied failure report and equations A.47–A.50. Compilation and numerical self-checks were not executed during this tool-free repair.