# TitanPCSAFT

A self-contained Julia implementation of non-associating PC-SAFT for one or two components. Inputs are explicit component parameters. Runtime code does not consult a compound database or public reference table.

Julia 1.9 or later is required. Only Julia standard libraries are used.

## Usage

From the project directory, start Julia with `julia --project=.` and run:

```julia
using TitanPCSAFT

x = [0.2, 0.8]
m = [1.2414, 1.0]
sigma_A = [3.2992, 3.7039]
epsilon_K = [89.223, 150.030]
molar_mass_g_mol = [28.0134, 16.0425]
kij = [0.0 0.03; 0.03 0.0]

s = evaluate_state(
    110.0, 1.5e5, x, m, sigma_A, epsilon_K,
    molar_mass_g_mol, kij, "liquid")

if s.converged
    p = evaluate_pressure(
        110.0, s.rho_mol_m3, x, m, sigma_A, epsilon_K, kij)
end

b = bubble_point(
    110.0, x, m, sigma_A, epsilon_K, molar_mass_g_mol, kij)
```

The interoperability manifest is `submission.toml`; its entry file is `src/TitanPCSAFT.jl`, defining module `TitanPCSAFT`.

## Inputs and outputs

Temperature is K, pressure Pa, molar density mol/m³, and molar mass input g/mol. `sigma_A` is in angstrom; `epsilon_K` is epsilon divided by Boltzmann's constant, in K. Composition must be nonnegative and sum to one. All vectors use the same component order. `kij` must be finite, symmetric, and have zero diagonal. Roundoff within the documented input tolerance is removed from already normalized compositions.

`evaluate_state` returns `rho_mol_m3`, `Z`, `Ares_J_mol`, `Hres_J_mol`, `Sres_J_mol_K`, `lnphi`, and `converged`. Additional fields include mass density in kg/m³ and pressure-reference residual entropy.

`evaluate_pressure` returns `P_Pa`, total `Z`, `Ares_J_mol`, and `converged`. It evaluates the mathematical EOS at the supplied density, including mechanically unstable densities when they lie within the packing range.

`bubble_point` returns `P_Pa`, normalized `y_vapor`, `rho_liquid_mol_m3`, `rho_vapor_mol_m3`, and `converged`. Binary pure-composition endpoints and one-component inputs use pure saturation.

Invalid inputs raise `ArgumentError`. Unsuccessful numerical calculations return `converged=false`, NaN required results, and an explanatory `message`. Always check `converged` before using results.

## Scientific conventions

The model follows Gross and Sadowski, *Industrial & Engineering Chemistry Research* 40 (2001), 1244–1260, DOI [10.1021/ie0003887](https://doi.org/10.1021/ie0003887), particularly Appendix A and Table 1.

Reduced residual Helmholtz energy is `a = Ares/(R*T)`. Density and composition derivatives give total compressibility and residual chemical potentials; `lnphi = mu_res/(R*T) - log(Z)`. Temperature derivatives hold density, composition, and the supplied `kij` fixed.

The supplied public entropy values use an ideal gas at the same temperature and density:

- `Sres_J_mol_K = R*(-T*da/dT - a)`.
- `Sres_PT_J_mol_K = Sres_J_mol_K + R*log(Z)` uses the same-temperature, same-pressure ideal gas.
- `Hres_J_mol = R*T*(-T*da/dT + Z - 1)`.

These satisfy `Hres - T*Sres = Ares + R*T*(Z-1)` for the density-reference entropy. For pressure-reference entropy, the right side also contains `-R*T*log(Z)`.

Constants are `R = 8.31446261815324 J/(mol K)` and `NA = 6.02214076e23 mol⁻¹`. Boltzmann's constant is consistently `R/NA`; one angstrom is `1e-10 m`. The public table's displayed compressibility field was `Z-1`; this implementation returns total `Z`.

The hard-sphere contact function uses the squared denominator in Eq. A.7. Differentiating the complete chain energy includes the explicit chain composition term omitted from printed Eq. A.35. The implementation uses reciprocal `C1` and negative `C2`.

## Solvers and scope

Pressure–temperature calculations isolate density roots and refine them with bracketed iteration. Pressure-slope minima are refined to help detect narrow spinodal intervals. `"vapor"` chooses the lowest mechanically stable density root, `"liquid"` the highest, and `"stable"` the lowest homogeneous Gibbs energy. A single admissible root may satisfy any of these requests. Stable selection is among homogeneous roots and does not perform a mixture flash.

Bubble calculations solve common pressure and equality of both component chemical potentials using transformed density and composition variables, damped Newton steps, and multiple initial guesses. Reported solutions must satisfy equilibrium residuals, the liquid and vapor branch rules, positive pressure, and distinct mechanically stable densities. If several verified solutions are found, the lowest pressure is returned. Failure to find a solution is reported explicitly; it is not proof that coexistence is impossible. A critical or numerically degenerate equal-phase solution is not reported as distinct coexistence.

The admissible packing range is below `pi/(3*sqrt(2))`, following the supplied paper. Association, polar contributions, ideal-gas heat-capacity models, and alkanofer transport are outside this project's scope.

## Self-checks

Run the included tests with:

```julia
using Pkg
Pkg.test()
```

Alternatively, run `julia --project=. test/runtests.jl`.

Checks cover the 20 supplied public states, finite-difference thermodynamic identities, chemical-potential derivatives, pressure round trips, component permutation, dilute limits, cryogenic density branches, binary coexistence, pure endpoints, arbitrary explicit parameters, and invalid inputs. Public fixtures appear only under `test/`; comparison tolerances allow for displayed rounding and historical constants.

The project received a reasoning-based consistency review. Compilation and numerical self-checks were not executed in the frozen tool-free delivery environment.

The scientific implementation was developed from the supplied Gross–Sadowski equations and the Titan Fortran material by Daniel Cordier. Titan parameter examples use the supplied frozen study values; no reference-case values are embedded in runtime calculations.