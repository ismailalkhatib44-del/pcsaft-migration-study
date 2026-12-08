# PCSAFT

A self-contained Julia implementation of non-associating PC-SAFT for one or two components. It implements the hard-chain and dispersion Helmholtz energies from Gross and Sadowski, Industrial & Engineering Chemistry Research 40 (2001), 1244–1260, DOI 10.1021/ie0003887, Appendix A and Table 1.

Only Julia standard libraries are used. No component database, reference-state lookup, external executable, or thermodynamic dependency is used by the implementation.

## Loading and inputs

From the project directory, start Julia with `julia --project=.` and run `using PCSAFT`. Alternatively, include `src/PCSAFT.jl` and run `using .PCSAFT`.

All component arrays share the same order. Supply:

- Temperature in K and pressure in Pa.
- Molar density in mol/m3.
- Positive segment numbers `m`.
- Positive diameters `sigma_A` in angstrom.
- Positive segment energy parameters `epsilon_K = epsilon/k` in K.
- Positive molar masses in g/mol.
- Nonnegative mole fractions summing to one.
- A finite symmetric interaction matrix `kij` with zero diagonal.

Composition sums within 1e-8 of one are normalized to remove rounding error. Other unnormalized compositions are rejected.

Constants are `R = 8.31446261815324 J/(mol K)` and `AVOGADRO = 6.02214076e23 mol^-1`. One angstrom is exactly 1e-10 m. The corresponding Boltzmann constant is R/AVOGADRO.

For an N2/CH4 example, define:

    x = [0.5, 0.5]
    m = [1.2414, 1.0]
    sigma = [3.2992, 3.7039]
    epsilon = [89.223, 150.030]
    mw = [28.0134, 16.0425]
    kij = [0.0 0.03; 0.03 0.0]

Evaluate a state with:

    s = evaluate_state(298.15, 2e6, x, m, sigma, epsilon, mw, kij, "stable")

Evaluate pressure at its density with:

    p = evaluate_pressure(298.15, s.rho_mol_m3, x, m, sigma, epsilon, kij)

Evaluate a bubble point with:

    b = bubble_point(110.0, x, m, sigma, epsilon, mw, kij)

Check `converged` before using numerical results. Invalid inputs throw clear errors. Unsuccessful state or equilibrium searches return `converged=false`, NaN result fields, and a status message.

## Thermodynamic conventions

Let a = Ares/(nRT), with derivatives at fixed composition:

- Z = 1 + rho * da/drho.
- Ares = RTa.
- Hres = RT[-T * da/dT + Z - 1].
- Required `Sres_J_mol_K` = R[-a - T * da/dT], relative to the ideal gas at the same temperature and molar density. This matches the supplied public entropy values.
- Additional `Sres_TP_J_mol_K` = Sres_J_mol_K + R ln(Z), relative to the ideal gas at the same temperature and pressure, as in Appendix A.48.
- `Gres_J_mol` = RT[a + Z - 1 - ln(Z)].
- Fugacity coefficients use the same-temperature, same-pressure ideal-gas reference of Appendix A.32–A.33.

The state result includes both `phi` and `lnphi`, mass density in kg/m3, and the relative pressure residual. Molar mass affects mass density but does not enter this EOS.

## Numerical methods and scope

First-order forward differentiation of the Helmholtz energy supplies temperature, density, and unconstrained composition derivatives. Composition derivatives include the explicit chain-bond contribution. A second-order density jet supplies pressure and its derivative without finite differences.

The hard-sphere energy uses moment ratios and `log1p` to retain the zero-density limit. Dispersion polynomials use Horner evaluation. Unlike-segment diameter and energy use Lorentz–Berthelot rules with the specified interaction parameter.

Density searches scan for spinodals using analytic dP/drho, then bisect pressure roots between extrema. A logarithmic dilute grid and a linear condensed grid cover packing fractions below pi/(3sqrt(2)). Numerically unresolved roots or roots outside this range produce failure.

`"vapor"` selects the smallest mechanically stable density root; `"liquid"` selects the largest. `"stable"` minimizes molar Gibbs energy among mechanically stable roots at the prescribed composition. If only one root exists, both branch requests return it. This selection does not perform a mixture stability analysis over alternative compositions.

Bubble calculations solve pressure equality and component chemical-potential equality using damped Newton iterations in logarithmic densities and vapor composition odds. Multiple parameter-based starting points are used. Final verification requires positive pressure, mechanically stable distinct phases, the requested density branches, and small pressure and fugacity residuals. Pure-fluid saturation and binary endpoints are also supported. A critical state with coincident phase densities is not reported as a bubble point.

Association, polar terms, solids, general flash calculations, and liquid-liquid equilibrium are outside scope. Arbitrarily close spinodals or critical states may exceed the resolution of the density search and should be treated according to the reported convergence status.

## Self-tests and finalization

Run `julia --project=. test/runtests.jl`.

The tests include all 20 supplied density/Z/caloric references, all six fugacity references, and all nine binary bubble references. Additional checks cover finite-difference thermodynamic derivatives, component ordering, density branch selection, the zero-density limit, and invalid inputs. Reference values appear only in the test file.

Finalization note: `submission.toml` identifies module `PCSAFT` and entry file `src/PCSAFT.jl`. A reasoning-based review checked equations, differentiation, constants, units, entropy references, validation, phase selection, and equilibrium failure handling. The tests were included but were not executed in the frozen tool-free environment.