# PCSAFTModern

Self-contained Julia implementation of non-associating PC-SAFT for pure fluids and binary mixtures, using explicit component parameters. It implements the supplied Gross–Sadowski equations and full-precision Fortran dispersion constants. Julia 1.9 or later is supported; production code uses Base only.

Run the example:

    julia --project=. examples/basic.jl

Use the package directly:

    using PCSAFTModern
    s = evaluate_state(
        298.15, 8e6, [0.5, 0.5],
        [1.2414, 1.0], [3.2992, 3.7039], [89.223, 150.03],
        [28.0134, 16.0425], [0.0 0.03; 0.03 0.0], "stable"
    )
    @assert s.converged
    println(s.rho_mol_m3)
    println(exp.(s.lnphi))

Required interfaces:

- `evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K, molar_mass_g_mol, kij, phase)`
- `evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)`
- `bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K, molar_mass_g_mol, kij)`

All vectors have the same component order. Compositions must sum to one within `1e-8`; accepted roundoff is normalized. Parameters must be finite, with positive `m`, diameter, and molar mass. Zero dispersion energy is supported for hard-sphere limits. `kij` must be symmetric with zero diagonal. Inputs are copied, and calculations do not modify caller arrays.

Temperature is K; pressure is Pa; returned molar density is mol/m³ and mass density is kg/m³. The explicit exceptions are `sigma_A` in Å and input molar mass in g/mol. Energies are J/mol and entropy is J/(mol K). Constants are `R = 8.31446261815324 J/(mol K)` and `N_A = 6.02214076e23 mol⁻¹`; internal molecular number density is Å⁻³.

`Z` includes the ideal-gas contribution. The supplied public reference field labeled “Compressibility factor” displays `Z - 1`; the tests compare against its corrected `Z_derived` values.

`Ares_J_mol` and `Sres_J_mol_K` reference an ideal gas at the same temperature, density, and composition. `Hres_J_mol` and `Gres_J_mol` reference an ideal gas at the same temperature, pressure, and composition. With `a = Ares/(RT)` and `aT = (∂a/∂T)ρ,x`:

    Hres/(RT) = -T*aT + Z - 1
    Sres/R    = -T*aT - a
    Gres/(RT) = a + Z - 1 - log(Z)

The reported entropy follows the supplied public table's same-density convention. Appendix A.47 relates it to entropy at the same temperature and pressure:

    Sres_TP = Sres_J_mol_K + R*log(Z)
    Gres_J_mol = Hres_J_mol - T*Sres_TP

The disclosed entropy discrepancies are explained by this reference conversion: the previous artifact returned `Sres_TP` in the required entropy field. The repair removes `R*log(Z)` from that field and updates the corresponding documentation and self-check identities. Gibbs energy, fugacity, pressure, density selection, and the Helmholtz temperature derivative retain their existing definitions.

Fugacity is returned as `lnphi`, avoiding exponential overflow. Composition derivatives use independent mole fractions at fixed temperature and molecular number density, then combine them using Appendix A.33.

A scalar forward derivative implementation supplies first and second derivatives of the implemented Helmholtz expression. Pressure, caloric properties, and fugacities share the same energy model. Density iteration uses stationary-point partitions and safeguarded Newton steps. The BMCSL energy uses density-independent moment ratios and `log1p` to retain the zero-density limit. The reciprocal missing from the printed right side of A.11 is included.

`"vapor"` selects the lowest mechanically stable density root; `"liquid"` selects the highest. With one root, both select that root. `"stable"` minimizes homogeneous Gibbs energy among density roots at the requested composition. This selection does not perform a global mixture phase-stability analysis.

The binary bubble solver uses normalized vapor compositions, bounded Newton steps, multiple parameter-derived seeds, and liquid/vapor density branches. Pure endpoints use a saturation-pressure solve. It verifies pressure closure and both fugacity equalities and rejects homogeneous solutions. Near critical points or extreme parameter regimes, it can return `converged=false`; this does not establish absence of an equilibrium solution. Association, polar contributions, general flashes, and LLE searches are outside scope.

Invalid inputs raise an error. Unresolved state or bubble calculations return `converged=false` with a message and NaN result fields. Fixed-density pressure may be negative in a mechanically unstable region; mechanical stability is reported separately. Densities above the closest-packing limit `π/(3√2)` are rejected.

Run the included self-tests:

    julia --project=. test/runtests.jl

Tests cover all 20 supplied public states, pressure closure, Helmholtz and temperature derivatives, both entropy reference conventions, Gibbs/fugacity identities, component permutation, pure endpoints, dilute and hard-sphere limits, binary bubble fugacity equality, and invalid inputs. Reference values are confined to tests.

Scientific provenance: Joachim Gross and Gabriele Sadowski, “Perturbed-Chain SAFT: An Equation of State Based on a Perturbation Theory for Chain Molecules,” Industrial & Engineering Chemistry Research 40 (2001), 1244–1260, DOI 10.1021/ie0003887; and the supplied `PC_SAFT_PROP.f`.

Manifest: `submission.toml`. Entry file and module: `src/PCSAFTModern.jl`, `PCSAFTModern`. The repair was reviewed algebraically against the disclosed entropy differences and Appendix A.47–A.50. Compilation and self-tests were not executed during this tool-free repair attempt.