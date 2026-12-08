# GrossPCSAFT

A self-contained Julia implementation of the non-associating Gross–Sadowski PC-SAFT equation of state for pure fluids and binary mixtures.

The evaluator manifest is `submission.toml`. The entry file is `src/GrossPCSAFT.jl`, which defines module `GrossPCSAFT`. Julia 1.6 or later is supported. Runtime calculations use Julia Base exclusively.

## Usage

Start Julia in the project directory with `julia --project=.` and enter the following commands.

    using GrossPCSAFT

    m = [1.2414, 1.0000]
    sigma = [3.2992, 3.7039]
    energy = [89.223, 150.030]
    mass = [28.0134, 16.0425]
    x = [0.5, 0.5]
    kij = [0.0 0.030; 0.030 0.0]

    s = evaluate_state(298.15, 8e6, x, m, sigma, energy, mass, kij, "stable")
    println(s.rho_mol_m3, " ", s.Z, " ", s.lnphi)

    f = evaluate_pressure(298.15, s.rho_mol_m3, x, m, sigma, energy, kij)
    println(f.P_Pa)

For a propane–hexane bubble calculation, use explicit parameters in the same component order.

    b = bubble_point(300.0, [0.4, 0.6], [2.0020, 3.0576],
                     [3.6184, 3.7983], [208.110, 236.770],
                     [44.0956, 86.1754], zeros(2,2))
    if b.converged
        println(b.P_Pa, " ", b.y_vapor)
    end

A pure fluid uses one-element vectors and `zeros(1,1)` for its interaction matrix.

## Units and conventions

- Temperature is in K, pressure in Pa, and molar density in mol/m³.
- Component parameters are segment number, segment diameter in Å, energy divided by Boltzmann's constant in K, and molar mass in g/mol.
- Mole fractions must be nonnegative and sum to one within `1e-8`. The interaction matrix must be symmetric with zero diagonal.
- The gas constant is 8.31446261815324 J/(mol K). Avogadro's constant is 6.02214076 × 10²³ mol⁻¹. One Å³ equals 10⁻³⁰ m³.
- `Z` includes the ideal-gas contribution of one. `lnphi` contains natural logarithms of fugacity coefficients.
- `Ares_J_mol` is the residual molar Helmholtz energy at the specified temperature and density. `Hres_J_mol` is the residual molar enthalpy.
- `Sres_J_mol_K` uses the fixed-volume ideal-gas reference consistent with the supplied public entropy observations. `Sres_TP_J_mol_K` adds `R*log(Z)` for the pressure-based reference of Appendix A, equation A.48.
- `Gres_J_mol` uses the pressure-based reference. `rho_kg_m3` is mass density in kg/m³.

## Numerical method

The model follows Gross and Sadowski, *Industrial & Engineering Chemistry Research* 40 (2001), 1244–1260, DOI 10.1021/ie0003887, and the supplied Gross Fortran routines. It retains the Fortran dispersion coefficient precision and the documented reciprocal correction to equation A.11.

The implementation evaluates a common residual Helmholtz expression with first and second directional derivatives. The temperature derivative holds molar density fixed. Binary composition derivatives include the explicit chain connectivity contribution.

Density inversion locates mechanically stable intervals and applies safeguarded Newton iteration. `"vapor"` selects the lowest-density admissible root, `"liquid"` the highest, and `"stable"` the minimum residual Gibbs energy among admissible homogeneous roots. A single available root serves all three selections. Homogeneous root selection does not perform a composition-splitting flash.

The bubble solver enforces equal pressure and component fugacities using vapor density and composition as independent variables. It checks branch selection, phase separation, local stability and residuals. Near critical points, exceptionally low vapor pressures, or complicated phase diagrams, the solver may return `converged=false`. A failed search does not establish that equilibrium is physically impossible.

Invalid inputs raise errors. Fixed-density evaluation can return negative pressure on an unstable portion of an isotherm. Packing fractions above the close-packing limit are rejected.

## Verification

Run `julia --project=. test/runtests.jl` from the project directory.

The included tests cover all 20 supplied public observations, pressure round trips, independent finite-difference derivative checks, Gibbs identities, component permutation, phase selection, bubble fugacity equality, the dilute limit, and input validation.

The submission received a reasoning-based review of the equations, derivative transformations, units, entropy conventions, root selection, and interfaces. Compilation and numerical tests were unavailable during the frozen tool-free submission and remain unexecuted.