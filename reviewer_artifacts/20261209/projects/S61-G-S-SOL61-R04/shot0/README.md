# PCSAFT

Self-contained Julia implementation of non-associating PC-SAFT for one or two components, using explicit parameters and no runtime dependencies.

The model follows Gross and Sadowski, *Industrial & Engineering Chemistry Research* **40** (2001), 1244–1260, DOI 10.1021/ie0003887, and the supplied Gross Fortran implementation. Association and polar terms are excluded.

## Usage

Start Julia with `julia --project=.` and load `using PCSAFT`.

For a methane–propane mixture:

    T = 300.0
    P = 2.0e6
    x = [0.4, 0.6]
    m = [1.0, 2.0020]
    sigma = [3.7039, 3.6184]
    epsilon = [150.03, 208.11]
    mass = [16.0425, 44.0956]
    kij = zeros(2, 2)

    state = evaluate_state(T, P, x, m, sigma, epsilon, mass, kij, "stable")
    pressure = evaluate_pressure(T, 1000.0, x, m, sigma, epsilon, kij)
    bubble = bubble_point(T, x, m, sigma, epsilon, mass, kij)

Check `converged` before using results. `lnphi` contains natural logarithms of fugacity coefficients; obtain coefficients with `exp.(state.lnphi)`.

Temperatures are K, pressures Pa, molar densities mol/m³, mass densities kg/m³, energies J/mol, and entropies J/(mol K). Input molar masses are g/mol and `sigma_A` is angstrom. Energies `epsilon_K` are epsilon/k in K. The implementation uses R = 8.31446261815324 J/(mol K), Avogadro’s constant = 6.02214076e23 mol⁻¹, and Julia’s π.

Compositions must be nonnegative and sum to one within 1e-8; roundoff is normalized. All parameter vectors have the same length. Segment numbers, diameters, energy parameters and molar masses must be positive. `kij` must be finite, symmetric and have zero diagonal. Inputs are copied, and there is no mutable global calculation state.

## Thermodynamic conventions

`Z` is the complete compressibility factor, including the ideal contribution of one. `Ares_J_mol` is residual Helmholtz energy at the calculated temperature and density. `Hres_J_mol` is the residual enthalpy.

The supplied public entropy values use an ideal-gas reference at the same temperature and density. This follows from their numerical identity:

    Sres = (Hres - Ares)/T - R*(Z - 1)

Consequently, `Sres_J_mol_K` uses that convention. The additional `Sres_PT_J_mol_K` implements the same-temperature, same-pressure convention in paper equation A.48:

    Sres_PT = Sres + R*log(Z)

`Gres_J_mol` and fugacity coefficients use the pressure reference, so `Gres_J_mol = Hres_J_mol - T*Sres_PT_J_mol_K`.

## Numerical behavior

A single residual Helmholtz expression supplies pressure, pressure slope, temperature derivatives and unconstrained composition derivatives through internal forward differentiation. The corrected inverse in equation A.11 and the full-precision Fortran dispersion coefficients are retained. A density-regular form and `log1p` give an exact zero-density limit.

Density searches locate spinodals, bracket pressure roots below hard-sphere close packing, and discard negative-slope roots. `"vapor"` selects the lowest remaining density and `"liquid"` the highest; either selects the unique root when only one exists. `"stable"` selects the smallest homogeneous Gibbs energy at the specified composition. It does not perform a global mixture phase-stability analysis.

Bubble calculations enforce both component fugacity equalities using pressure and vapor-composition iteration. Pure endpoints use equal Gibbs energies of distinct density roots. Homogeneous fixed points are rejected. Nonexistence and unsuccessful numerical searches return `converged=false` with NaN result fields; invalid inputs raise explanatory errors. Near criticality or for extreme parameters, a bounded numerical search can fail.

## Delivery and self-checks

The discovery manifest is `submission.toml`; its entry file is `src/PCSAFT.jl`, defining module `PCSAFT`.

Run the included checks with `julia --project=. -e 'using Pkg; Pkg.test()'`. They cover the twenty supplied public states, thermodynamic identities, temperature derivatives, component permutation, validation, pure saturation, binary fugacity equality and pressure closure.

The frozen attempt permitted no tools: compilation and tests were not executed. Reasoning-based review checked units, differentiation rules, mixing sums, the A.11 correction, entropy references, root selection, iteration bounds and rejection of homogeneous bubble solutions.