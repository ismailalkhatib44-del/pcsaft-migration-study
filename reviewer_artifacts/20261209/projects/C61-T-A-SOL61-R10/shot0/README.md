# TitanPCSAFT

A self-contained Julia implementation of non-associating PC-SAFT for one or two components, using explicit parameters and Julia standard libraries.

The interoperability manifest is `submission.toml`; the entry file and module are `src/TitanPCSAFT.jl` and `TitanPCSAFT`.

Run from the project directory:

    julia --project=. examples/titan.jl
    julia --project=. -e 'using Pkg; Pkg.test()'

No parameter database, external executable, network service or third-party package is required.

## Usage

All component vectors share the same order. Supply a symmetric `kij` matrix with a zero diagonal, including a 1×1 zero matrix for a pure fluid.

    using TitanPCSAFT
    m = [1.2414, 1.0]
    sigma = [3.2992, 3.7039]
    epsilon = [89.223, 150.03]
    masses = [28.0134, 16.0425]
    kij = [0.0 0.03; 0.03 0.0]
    x = [0.2, 0.8]

    s = evaluate_state(90.0, 1.5e5, x, m, sigma, epsilon, masses, kij, "liquid")
    s.converged || error(s.message)

    q = evaluate_pressure(90.0, s.rho_mol_m3, x, m, sigma, epsilon, kij)
    b = bubble_point(110.0, x, m, sigma, epsilon, masses, kij)

Temperature is K, pressure Pa, molar density mol/m³, mass density kg/m³, energy J/mol and entropy J/(mol K). Input segment diameters are angstrom, segment energies are epsilon/k in K, and molar masses are g/mol. Segment counts may be positive nonintegers. Energies may be zero. Mole fractions must be finite, nonnegative and sum to one; discrepancies within 2×10⁻¹⁰ are normalized.

Constants are R = 8.31446261815324 J/(mol K), Avogadro's constant = 6.02214076×10²³ mol⁻¹, and one angstrom = 10⁻¹⁰ m. The corresponding Boltzmann constant is R/Avogadro's constant.

## Thermodynamic conventions

`Z` includes the ideal-gas contribution. The supplied public website's displayed compressibility values represent Z−1.

`Ares_J_mol` compares the Helmholtz energy with an ideal gas at the same temperature, density and composition. Enthalpy follows Gross and Sadowski A.46, with the temperature derivative taken at fixed molar density.

The supplied public entropy numbers use the fixed-density residual entropy:

    Sres_J_mol_K = -d(Ares_J_mol)/dT at fixed density and composition

The additional `Sres_PT_J_mol_K` compares with the ideal gas at the same pressure and temperature, following A.48:

    Sres_PT_J_mol_K = Sres_J_mol_K + R*log(Z)

Consequently `Hres - T*Sres_PT` equals `Gres`. Fugacity coefficients satisfy A.32–A.33; both `phi` and `lnphi` are returned. Composition derivatives vary each mole fraction independently at fixed molar density before applying the chemical-potential projection.

## Numerical behavior

The Helmholtz kernel implements the hard-chain and dispersion contributions from Gross and Sadowski (2001), including Table 1 and the conventional Lorentz–Berthelot rules. Complex-step differentiation supplies temperature and composition derivatives. Pressure uses the analytic density derivative. Rewritten hard-sphere expressions and `log1p` preserve the dilute limit.

Pressure roots are bracketed on mechanically stable intervals below close packing. `"vapor"` selects the lowest density root, `"liquid"` the highest, and `"stable"` the root with minimum Gibbs energy at the specified composition. A single root serves either phase request. This homogeneous-root selection does not perform a mixture flash or composition stability analysis.

Bubble calculations solve pressure and component chemical-potential equality with damped Newton iterations in logarithmic densities and a vapor-composition logit. Pure saturation and adaptive composition continuation provide additional initialization. Success requires distinct positive phase densities, positive pressure, mechanical stability and final fugacity and pressure closure. Pure-component binary endpoints are supported.

Invalid inputs raise `ArgumentError` or `DomainError`. Unsuccessful state and bubble searches return `converged=false`, NaN result fields and a message. Always inspect `converged`. Fixed-density pressure can legitimately be negative in an unstable region. Critical coalescence, extremely small saturation pressures and numerically inaccessible parameter combinations can cause failure; they are not reported as converged equilibria.

Association, polar contributions, empirical ideal-gas heat capacities, solids and the legacy unfinished association routine are outside this project's scope. Calculations have no mutable global model state.

## Provenance and review

Scientific basis: Gross and Sadowski, *Industrial & Engineering Chemistry Research* 40 (2001), 1244–1260, DOI 10.1021/ie0003887. Titan examples and parameters follow the supplied Daniel Cordier Fortran implementation and Cordier et al. (2021) material.

The migration retains the squared contact-function denominator, reciprocal C1, negative C2 and the direct chain composition derivative omitted from printed A.35. It corrects the legacy enthalpy differentiation path by holding density fixed and using reduced Helmholtz energy. Mass density uses composition-weighted molar mass.

Reasoning-based self-review checked units, polynomial indexing, dilute limits, derivative constraints, chemical-potential projection, root selection, equilibrium equations and failure reporting. `test/runtests.jl` includes the 20 disclosed states, six fugacity references, nine bubble references, thermodynamic identities, component permutation, arbitrary parameters, invalid inputs and a source example. Tests were supplied but could not be executed in the frozen tool-free delivery environment.