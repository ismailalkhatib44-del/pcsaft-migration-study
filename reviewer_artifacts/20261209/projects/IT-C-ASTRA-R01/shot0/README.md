# TitanPCSAFT

A self-contained Julia implementation of non-associating PC-SAFT for pure fluids and binary mixtures. All thermodynamic calculations use explicit component parameters. No database, external executable, package dependency, or reference-value lookup is used by the implementation.

Requires Julia 1.9 or later. From the project directory:

    julia --project=. examples/titan.jl
    julia --project=. test/runtests.jl

The interoperability manifest is `submission.toml`; its entry file is `src/TitanPCSAFT.jl` and its module is `TitanPCSAFT`. It can also be loaded directly:

    include("src/TitanPCSAFT.jl")
    using .TitanPCSAFT

## Usage

    x = [0.2, 0.8]
    m = [1.2414, 1.0]
    sigma = [3.2992, 3.7039]
    epsilon = [89.223, 150.030]
    mass = [28.0134, 16.0425]
    kij = [0.0 0.03; 0.03 0.0]

    s = evaluate_state(90.0, 150000.0, x, m, sigma, epsilon,
                       mass, kij, "liquid")
    p = evaluate_pressure(90.0, s.rho_mol_m3, x, m, sigma, epsilon, kij)
    b = bubble_point(110.0, x, m, sigma, epsilon, mass, kij)

Check `converged` before using a result. Outputs are named tuples. Homogeneous states include `lnphi`, so component fugacity in Pa is `x[i] * exp(s.lnphi[i]) * P`.

Temperatures are K, pressures Pa, molar densities mol/m³, mass densities kg/m³, energies J/mol, and entropies J/(mol K). The explicitly named input exceptions are `sigma_A` in angstrom and `molar_mass_g_mol` in g/mol. Segment energy is epsilon divided by Boltzmann's constant, in K.

Inputs must have matching dimensions, normalized nonnegative compositions, positive segment counts and diameters, nonnegative segment energies, and a finite symmetric interaction matrix with zero diagonal. Composition sums within 1e-8 of unity are normalized to remove rounding error. Invalid inputs raise clear exceptions.

## Scientific conventions

The model uses the hard-chain and dispersion Helmholtz terms and universal coefficients supplied in the Titan source, following Gross and Sadowski, Industrial & Engineering Chemistry Research 40 (2001), 1244–1260. Segment diameters are temperature dependent:

    d_i = sigma_i * (1 - 0.12 * exp(-3 * epsilon_i / T))

Unlike-component diameters use the arithmetic mean; energies use the geometric mean multiplied by `1-kij`. The supplied `kij` is constant, including during temperature differentiation.

Constants are `R = 8.31446261815324 J/(mol K)` and the exact Avogadro constant `6.02214076e23 mol^-1`. One angstrom is `1e-10 m`.

Writing `a = Ares/(R*T)` and using molar density rho:

- `Z = 1 + rho * (da/drho)`; reported Z includes the ideal contribution.
- `Hres = R*T*(Z - 1 - T*(da/dT)_rho,x)`.
- `Sres = -R*(a + T*(da/dT)_rho,x)`.
- `mu_res_i/(R*T) = a + Z - 1 + da/dx_i - sum(x_j*da/dx_j)`.
- `lnphi_i = mu_res_i/(R*T) - log(Z)`.

Ares and Sres refer to the ideal gas at the same temperature, molar density, and composition, matching the supplied public table. Hres is relative to the ideal gas at the same temperature. For an entropy departure relative to the ideal gas at the same T and P, add `R*log(Z)` to the returned Sres.

Pressure uses an analytic density derivative. Temperature and independent composition derivatives use complex-step differentiation of the same Helmholtz expression. The hard-sphere expression is rearranged to remain regular at zero density. No finite-difference subtraction is used for caloric properties or chemical potentials.

## Phase calculations and limits

Density calculations locate pressure turning points on a packing-fraction mesh, refine them, and solve on increasing-pressure branches with safeguarded Newton iteration. `"vapor"` selects the lowest-density root; `"liquid"` selects the highest-density root. When only one root exists, both labels select it. `"stable"` selects the root with minimum homogeneous Gibbs energy at the specified composition.

Bubble calculations solve both component fugacity equalities in log pressure and vapor logit coordinates. Damped Newton iteration, a successive-substitution fallback, and multiple physical initial estimates are used. Pure composition endpoints use a saturation calculation. Identical-phase solutions are rejected.

The stable-root selector is a homogeneous density-root comparison, not a global mixture phase-stability or liquid-liquid flash calculation. Very near critical points, unresolved closely spaced spinodals or nearly identical phases can cause a calculation to report failure. The density search stops at packing fraction `1-1e-8`. Bubble calculations return `converged=false` if no distinct solution is resolved; this alone does not prove that equilibrium is impossible.

Association, polar terms, solids, and empirical ideal-gas heat capacities are outside this contract. The unfinished association routine and empirical heat-capacity substitutions in the original Fortran are not carried into the thermodynamic model.

## Migration review and validation

The implementation was reviewed by reasoning against the supplied source and contract. The review covered coefficient transcription, angstrom-to-SI conversion, density and composition derivative conventions, the ideal-gas limit, phase-root selection, and residual-property identities. Temperature derivatives are taken at fixed density, correcting the original PT enthalpy path. Mixture mass density uses the mole-fraction-weighted molar mass.

`test/runtests.jl` contains all 20 supplied public homogeneous-state comparisons, pressure round trips, a numerical Helmholtz/pressure derivative check, component-order invariance, pure-component limits, invalid-input checks, the Titan liquid/vapor example, and a binary bubble fugacity check.

No compiler or tests were run during this tool-free submission. These checks are supplied for execution by the runner; passing results are not claimed.

Scientific provenance: Daniel Cordier's supplied PC-SAFT-Titan Fortran implementation and its Gross–Sadowski equations and coefficients. The Fortran console-formatting and timing libraries are not dependencies of this project.