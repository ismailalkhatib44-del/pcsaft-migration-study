# TitanPCSAFT

A self-contained Julia implementation of non-associating PC-SAFT for one or two components. It accepts explicit molecular parameters and uses no external packages, thermodynamic libraries, executables, or services.

Julia 1.9 or later is required. The runtime implementation uses Base Julia only; the test suite uses the `Test` standard library.

## Load and use

From the project directory:

    julia --project=. examples/basic.jl

Alternatively, load the module directly:

    include("src/TitanPCSAFT.jl")
    using .TitanPCSAFT

Example:

    m = [1.2414, 1.0]
    sigma = [3.2992, 3.7039]
    epsilon = [89.223, 150.030]
    mass = [28.0134, 16.0425]
    kij = [0.0 0.03; 0.03 0.0]
    x = [0.2, 0.8]

    state = evaluate_state(
        90.0, 150000.0, x, m, sigma, epsilon, mass, kij, "liquid")

    if state.converged
        pressure = evaluate_pressure(
            90.0, state.rho_mol_m3, x, m, sigma, epsilon, kij)
    end

    bubble = bubble_point(
        110.0, x, m, sigma, epsilon, mass, kij)

Check `converged` before using numerical results.

## Interfaces and units

All vectors have the same component order.

| Quantity | Unit |
|---|---|
| Temperature | K |
| Pressure | Pa |
| Molar density | mol/m³ |
| Segment count `m` | dimensionless |
| Segment diameter `sigma_A` | angstrom |
| Segment energy `epsilon_K` | epsilon/k_B, in K |
| Input molar mass | g/mol |
| Mass density output | kg/m³ |
| Residual energy and enthalpy | J/mol |
| Residual entropy | J/(mol K) |
| `kij`, `Z`, `lnphi` | dimensionless |

`evaluate_state(T, P, x, m, sigma, epsilon, mass, kij, phase)` returns:

- `rho_mol_m3`, `rho_mass_kg_m3`, and total `Z`;
- `Ares_J_mol`, `Hres_J_mol`, and `Sres_J_mol_K`;
- `Sres_PT_J_mol_K`, `lnphi`, and `mu_res_over_RT`;
- `eta`, `pressure_residual_Pa`, `root_count`, `converged`, and `message`.

`evaluate_pressure(T, rho, x, m, sigma, epsilon, kij)` returns `P_Pa`, total `Z`, `Ares_J_mol`, `converged`, and `message`.

`bubble_point(T, x_liquid, m, sigma, epsilon, mass, kij)` requires two components and returns `P_Pa`, `y_vapor`, `rho_liquid_mol_m3`, `rho_vapor_mol_m3`, residual diagnostics, `converged`, and `message`. A liquid composition endpoint is handled as pure-component saturation.

## Thermodynamic conventions

Let `a = Ares/(R*T)` and let density denote molecular or molar density consistently. Temperature derivatives hold density, composition, and the supplied `kij` fixed.

    Z = 1 + rho * da/drho
    Hres = R*T * (-T*da/dT + Z - 1)
    Sres_J_mol_K = R * (-a - T*da/dT)
    Sres_PT_J_mol_K = Sres_J_mol_K + R*log(Z)

The required `Sres_J_mol_K` field uses the ideal gas at the same temperature and density. This convention matches the supplied public reference rows. Appendix A's pressure-reference entropy is returned separately as `Sres_PT_J_mol_K`.

The chemical potential uses unconstrained composition derivatives at fixed number density:

    mu_res_over_RT[i] = a + Z - 1 + da/dx[i] - sum(x .* da/dx)
    lnphi[i] = mu_res_over_RT[i] - log(Z)

The total compressibility factor includes its ideal-gas contribution of one. The supplied public reference's displayed compressibility field was `Z-1`.

The gas constant is exactly `8.31446261815324 J/(mol K)`. Avogadro's constant is `6.02214076e23 mol^-1`; one angstrom is `1e-10 m`. These constants imply `k_B = R/AVOGADRO`. Legacy rounded constants are not used.

## Phase selection and numerical behavior

The density search covers packing fractions from zero to just below `pi/(3*sqrt(2))`. It locates pressure extrema, refines brackets, and retains roots with positive isothermal pressure slope.

- `"vapor"` selects the lowest-density retained root.
- `"liquid"` selects the highest-density retained root.
- `"stable"` minimizes `a + Z - 1 - log(Z)` over retained homogeneous roots at the specified composition.

When only one root is resolved, either explicit phase request returns that root. `"stable"` is a homogeneous-root selection, not a mixture stability analysis or phase-split flash.

Bubble calculations solve logarithmic fugacity equality with damped iterations and multiple initial guesses. Pure saturation initializers are computed from the EOS. Accepted solutions have distinct liquid and vapor densities, positive pressure slopes, and verified pressure and fugacity residuals. Coalescing critical phases and unresolved searches return `converged=false`; this does not prove that coexistence is absent.

Invalid input raises `ArgumentError` or `DomainError`. Numerical failures return `converged=false` with a message, or a clear domain error if the EOS becomes unrepresentable. Failed state and bubble results contain NaNs.

Compositions must be finite, nonnegative, and sum to one within `1e-10`; only roundoff is normalized. Zero component fractions are supported. `kij` must be finite, symmetric, and have a zero diagonal. All supplied molecular parameters and molar masses must be positive.

Fixed-density pressure evaluations accept zero density and return its exact limiting values. They can also return negative pressure or an unstable homogeneous state; root selection is performed only by the state and bubble interfaces.

Association, polar contributions, heat capacities, transport, and solid properties are outside this project's scope.

## Tests

Run:

    julia --project=. -e "using Pkg; Pkg.test()"

The suite includes:

- all 20 supplied public states, using rounded-reference tolerances;
- pressure/density round trips and Helmholtz derivative identities;
- the ideal-gas limit, component permutation, and pure-component reductions;
- the supplied cryogenic N2/CH4 liquid and vapor examples;
- binary bubble fugacity equality and a pure-component endpoint;
- input-validation checks.

`test/public_reference.csv` is validation data only. The implementation never reads it or recognizes component names or case identifiers.

## Scientific provenance

The kernel follows Gross and Sadowski, *Industrial & Engineering Chemistry Research* **40**, 1244–1260 (2001), Table 1 and Appendix A, DOI: https://doi.org/10.1021/ie0003887.

The supplied Titan Fortran implementation by Daniel Cordier and the supplied Cordier et al. (2021) material informed the migration and cryogenic examples. Source project: https://github.com/dcordiercnrs/pcsaft-titan.

The implementation retains the squared contact-function denominator and reciprocal `C1`. Differentiating the complete Helmholtz function includes the direct chain-composition term missing from printed Eq. A.35. Enthalpy is derived at fixed density from reduced Helmholtz energy, correcting the legacy optional enthalpy calculation.

## Frozen submission record

The interoperability manifest is `submission.toml`; its entry is `src/TitanPCSAFT.jl`, module `TitanPCSAFT`.

The project received a reasoning-based consistency review against the supplied equations, source, contract, and public rows. No compiler, tools, numerical checks, or tests were executed during this tool-free attempt. The included tests are executable checks, not a claim of passing results.