# TitanPCSAFT

A self-contained Julia implementation of non-associating PC-SAFT for pure fluids and binary mixtures. It uses explicit component parameters and Julia standard libraries only.

From the project directory, run:

    julia --project=. examples/titan.jl
    julia --project=. -e 'using Pkg; Pkg.test()'

Example:

    using TitanPCSAFT
    x = [0.2, 0.8]
    m = [1.2414, 1.0]
    sigma_A = [3.2992, 3.7039]
    epsilon_K = [89.223, 150.030]
    masses = [28.0134, 16.0425]
    kij = [0.0 0.03; 0.03 0.0]

    state = evaluate_state(90.0, 150000.0, x, m, sigma_A,
                           epsilon_K, masses, kij, "liquid")
    pressure = evaluate_pressure(90.0, state.rho_mol_m3, x,
                                 m, sigma_A, epsilon_K, kij)
    bubble = bubble_point(110.0, x, m, sigma_A, epsilon_K, masses, kij)

A pure fluid uses length-one vectors and a 1 by 1 zero interaction matrix. Parameter arrays always share component order. Molar masses are supplied in g/mol as required by the interface; the returned mass density is kg/m3.

## Interfaces and units

`evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K, molar_mass_g_mol, kij, phase)` returns molar density, mass density, pressure, Z, residual Helmholtz energy, residual enthalpy, residual entropy, natural-log fugacity coefficients, packing fraction, and convergence status.

`evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)` returns pressure, Z, residual Helmholtz energy, and convergence status.

`bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K, molar_mass_g_mol, kij)` returns bubble pressure, normalized vapor composition, both phase molar densities, and convergence status. Check `converged` before using its results. An unsuccessful bubble calculation returns NaN outputs and a reason.

Temperature is K, pressure Pa, molar density mol/m3, energy J/mol, and entropy J/(mol K). Segment diameter is explicitly in angstrom; segment energy is epsilon/kB in K. The segment count m need not be an integer.

Composition must be finite, nonnegative, and sum to one within 1e-8; only that small rounding error is normalized. Parameters and molar masses must be finite and positive. The interaction matrix must be finite, symmetric, and have a zero diagonal, within 1e-12. Invalid inputs raise clear errors.

## Scientific conventions

The gas constant is exactly R = 8.31446261815324 J/(mol K). Avogadro's constant is NA = 6.02214076e23 mol^-1. One angstrom is 1e-10 m. Molecular number density inside the EOS is molar density times NA times 1e-30. The equivalent Boltzmann constant is R/NA = 1.380649e-23 J/K.

The implementation uses the hard-chain and dispersion equations and universal coefficients supplied in Daniel Cordier's Titan Fortran source, with arithmetic diameter mixing and geometric energy mixing multiplied by (1-kij). Association and polar contributions are outside scope. Component names and public case identifiers never enter the implementation.

Writing a = Ares/(RT), derivatives are at fixed molar density and composition:

    Z = 1 + rho * da/drho
    Hres = RT * (Z - 1 - T * da/dT)
    Sres = -R * (a + T * da/dT)

Residual Helmholtz energy and entropy compare with an ideal gas at the same temperature and molar density. This matches the supplied public entropy rows. An entropy departure at the same temperature and pressure would instead be `Sres + R*log(Z)`. The public reference display's “compressibility factor” is Z-1; this implementation returns Z itself.

Natural-log fugacity coefficients follow:

    mu_i_res/(RT) = a + Z - 1 + da/dx_i - sum(x_j * da/dx_j)
    lnphi_i = mu_i_res/(RT) - log(Z)

Composition partial derivatives hold molecular number density fixed and treat mole fractions as independent inside the EOS. A small internal differential scalar computes these derivatives and the temperature derivative directly, without finite differences.

## Numerical behavior

Density searches resolve pressure extrema and bracket mechanically stable roots in 0 < packing fraction < 1. Vapor selects the lowest density root, liquid the highest. If only one root exists, both labels return it. Stable selects the homogeneous root with minimum Gibbs energy at the specified composition; it does not perform a global mixture flash.

The binary bubble solver uses logarithmic pressure, a logistic vapor composition, safeguarded Newton iterations, and component fugacity equality. Pure EOS saturation calculations initialize the solver, including latent-heat extrapolation for supercritical components. Pure composition endpoints solve pure saturation directly. Identical-phase solutions are rejected.

Finite precision limits very small liquid pressures and coexistence extremely close to criticality. Density bracketing accounts for pressure cancellation in dense liquids. Missing roots, nonfinite properties, and failed coexistence calculations are reported rather than silently treated as successful. The fixed-density interface can return a negative pressure on an EOS branch; positive-pressure fugacity calculations require positive Z.

The migration consolidates duplicated Fortran kernels, removes database and console-library dependencies, and replaces unconstrained density Newton steps. Caloric properties use fixed-density thermodynamic derivatives. Solid heat-capacity tables, empirical ideal-gas heat-capacity adjustments, unfinished association routines, and pressure-density temperature inversion are outside the frozen interface.

## Provenance and self-review

Scientific provenance is the supplied Titan source and its references to Gross and Sadowski, Industrial & Engineering Chemistry Research 40 (2001), 1244–1260. The supplied Maity and Belkadi citations were considered through the source comments and corrections present in the packet. No external papers or services were accessed.

The self-review checked coefficient order, hard-sphere rescaling, chain derivatives, energy mixing, units, unconstrained composition differentiation, entropy reference convention, mechanical root selection, phase-collapse rejection, input validation, and tagged-file completeness.

The included tests cover all 20 supplied rounded public reference states, independent finite-difference thermodynamic identities, extensive chemical-potential derivatives, component permutation, the dilute limit, Titan liquid/vapor roots, a binary bubble fugacity balance, and invalid inputs. These tests are provided for the runner; they were not executed during this tool-free attempt.

Final delivery: `submission.toml` identifies `src/TitanPCSAFT.jl`, module `TitanPCSAFT`, and all three required functions. Verification performed before freezing was reasoning-based source review only.