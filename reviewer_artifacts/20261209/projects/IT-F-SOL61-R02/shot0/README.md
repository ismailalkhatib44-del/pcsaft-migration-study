# PCSAFTTitan

A self-contained Julia implementation of non-associating PC-SAFT for pure fluids and binary mixtures. It uses explicit parameters and Julia Base only. Julia 1.9 or newer is supported.

From this directory, run:

    julia --project=. examples/titan.jl

For the supplied self-tests:

    julia --project=. -e 'using Pkg; Pkg.test()'

The runner entry point is specified by `submission.toml`: module `PCSAFTTitan`, source `src/PCSAFTTitan.jl`.

## Interfaces

Load the package with `using PCSAFTTitan`.

    result = evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                            molar_mass_g_mol, kij, "stable")

`"vapor"` selects the lowest mechanically stable density root; `"liquid"` selects the highest. `"stable"` selects the lowest molar Gibbs energy among mechanically stable homogeneous roots at the specified composition. This selection does not perform a mixture flash or a composition stability analysis. When only one root exists, both explicit phase requests return that root.

The result includes molar and mass density, `Z`, residual Helmholtz energy, enthalpy, entropy, `lnphi`, and `converged`. Fugacity is `x[i] * P_Pa * exp(lnphi[i])`.

    pressure = evaluate_pressure(T_K, rho_mol_m3, x, m,
                                 sigma_A, epsilon_K, kij)

This returns `P_Pa`, `Z`, `Ares_J_mol`, and `converged`. Zero density returns the exact ideal-gas limit. Fixed-density evaluations may have negative pressure or be mechanically unstable; successful evaluation means the EOS was evaluated, not that a phase equilibrium exists.

    bubble = bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                          molar_mass_g_mol, kij)

This binary calculation returns pressure, normalized vapor composition, both molar densities, and `converged`. It solves both component fugacity equalities using a damped Newton method in log pressure and vapor composition log odds. Pure endpoints use EOS saturation. Pure saturation and liquid fugacities supply initial guesses without compound identifiers or empirical vapor-pressure tables.

Check `converged` before using results. Unsuccessful state or bubble calculations return false with NaN outputs and a status message. Invalid inputs raise descriptive errors. Numerical nonfinite values raise `CalculationError`.

## Units and reference conventions

External units are K, Pa, mol/m³, kg/m³, J/mol, and J/(mol K). Segment diameter is supplied in angstrom; molar mass is supplied in g/mol. Segment energy is epsilon divided by Boltzmann's constant, in K.

Constants are `R = 8.31446261815324` J/(mol K), Avogadro's number `6.02214076e23` mol⁻¹, and one angstrom = `1e-10` m. These imply Boltzmann's constant `R / Avogadro`. Pressure uses `rho_mol_m3 * R * T * Z`.

The supplied public entropy values use the ideal gas at the same temperature and density. Accordingly, the required `Sres_J_mol_K` is that residual entropy:

    Ares = R*T*a
    Ures = -R*T^2*(da/dT)_rho,x
    Hres = Ures + R*T*(Z-1)
    Sres = (Ures-Ares)/T

The alternative same-temperature, same-pressure convention in Gross and Sadowski Appendix A.48 is also returned:

    Sres_PT_J_mol_K = Sres_J_mol_K + R*log(Z)
    Gres_PT_J_mol = Ares + R*T*(Z-1-log(Z))

The distinction is observable in the frozen table. For example, its methane row PUB-04 entropy corresponds to `(Hres-R*T*(Z-1)-Ares)/T`, rather than `(Hres-Gres_PT)/T`. `Z` is the full compressibility factor; the public calculator's displayed quantity is `Z-1`.

## Scientific implementation

The model follows Gross and Sadowski (2001), DOI 10.1021/ie0003887, Table 1 and Appendix A, and the intended non-associating behavior of Daniel Cordier's supplied Titan Fortran implementation.

The hard-chain and dispersion Helmholtz contributions share one implementation across all interfaces. Pressure uses the analytic density derivative. A private forward-mode derivative type computes temperature and unconstrained composition derivatives from the same Helmholtz expression. This retains the explicit chain derivative term missing from the printed A.35 and avoids normalizing composition perturbations.

The radial distribution function uses the squared denominator in A.7. The dispersion compressibility factor includes the inverse in A.11 and the negative sign in A.31. Temperature derivatives hold density and the supplied constant `kij` fixed. Unlike energies use `sqrt(epsilon_i*epsilon_j)*(1-kij)`.

Density searches locate pressure extrema, then refine roots on increasing pressure intervals with safeguarded Newton iteration. Packing is restricted below `pi/(3*sqrt(2))`. Extremely close critical roots may escape the finite extrema scan; bubble calculations require distinguishable phases and report failure when they cannot resolve them. Association, polar contributions, solid heat capacities, and the source's fitted ideal-gas heat-capacity routines are outside this project's contract.

Inputs are copied. There is no component database, mutable global calculation state, external service, or reference-table dispatch.

## Review and validation status

The frozen attempt prohibited tool execution, so no compilation or tests were run. Reasoning-based review checked Julia loading structure, SI conversions, the zero-density limit, polynomial indexing, chain composition derivatives, phase-root selection, bubble fugacity equations, and both entropy references.

The supplied executable self-tests cover all 20 public rows, pressure round trips, Helmholtz density differentiation, Gibbs and entropy identities, component permutation, invalid inputs, and a Titan binary bubble equilibrium. Public data appear only in tests; the scientific implementation remains parameterized.