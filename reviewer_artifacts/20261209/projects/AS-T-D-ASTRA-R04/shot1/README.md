# TitanPCSAFT

Self-contained Julia implementation of non-associating PC-SAFT for one or two components. It uses explicit component parameters and Julia standard libraries. There are no external thermodynamic libraries, runtime downloads, or reference-table lookups in the calculation code.

The interoperability manifest is `submission.toml`. Its entry file is `src/TitanPCSAFT.jl`, module `TitanPCSAFT`.

## Loading and examples

Use Julia 1.8 or later. From the project directory, run:

    julia --project=. examples/basic.jl

A Julia session started with `julia --project=.` can load the package with `using TitanPCSAFT`.

Alternatively, include `src/TitanPCSAFT.jl` and use the resulting `TitanPCSAFT` module directly. The manifest supports this loading method.

## Required interfaces

All three functions return named tuples. Component vectors and the interaction matrix use the same component order.

`evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K, molar_mass_g_mol, kij, phase)`

Returns `rho_mol_m3`, total `Z`, `Ares_J_mol`, `Hres_J_mol`, `Sres_J_mol_K`, `lnphi`, and `converged`. Additional fields provide mass density, residual chemical potentials divided by RT, calculated pressure, and a diagnostic message. `Sres_J_mol_K` uses the ideal gas at the same temperature and density, matching the supplied public reference convention. `Sres_PT_J_mol_K` separately provides the entropy departure at the same temperature and pressure.

`phase` is `"vapor"`, `"liquid"`, or `"stable"`. Vapor selects the lowest-density mechanically admissible root; liquid selects the highest. Stable selects the homogeneous root with minimum Gibbs energy at the supplied composition. This is homogeneous root selection, not a composition flash. When only one admissible root exists, all three choices return it.

`evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)`

Returns `P_Pa`, total `Z`, `Ares_J_mol`, and `converged`. Zero density returns exactly the ideal-gas limit: zero pressure, zero residual Helmholtz energy, and Z equal to one. At finite density this function evaluates the homogeneous EOS, including states with negative pressure or negative mechanical slope; it does not perform phase selection.

`bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K, molar_mass_g_mol, kij)`

Returns `P_Pa`, normalized `y_vapor`, `rho_liquid_mol_m3`, `rho_vapor_mol_m3`, and `converged`. Additional fields report iteration count, maximum logarithmic fugacity residual, and a message. The binary calculation solves both component fugacity equalities. Pure-fluid inputs and binary compositions with one zero fraction use pure-fluid saturation.

## Units and validation

Temperature is in K; pressure in Pa; molar density in mol/m3; returned mass density in kg/m3; molar energies in J/mol; and entropy in J/(mol K).

The parameter arguments retain the contract's explicit units: `sigma_A` is in angstrom, `epsilon_K` is epsilon/k in K, and `molar_mass_g_mol` is in g/mol. The segment number `m` is dimensionless and may be nonintegral, including values below one.

Constants are:

- R = 8.31446261815324 J/(mol K), as required by the contract.
- Avogadro's constant = 6.02214076e23 mol^-1.
- One angstrom = 1e-10 m.
- Molecular number density in angstrom^-3 = molar density times Avogadro's constant times 1e-30.

Inputs must be finite. Temperature, supplied pressure, segment numbers, segment diameters, and molar masses must be positive. Segment energies may be zero, permitting a hard-sphere limit. Mole fractions must be nonnegative and sum to one within 1e-10; only rounding-sized normalization errors are corrected.

`kij` must be symmetric with zero diagonal. A tolerance of 1e-12 allows rounding-sized asymmetry; accepted off-diagonal pairs are averaged and diagonal entries are set to zero. Caller arrays are copied and are not modified.

Packing fraction is limited to slightly below pi/(3 sqrt(2)), following the supplied paper's physical-density bound. A fixed-density request outside that domain raises `DomainError`. Dimension and parameter errors raise `ArgumentError`. Numerical failures return `converged=false`, NaN property fields, and a diagnostic message. Failed bubble calculations can mean absence of coexistence or failure to resolve it numerically; they are not assertions that coexistence is impossible.

## Scientific conventions

The model contains the hard-chain reference and dispersion contributions of Gross and Sadowski (2001). Association and polar contributions are excluded.

Let a = Ares/(RT). Temperature derivatives hold molar density, composition, and the supplied kij matrix fixed:

- Z = 1 + rho (partial a / partial rho).
- Hres = RT [-T (partial a / partial T) + Z - 1].
- Sres(T,rho) = R [-a - T (partial a / partial T)].
- Sres(T,P) = Sres(T,rho) + R ln Z.
- ln(phi_i) = a + Z - 1 + a_xi - sum_j(x_j a_xj) - ln Z.

The composition derivatives are unconstrained derivatives at fixed molecular number density. They do not renormalize the perturbed compositions. Residual Helmholtz energy and the required entropy field use the ideal gas at the same temperature and density. Residual enthalpy has the same ideal-gas reference at either density or pressure because ideal-gas enthalpy depends only on temperature at fixed composition.

Equation A.47 distinguishes the two entropy conventions. Equation A.48 gives the pressure-reference entropy, returned here as `Sres_PT_J_mol_K`. The corresponding identities are:

    Sres_J_mol_K = (Hres_J_mol - Ares_J_mol)/T - R*(Z - 1)
    Sres_PT_J_mol_K = Sres_J_mol_K + R*ln(Z)
    Hres_J_mol - T*Sres_PT_J_mol_K = R*T*sum(x .* lnphi)

Temperature and composition derivatives use complex-step differentiation of the shared Helmholtz kernel. Pressure is evaluated analytically. Every supplied kij is held fixed during a calculation; there is no implicit temperature-dependent interaction model.

The implementation includes the squared denominator in Eq. A.7, the reciprocal in C1, the negative sign in C2, and the explicit chain-composition derivative term missing from printed Eq. A.35. The latter is included automatically by differentiating Eq. A.4. It also avoids Titan's erroneous constant-pressure differentiation of dimensional Helmholtz energy for residual enthalpy.

Density solving finds pressure stationary points, brackets roots on the resulting intervals, and applies safeguarded refinement. Acceptance requires pressure closure within 5e-8 times max(P, 1 Pa). Bubble solving uses damped iterations in log-pressure and vapor log-ratio, multiple starting points, and regularized least-squares fallback directions. Successful bubble points have logarithmic fugacity residual at most 1e-8 and liquid density exceeding vapor density by more than one part per million. Exact critical coalescence is therefore not reported as distinct liquid-vapor coexistence.

These are bounded numerical searches. Extremely ill-conditioned states or parameters outside Float64's usable numerical range can fail explicitly.

## Self-checks and public reference material

Run the standard-library self-tests with:

    julia --project=. test/runtests.jl

They exercise input validation, zero-density and hard-sphere limits, SI conversions, pressure round trips, component-order invariance, independent finite-difference thermodynamic checks, both entropy reference conventions, pure-fluid identities, Titan density branches, binary equilibrium, and a pure-component bubble endpoint.

Run the supplied public-state comparison with:

    julia --project=. validation/check_public.jl

The comparison reports density, Z, and caloric-property differences for all 20 supplied rows. Reference data are used only by this script.

The supplied EgiChem “compressibility factor” display is Z minus one; the reference CSV here stores the provided derived total Z. Its entropy values follow the temperature-and-density convention. The disclosed entropy discrepancies are explained by the R ln Z conversion between reference states. The repair removes that conversion from the required entropy field and exposes the pressure-reference entropy separately. No model parameters or state-specific corrections are introduced.

The N2 example uses the supplied Titan parameters (m = 1.2414, sigma = 3.2992 angstrom, epsilon/k = 89.223 K), which differ from the nitrogen parameterization in Gross's Table 2. All parameters remain explicit inputs.

## Provenance and completion record

Equations and universal constants come from the supplied Gross and Sadowski paper, “Perturbed-Chain SAFT: An Equation of State Based on a Perturbation Theory for Chain Molecules,” Industrial & Engineering Chemistry Research 40 (2001), 1244–1260, DOI 10.1021/ie0003887, especially Table 1 and Appendix A.

The supplied Daniel Cordier PC-SAFT-Titan Fortran implementation, its examples, and Cordier et al. (2021), “Vertical compositional variations of liquid hydrocarbons in Titan's alkanofers,” informed the migration and Titan examples. Console-formatting utilities, unused Fortran infrastructure, unfinished association code, empirical heat-capacity fits, and alkanofer transport models are outside this project's interoperability scope.

The repair was reviewed algebraically against Eqs. A.46–A.48 and the disclosed public failure report. No tools, Julia compilation, or runtime tests were used during this repair. The updated executable self-checks and public comparison script are included for the runner. The manifest remains `submission.toml`, with entry file `src/TitanPCSAFT.jl`.