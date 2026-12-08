# TitanPCSAFT

Self-contained Julia implementation of non-associating PC-SAFT for pure fluids and binary mixtures. It uses explicit parameters and Julia standard libraries only. No database, external executable, or network access is needed.

Run the example with `julia --project=. examples/demo.jl`. Run the included checks with `julia --project=. -e 'using Pkg; Pkg.test()'`. Julia 1.9 or later is supported.

## Interface

Load with `using TitanPCSAFT`, or include `src/TitanPCSAFT.jl` and use `.TitanPCSAFT`.

The required entry points are:

- `evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K, molar_mass_g_mol, kij, phase)`
- `evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)`
- `bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K, molar_mass_g_mol, kij)`

Arguments are ordered exactly as above. Component inputs are vectors; `kij` is a symmetric matrix with zero diagonal. Compositions must be nonnegative and sum to one within `1e-10`; rounding within that tolerance is normalized. Component names have no role in the calculations.

For example, methane uses `m=[1.0]`, `sigma_A=[3.7039]`, `epsilon_K=[150.030]`, `molar_mass_g_mol=[16.0425]`, `x=[1.0]`, and `kij=zeros(1,1)`.

Temperature is K, pressure Pa, and density mol/m3. Energies are J/mol and entropy is J/(mol K). Diameters are input in angstrom; the explicitly named molar-mass argument is input in g/mol. The additional mass-density output is kg/m3.

State calculations return all contract fields, including `lnphi` and `converged`. Bubble calculations return pressure, normalized vapor composition, both molar densities, and `converged`. Successful results have `converged=true`; invalid inputs or unsuccessful numerical calculations throw descriptive errors. `ConvergenceError` distinguishes numerical failures from argument errors.

The pressure interface also supports zero density, returning its ideal-gas limit. At other specified densities it can return negative pressure or mechanical instability: it evaluates a homogeneous EOS state without imposing phase equilibrium.

## Thermodynamic conventions

Let `a = Ares/(R*T)` and let `a_T` denote its temperature derivative at fixed molar density, composition, and supplied `kij`.

- `Ares = R*T*a`.
- `Ures = -R*T^2*a_T`.
- `Hres = Ures + R*T*(Z-1)`.
- `Sres = -R*(a + T*a_T)`.
- `lnphi_i = mu_res_i/(R*T) - log(Z)`.

The required `Sres_J_mol_K` uses an ideal gas at the same temperature and density. This matches the supplied public table: `Hres = Ares + T*Sres + R*T*(Z-1)`. For an ideal-gas reference at the same temperature and pressure, use the additional `Sres_TP_J_mol_K = Sres + R*log(Z)`.

`Z` is the full compressibility factor. The public reference field originally displayed `Z-1`; the tests use the supplied corrected `Z`.

Constants are `R = 8.31446261815324 J/(mol K)`, `NA = 6.02214076e23 mol^-1`, and one angstrom equals `1e-10 m`. Thus the corresponding Boltzmann constant is `R/NA`. Interaction parameters are held constant during temperature differentiation.

## Equations and numerics

The model retains the hard-chain and dispersion contributions, temperature-dependent segment diameter, arithmetic diameter mixing, geometric energy mixing with `(1-kij)`, and all seven universal coefficient rows from the supplied Cordier implementation and Gross–Sadowski formulation.

Pressure uses the analytic density derivative. Temperature and composition derivatives use complex-step differentiation of the same Helmholtz expression. Hard-sphere expressions are rearranged to remain regular at zero density, and logarithms use `log1p` where appropriate.

Density calculations locate pressure extrema, bracket roots on mechanically stable intervals, and refine the brackets. `"vapor"` selects the smallest stable density and `"liquid"` the largest. They coincide when only one stable root exists. `"stable"` selects the smallest molar Gibbs energy among those homogeneous roots; it does not perform a mixture flash or establish global stability against composition changes.

The binary bubble solver enforces equal pressure and both component chemical potentials. It uses logarithmic densities, a logistic vapor composition, damped Newton iteration, and multiple initial guesses. EOS-derived pure saturation pressures provide initial estimates when available. Pure composition endpoints use a pure-fluid saturation calculation. Accepted solutions must have distinct densities, positive pressures, positive mechanical stiffness, and the appropriate outer density roots. Trivial identical-phase solutions are rejected.

Root searches have finite resolution and an upper packing-fraction boundary of `1-1e-8`. Extremely close critical states, pathological parameters, or very low coexistence pressures can be numerically unresolved. Such failures raise errors; failure of a bubble search is not a proof that equilibrium is absent.

## Migration scope and provenance

The supplied Fortran sources by Daniel Cordier, including the density and pressure interfaces and the N2/CH4 equilibrium demonstration, provided the implementation basis. The equations and universal constants are attributed to Gross and Sadowski, *Industrial & Engineering Chemistry Research* 40 (2001), 1244–1260.

The migration replaces saved mutable calculation state, implicit database lookup, process termination, and unconstrained density Newton steps. Residual enthalpy is obtained by differentiating dimensionless Helmholtz energy at fixed density. Mass density uses the composition-weighted molar mass.

Association was unfinished and disabled in the source and is outside the contract, as are polar terms. Legacy solid heat-capacity tables, fitted ideal heat capacities, console-formatting utilities, and the inverse pressure/density temperature interface are not included in this scoped project.

The supplied public reference rows are retained only as test expectations. Production calculations contain no compound identifiers or reference-state lookup.

## Delivery and self-review

The manifest is `submission.toml`; the entry file is `src/TitanPCSAFT.jl`, defining module `TitanPCSAFT`.

Reasoning-based review covered coefficient transcription, angstrom/molar-density conversions, analytic pressure derivatives, composition derivatives, residual entropy conventions, branch selection, binary equilibrium equations, validation, and dependency boundaries.

The included executable checks cover all 20 supplied public states, pressure inversion, thermodynamic identities, independent finite-difference derivatives, component permutation, dilute and zero-density limits, input rejection, separate liquid/vapor roots, binary fugacity equality, and a pure binary endpoint.

No compilation or tests were executed during this frozen, tool-free attempt.