# TitanPCSAFT

A self-contained Float64 implementation of non-associating PC-SAFT for one or two components. Runtime code uses Julia Base only. Julia 1.9 or later is supported.

The evaluator entry is `src/TitanPCSAFT.jl`; `submission.toml` identifies module `TitanPCSAFT` and the three public functions. All functions accept explicit component parameters. Production calculations do not use component names, reference rows, or fitted case-specific shortcuts.

## Load and run

From the project directory:

    julia --project=. examples/demo.jl
    julia --project=. test/runtests.jl

For interactive use:

    using TitanPCSAFT
    m = [1.2414, 1.0]
    sigma = [3.2992, 3.7039]
    epsilon = [89.223, 150.03]
    masses = [28.0134, 16.0425]
    kij = [0.0 0.03; 0.03 0.0]
    state = evaluate_state(90.0, 150000.0, [0.2, 0.8],
                           m, sigma, epsilon, masses, kij, "liquid")

The module can also be loaded by including `src/TitanPCSAFT.jl` and using `.TitanPCSAFT`.

## Interfaces and units

All parameter and composition vectors have the same component order. Supply one or two components to the state and pressure functions, and exactly two component parameter sets to the bubble function.

- Temperature: K.
- Pressure: Pa.
- Molar density: mol/m³.
- `sigma_A`: Å.
- `epsilon_K`: epsilon/k_B in K.
- `m`: positive dimensionless segment number.
- `molar_mass_g_mol`: g/mol, as explicitly specified by the contract's argument name; converted internally to kg/mol.
- `x`: finite, nonnegative mole fractions summing to one within 1e-10. Only roundoff-sized normalization is performed.
- `kij`: finite symmetric matrix with zero diagonal. Symmetry and diagonal roundoff up to the documented code tolerances are accepted.
- Energies: J/mol. Entropies: J/(mol K).

The signatures are:

    evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                   molar_mass_g_mol, kij, phase)

    evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)

    bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                 molar_mass_g_mol, kij)

`evaluate_state` returns `rho_mol_m3`, `Z`, `Ares_J_mol`, `Hres_J_mol`, `Sres_J_mol_K`, `lnphi`, and `converged`. Additional fields provide mass density, same-pressure residual entropy, packing fraction, calculated pressure, the fixed-temperature pressure derivative with respect to molar density, and a diagnostic message.

The phase selector is `"vapor"`, `"liquid"`, or `"stable"`. Vapor selects the lowest-density mechanically stable root; liquid selects the highest-density root. Both selectors return the same root if only one exists. The stable selector minimizes Gibbs energy among these homogeneous roots at the supplied composition. It does not perform a composition stability test or a two-phase flash.

`evaluate_pressure` returns `P_Pa`, `Z`, `Ares_J_mol`, `converged`, and a message. Zero density returns the ideal-gas limit. Negative calculated pressure or negative mechanical slope can occur for prescribed homogeneous densities; this function evaluates the EOS without asserting phase stability.

`bubble_point` returns `P_Pa`, `y_vapor`, both phase molar densities, `converged`, and the maximum absolute log-fugacity residual. Exact liquid-composition endpoints reduce to pure saturation. Interior calculations solve both component fugacity equalities. The liquid must have a resolvably higher packing fraction than the vapor. Molar-density ordering is not imposed across different compositions.

Always inspect `converged` before using numerical outputs. Invalid inputs raise `ArgumentError` or `DomainError`. Unresolved numerical calculations return `converged=false`, NaN outputs, and a message. Failure to find coexistence is not a proof that coexistence is absent.

## Thermodynamic conventions

Let `a = Ares/(R*T)` and let `rho` be molar density. The implementation uses:

    Z = 1 + rho * da/drho
    P = rho * R * T * Z
    Hres = R*T*(-T*da/dT + Z - 1)
    Sres_rho = -R*(a + T*da/dT)
    Sres_PT = Sres_rho + R*log(Z)
    lnphi_i = a + Z - 1 + da/dx_i - sum(x_j*da/dx_j) - log(Z)

Temperature derivatives hold density, composition, and the supplied `kij` fixed. Composition derivatives hold temperature and molecular number density fixed and treat mole fractions as independent variables internally.

`Sres_J_mol_K` is `Sres_rho`, the residual entropy relative to an ideal gas at the same temperature and density. This is the convention indicated by the supplied public numerical rows. `Sres_PT_J_mol_K` is the same-pressure ideal-gas-reference entropy of Gross–Sadowski Eq. A.48.

Consequently:

    Hres - Ares - T*Sres_J_mol_K = R*T*(Z - 1)
    sum(x .* lnphi) = a + Z - 1 - log(Z)

The public table's displayed compressibility value is `Z-1`; this package returns actual `Z`.

Constants are `R = 8.31446261815324 J/(mol K)`, `N_A = 6.02214076e23 mol^-1`, and `k_B = R/N_A`. One angstrom is `1e-10 m`. Internal number density is `rho_mol_m3*N_A*1e-30`, in molecules/Å³.

## Numerical implementation and scope

The hard-chain and dispersion terms follow Gross and Sadowski (2001), Appendix A and Table 1. A small internal differentiation type propagates first derivatives in density, temperature, and composition, and the second density derivative. This ensures that pressure and residual properties derive from one Helmholtz expression.

The implementation includes the squared denominator in the hard-sphere contact function, the reciprocal defining C1, and the chain-composition derivative term absent from printed Eq. A.35. Factored density moments and `log1p` avoid the zero-density singularities of a literal transcription.

Density inversion uses a logarithmic/linear packing-fraction mesh, refinement of pressure-slope minima, spinodal bracketing, and safeguarded Newton/bisection. The search ends just below `pi/(3*sqrt(2))`. As with any finite numerical search, extremely narrow or unusual branches may remain unresolved.

The bubble solver uses logarithmic pressure, a vapor composition log ratio, finite-difference equilibrium Jacobians, damped steps, and multiple initial estimates. Pure saturation and dense-liquid fugacity estimates supply initialization. Critical states with indistinguishable phases can return failure.

Association, polar contributions, solid phases, heat capacities, transport properties, and the full Titan alkanofer model are outside this project's scope.

## Validation and provenance

`test/public_reference.csv` contains the 20 supplied public reference states, including their displayed precision. It is used only by tests. The tests also exercise thermodynamic derivative identities, dilute and zero-density limits, component permutation, zero mole fractions, mass conversion, liquid/vapor roots, pressure round trips, pure saturation, binary fugacity equality, and invalid-input handling.

Scientific sources supplied with the task:

- Gross, J. and Sadowski, G. (2001), “Perturbed-Chain SAFT: An Equation of State Based on a Perturbation Theory for Chain Molecules,” Industrial & Engineering Chemistry Research 40, 1244–1260, DOI: 10.1021/ie0003887.
- Daniel Cordier's supplied PC-SAFT-Titan Fortran implementation and examples.
- Cordier et al. (2021), “Vertical compositional variations of liquid hydrocarbons in Titan's alkanofers,” supplied manuscript.
- The frozen submission contract and supplied EgiChem public reference tables.

Finalization note: the manifest is `submission.toml`, and the entry file is `src/TitanPCSAFT.jl`. A reasoning-based equation, unit, interface, and consistency review was performed. No compilation, test execution, or evaluator feedback was available before submission; all executable checks are supplied for the runner.