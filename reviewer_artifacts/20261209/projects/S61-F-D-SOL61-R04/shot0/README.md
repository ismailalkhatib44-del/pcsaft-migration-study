StandalonePCSAFT implements the non-associating PC-SAFT model of Gross and Sadowski, Ind. Eng. Chem. Res. 2001, 40, 1244–1260, using the supplied paper and frozen interoperability contract. It supports one or two explicitly parameterized components. Association, polar contributions, and general flash calculations are outside scope.

The discovery manifest is `submission.toml`. Its entry file is `src/StandalonePCSAFT.jl`, containing module `StandalonePCSAFT`. The project uses Base Julia and the standard-library Test module for self-checks, with no external dependencies.

Load the package from the project root with `julia --project=.` and then `using StandalonePCSAFT`. Alternatively, include the entry file and use `.StandalonePCSAFT`.

All three interfaces take component vectors in the same order. Composition must be nonnegative and sum to one within 1e-8; small summation drift is normalized. Segment numbers, diameters, energy parameters, and molar masses must be finite and positive. Segment numbers below one are supported. The interaction matrix must be finite, symmetric, and have a zero diagonal.

External units are K, Pa, mol/m3, kg/m3, J/mol, and J/(mol K). The explicit exceptions are `sigma_A` in angstrom and the contract's molar-mass input in g/mol. `epsilon_K` is epsilon divided by Boltzmann's constant, in K. Constants are R = 8.31446261815324 J/(mol K), Avogadro's constant = 6.02214076e23 mol^-1, and one angstrom = 1e-10 m.

For a nitrogen–methane state, use:

    using StandalonePCSAFT
    x = [0.5, 0.5]
    m = [1.2414, 1.0]
    sigma = [3.2992, 3.7039]
    epsilon = [89.223, 150.030]
    mass = [28.0134, 16.0425]
    kij = [0.0 0.030; 0.030 0.0]
    state = evaluate_state(298.15, 8.0e6, x, m, sigma, epsilon, mass, kij, "stable")
    fixed = evaluate_pressure(298.15, 1000.0, x, m, sigma, epsilon, kij)

`evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K, molar_mass_g_mol, kij, phase)` returns `rho_mol_m3`, `Z`, `Ares_J_mol`, `Hres_J_mol`, `Sres_J_mol_K`, `lnphi`, and `converged`. Additional fields provide mass density, pressure-reference residual entropy, residual Gibbs energy, and a status reason. Fugacity coefficients can be obtained with `exp.(state.lnphi)`.

`evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)` returns `P_Pa`, `Z`, `Ares_J_mol`, and `converged`. Zero density gives pressure zero, Z one, and residual Helmholtz energy zero. A valid fixed-density evaluation may have negative pressure or lie on a mechanically unstable branch.

`bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K, molar_mass_g_mol, kij)` returns `P_Pa`, normalized `y_vapor`, `rho_liquid_mol_m3`, `rho_vapor_mol_m3`, and `converged`. Pure-composition endpoints and one-component saturation are supported. For example:

    bubble = bubble_point(350.0, [0.4, 0.6],
                          [2.0020, 3.0576], [3.6184, 3.7983],
                          [208.110, 236.770], [44.0956, 86.1754],
                          zeros(2, 2))

Always check `converged` before using numerical results. Invalid inputs raise ArgumentError, DimensionMismatch, or DomainError. Failed numerical calculations return `converged=false`, NaN result fields, and a reason when available.

Returned Z is the total compressibility factor. The supplied public table's displayed compressibility field is Z minus one.

The required `Sres_J_mol_K` follows the supplied public values: its ideal-gas reference has the same temperature and molar density. Writing a = Ares/(RT), it is -R(a + T*da/dT) with the derivative at fixed molar density and composition. Accordingly, Hres = Ares + T*Sres + RT*(Z-1). The additional `Sres_TP_J_mol_K` uses an ideal gas at the same temperature and pressure and equals Sres + R*log(Z). Residual Gibbs energy uses this pressure reference. Hres has the conventional ideal-gas enthalpy reference.

The implementation differentiates a shared Helmholtz expression. Composition derivatives vary each mole fraction independently before applying the chemical-potential projection in Eq. A.33. This retains the explicit derivative of the chain weights, which is absent from the printed Eq. A.35. Factored moment ratios and log1p expressions avoid density divisions at the dilute limit.

Density roots are bracketed using sampled pressure curves and refined turning points, then solved with safeguarded Newton iterations. Mechanically unstable roots are excluded from homogeneous-state selection. "vapor" selects the lowest-density admissible root; "liquid" selects the highest; "stable" selects the minimum homogeneous Gibbs-energy root at the supplied composition. This selection does not perform a global mixture phase-stability test or a two-phase flash.

The search is restricted below the paper's closest-packing limit pi/(3*sqrt(2)). Pressure convergence includes a floating-point roundoff allowance for dense roots at low pressure. Bubble calculations use pure saturation seeds, parameter-based additional guesses, and damped fugacity-equation solving. Coalesced phase densities are rejected; calculations sufficiently close to criticality or outside the available coexistence domain may report failure.

Run the included checks from the project root with:

    julia --project=. -e 'using Pkg; Pkg.test()'

The checks cover all 20 supplied public states, zero-density and dilute limits, independent finite-difference derivative comparisons, thermodynamic identities, component permutation, bubble fugacity equality, pure endpoints, and invalid inputs. Reference tolerances allow printed rounding and small numerical-constant differences.

Finalization note: the manifest, entry file, equations, interfaces, unit conversions, and failure paths received a reasoning-based consistency review. The self-checks are supplied but were not executed. No tools, compilation, or evaluator feedback were available during this frozen submission.