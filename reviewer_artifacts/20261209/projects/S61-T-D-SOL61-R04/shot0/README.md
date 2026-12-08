# TitanPCSAFT

Self-contained Julia implementation of non-associating PC-SAFT for one- and two-component systems. Production calculations use explicit component parameters and contain no compound database or reference-result lookup. Julia 1.9 or later is required. Only Base Julia and the standard-library Test module are used.

The evaluator entry is specified by `submission.toml`: module `TitanPCSAFT`, entry file `src/TitanPCSAFT.jl`.

## Usage

Load the module with `include("src/TitanPCSAFT.jl")`, followed by `using .TitanPCSAFT`. When the project is activated, `using TitanPCSAFT` is also available.

For nitrogen followed by methane, define:

    m = [1.2414, 1.0000]
    sigma_A = [3.2992, 3.7039]
    epsilon_K = [89.2230, 150.0300]
    masses = [28.0134, 16.0425]
    kij = [0.0 0.03; 0.03 0.0]
    x = [0.2, 0.8]

Calculate a liquid state with:

    s = evaluate_state(90.0, 1.5e5, x, m, sigma_A, epsilon_K, masses, kij, "liquid")

Re-evaluate pressure at its molar density with:

    p = evaluate_pressure(90.0, s.rho_mol_m3, x, m, sigma_A, epsilon_K, kij)

Calculate a bubble point with:

    b = bubble_point(110.0, [0.1, 0.9], m, sigma_A, epsilon_K, masses, kij)

Check `converged` before using results. Run the complete example with `julia --project=. examples/demo.jl`. Run self-tests with `julia --project=. test/runtests.jl`, or use the standard package test command.

## Interfaces and units

All component vectors have the same order. Molar masses are input in g/mol; `sigma_A` is input in angstrom. Segment energy `epsilon_K` is epsilon divided by Boltzmann's constant, in K. Temperatures are K and pressures are Pa. Mole fractions must be nonnegative and sum to one within 1e-10; compositions within that roundoff tolerance are normalized. `kij` must be a finite symmetric matrix with zero diagonal. Symmetry and diagonal checks allow 1e-12 numerical roundoff.

`evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K, molar_mass_g_mol, kij, phase)` returns:

- `rho_mol_m3` and the additional composition-weighted `rho_kg_m3`.
- Total compressibility `Z`, including the ideal contribution of one.
- `Ares_J_mol`, `Hres_J_mol`, and `Sres_J_mol_K`.
- `lnphi`, the logarithms of fugacity coefficients.
- `converged` and a diagnostic `message`.
- Additional residual chemical potentials divided by RT, pressure-reference residual entropy, residual Gibbs energy, packing fraction, and pressure stiffness.

`phase` accepts `"vapor"`, `"liquid"`, or `"stable"`. Vapor selects the lowest-density mechanically stable pressure root; liquid selects the highest-density root. Stable minimizes homogeneous Gibbs energy among these roots at the given composition. When there is one root, liquid and vapor selections coincide. This interface does not perform a composition-changing flash or test global mixture stability.

`evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)` returns `P_Pa`, `Z`, `Ares_J_mol`, and `converged`, with additional density and stiffness information. A finite negative pressure or negative stiffness is retained as a mathematical EOS evaluation; `mechanically_stable` reports whether pressure and stiffness are positive.

`bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K, molar_mass_g_mol, kij)` requires two components and returns `P_Pa`, normalized `y_vapor`, `rho_liquid_mol_m3`, `rho_vapor_mol_m3`, and `converged`. Exact zero/one liquid compositions invoke pure-fluid saturation. Successful results also report the maximum logarithmic fugacity residual and iteration count. A density separation of at least one part per million is required to distinguish coexisting phases.

## Thermodynamic conventions

The kernel evaluates reduced residual Helmholtz energy `a = Ares/(RT)`. At fixed composition, with molar density `rho`:

- `Z = 1 + rho * da/drho`.
- `Hres/(RT) = -T * da/dT + Z - 1`, with the temperature derivative at fixed density.
- Residual chemical potentials use unconstrained composition derivatives at fixed number density, followed by the mole-fraction projection.
- `lnphi_i = mures_i/(RT) - log(Z)`.

The supplied public table's entropy values use the fixed-density ideal-gas reference:

    Sres_J_mol_K = R * (-a - T * da/dT)

The pressure-reference residual entropy from Gross and Sadowski Appendix A.47-A.48 is also returned:

    Sres_PT_J_mol_K = Sres_J_mol_K + R * log(Z)

Consequently, `Gres_J_mol = Hres_J_mol - T*Sres_PT_J_mol_K`. The public table's displayed compressibility field is Z minus one; validation fixtures use the supplied derived total Z.

Constants are `R = 8.31446261815324 J/(mol K)` and Avogadro's constant `6.02214076e23 mol^-1`. The internally consistent Boltzmann constant is R divided by Avogadro's constant. Molar density is converted to molecules per cubic angstrom with the factor `Avogadro * 1e-30`. All temperature derivatives hold the explicitly supplied `kij` fixed.

## Numerical implementation and limits

One Helmholtz kernel supplies all properties. Internal forward differentiation evaluates temperature and composition gradients and density curvature without external differentiation packages. Density-independent moment ratios and `log1p` expressions avoid divisions by vanishing density and improve dilute-state calculations.

Pressure solving searches the interval below the closest-packing fraction `pi/(3*sqrt(2))`, locates spinodals using analytic pressure stiffness, and refines pressure roots with safeguarded Newton/bisection iterations. Local extremum refinement checks for narrow unstable intervals near criticality.

Bubble calculations use EOS-derived pure saturation and liquid-fugacity estimates for initialization. Damped iteration in log-pressure and vapor logit enforces equality of both component fugacities. Vapor fractions are evaluated separately to preserve trace components. Distinct-density checks reject trivial same-phase solutions. The search is bounded; a missing or unresolved coexistence state returns `converged=false`, rather than an invented bubble point.

Invalid input dimensions, nonpositive temperature or input pressure/density, invalid compositions, and invalid parameters raise clear errors. Homogeneous-state and bubble numerical failures return unsuccessful results with diagnostics. Fixed-density evaluations outside the packing domain raise a DomainError. Calculations use Float64, and numerically singular or unresolved critical states may fail explicitly.

Association, polar terms, solid heat capacities, Joback estimates, and alkanofer transport models are outside scope.

## Scientific provenance and review

Equations and universal coefficients follow Gross and Sadowski, “Perturbed-Chain SAFT: An Equation of State Based on a Perturbation Theory for Chain Molecules,” Industrial & Engineering Chemistry Research 40 (2001), 1244-1260, DOI 10.1021/ie0003887.

The Titan examples use the nitrogen/methane parameters supplied with Daniel Cordier's Fortran implementation and the frozen task packet. The migration preserves the source's corrected hard-sphere contact denominator, reciprocal dispersion correction, and chain composition derivative. Caloric quantities use derivatives of reduced Helmholtz energy at fixed density, correcting the legacy enthalpy calculation's differentiation convention. The unfinished association routine and console utility library are not carried into the calculation kernel.

The included self-tests cover all 20 supplied public states with rounding-aware tolerances, pressure round trips, independent finite-difference energy and chemical-potential identities, arbitrary explicit parameters, component permutation, dilute limits, Titan liquid/vapor roots, bubble fugacity equality, pure endpoints, and invalid inputs.

Final review was reasoning-based under the frozen tool-free envelope. No compilation, execution, or passing test results are claimed. The manifest is `submission.toml`; the entry file is `src/TitanPCSAFT.jl`; executable self-checks are in `test/runtests.jl`.