# Non-associating PC-SAFT

A self-contained Julia implementation for one- and two-component systems, based on Gross and Sadowski (2001), Table 1 and Appendix A. Only the Julia standard libraries LinearAlgebra and Test are used. Runtime calculations use explicit parameters; the public reference fixtures are confined to tests.

Use Julia 1.9 or newer. From the project directory:

    julia --project=. test/runtests.jl

The evaluator can include `src/PCSAFT.jl` directly and discover the interfaces through `submission.toml`.

Example:

    using PCSAFT
    x = [0.5, 0.5]
    m = [1.2414, 1.0]
    sigma = [3.2992, 3.7039]
    epsilon = [89.223, 150.030]
    masses = [28.0134, 16.0425]
    kij = [0.0 0.03; 0.03 0.0]
    s = evaluate_state(298.15, 8e6, x, m, sigma, epsilon,
                       masses, kij, "stable")
    q = evaluate_pressure(298.15, s.rho_mol_m3, x,
                          m, sigma, epsilon, kij)
    b = bubble_point(350.0, [0.4, 0.6],
                     [2.0020, 3.0576], [3.6184, 3.7983],
                     [208.110, 236.770], [44.0956, 86.1754],
                     zeros(2, 2))

Inputs use K, Pa, and mol/m3. Segment diameters `sigma_A` use angstrom, energy parameters `epsilon_K` use epsilon/k in K, and the explicitly named molar-mass input uses g/mol. Outputs use SI: mol/m3, kg/m3, J/mol, and J/(mol K). Component vectors share the same order. Compositions must be finite, nonnegative, and sum to one within 1e-8; rounding differences are normalized. Interaction matrices must be finite, symmetric, and have zero diagonal. Segment numbers and diameters must be positive; energy parameters may be zero.

The gas constant is exactly 8.31446261815324 J/(mol K). Avogadro's constant is exactly 6.02214076e23 mol^-1. The corresponding Boltzmann constant is R/NA. Internal molecular number density in angstrom^-3 equals molar density times NA times 1e-30.

`evaluate_state` returns density, Z, residual Helmholtz energy, enthalpy, entropy, `lnphi`, and `converged`. It additionally returns mass density, calculated pressure, packing fraction, residual Gibbs energy, and pressure-based residual entropy.

The required `Sres_J_mol_K` follows the fixed-volume residual entropy convention reflected in the supplied public table:

    Ares = R*T*a
    Hres = R*T*(-T*a_T + Z - 1)
    Sres_V = -R*(a + T*a_T)
    Sres_P = Sres_V + R*log(Z)

Here `a_T` holds molar density and composition fixed. `Sres_P_J_mol_K` implements the pressure-based convention in Appendix A.48. Fugacity coefficients follow A.32–A.33; `phi` can be obtained with `exp.(lnphi)`.

Density roots are bracketed over the admissible packing interval, with stationary points inserted into the scan. Roots must satisfy the pressure residual and positive isothermal pressure derivative. `"vapor"` selects the lowest-density stable root and `"liquid"` the highest-density stable root at the specified composition. `"stable"` selects the lowest homogeneous Gibbs energy among those roots. This selection concerns homogeneous roots at fixed composition; it does not perform a mixture flash.

`evaluate_pressure` evaluates a supplied nonnegative density and returns `P_Pa`, `Z`, `Ares_J_mol`, and `converged`. Zero density gives the ideal-gas limit. A negative calculated pressure can occur on a homogeneous isotherm. Densities beyond the close-packing interval are rejected.

`bubble_point` returns pressure, normalized vapor composition, both molar densities, and `converged`. It uses pure-component saturation estimates and multiple starting points for a damped Newton solve of pressure agreement and component fugacity equality. Accepted solutions are rechecked using the liquid and vapor pressure branches. Packing fractions distinguish the phases, allowing different component molar masses and segment counts. Endpoint compositions reduce to pure-fluid saturation. A one-component bubble call is also supported.

Invalid inputs raise ArgumentError or DomainError. Numerical failures return `converged=false`, NaN result fields, and a reason. Callers should check convergence before using returned values. Finite scanning and multistart iteration can fail near critical conditions or when no distinct bubble solution exists.

Helmholtz derivatives use internal derivative arithmetic, including independent composition derivatives and density curvature. Differentiating the full chain expression includes the explicit chain-weight derivative omitted from printed A.35. Dispersion differentiation starts from A.10, avoiding the contribution-label typo in A.38. No association or polar contribution is included.

Finalization record: the discovery manifest is `submission.toml`; the entry file is `src/PCSAFT.jl`. The project received a reasoning-based consistency review. Tests are included for all 20 public states, pressure round trips, dilute limits, input rejection, independent finite-difference derivatives and chemical potentials, component permutation, zero fractions, and bubble equilibrium balances. Compilation and tests were not executed under the frozen tool-free delivery envelope.