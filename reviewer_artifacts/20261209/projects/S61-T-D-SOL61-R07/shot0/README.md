# PCSAFT

A self-contained Julia implementation of non-associating PC-SAFT for one- and two-component fluids. Component properties and interactions are explicit inputs. The library requires only Julia standard libraries and does not read a compound database or use reference results to calculate properties.

The evaluator manifest is `submission.toml`. It names `src/PCSAFT.jl`, module `PCSAFT`, and the functions `evaluate_state`, `evaluate_pressure`, and `bubble_point`.

Run from the project directory:

    julia --project=. examples/titan_binary.jl
    julia --project=. test/runtests.jl

Alternatively, the entry file can be loaded directly:

    include("src/PCSAFT.jl")
    using .PCSAFT

## Usage

    using PCSAFT

    x = [0.2, 0.8]
    m = [1.2414, 1.0]
    sigma = [3.2992, 3.7039]
    epsilon = [89.223, 150.030]
    mass = [28.0134, 16.0425]
    kij = [0.0 0.03; 0.03 0.0]

    s = evaluate_state(90.0, 1.5e5, x, m, sigma, epsilon, mass, kij, "liquid")
    if s.converged
        println(s.rho_mol_m3)
        println(s.lnphi)
        q = evaluate_pressure(90.0, s.rho_mol_m3, x, m, sigma, epsilon, kij)
        println(q.P_Pa)
    end

    b = bubble_point(110.0, x, m, sigma, epsilon, mass, kij)
    if b.converged
        println(b.P_Pa, " ", b.y_vapor)
    end

For a pure fluid, supply length-one vectors and a 1-by-1 zero interaction matrix.

## Inputs and outputs

- Temperature: K; pressure: Pa; molar density: mol/m³.
- `m`: positive segment numbers, including noninteger values.
- `sigma_A`: positive segment diameters in angstrom.
- `epsilon_K`: positive segment energies divided by Boltzmann's constant, in K.
- `molar_mass_g_mol`: positive molar masses in g/mol, as specified by the interface.
- `x`: nonnegative mole fractions summing to one. Small floating-point normalization discrepancies are corrected.
- `kij`: finite symmetric matrix with zero diagonal. Values are fixed during temperature differentiation.

`evaluate_state(T, P, x, m, sigma_A, epsilon_K, molar_mass_g_mol, kij, phase)` returns `rho_mol_m3`, `Z`, `Ares_J_mol`, `Hres_J_mol`, `Sres_J_mol_K`, `lnphi`, and `converged`. Additional outputs include mass density in kg/m³, packing fraction, residual chemical potentials divided by RT, and `Sres_PT_J_mol_K`.

`evaluate_pressure(T, rho, x, m, sigma_A, epsilon_K, kij)` returns `P_Pa`, `Z`, `Ares_J_mol`, and `converged`, plus the pressure derivative and mechanical-stability flag. Zero density returns P = 0, Z = 1, and Ares = 0. Fixed-density evaluation can return negative pressure; it evaluates the homogeneous EOS without asserting phase stability.

`bubble_point(T, x_liquid, m, sigma_A, epsilon_K, molar_mass_g_mol, kij)` requires two components and returns `P_Pa`, normalized `y_vapor`, `rho_liquid_mol_m3`, `rho_vapor_mol_m3`, and `converged`. Exact pure-composition endpoints are supported.

Invalid inputs raise an error. Unsuccessful state or bubble calculations return `converged=false`, NaN property fields, and a diagnostic. Check convergence before using results.

## Thermodynamic conventions

The dimensionless residual Helmholtz energy is a = Ares/(RT). Pressure follows Z = 1 + rho da/drho. Composition derivatives are taken independently at fixed temperature and molecular number density; they are not derivatives of normalized composition inputs.

Residual enthalpy is:

    Hres/(RT) = -T*(da/dT at fixed density and composition) + Z - 1

The required `Sres_J_mol_K` uses an ideal gas at the same temperature and density:

    Sres/R = -a - T*(da/dT at fixed density and composition)

This matches the supplied public entropy rows and the identity:

    Hres = Ares + T*Sres + RT*(Z - 1)

`Sres_PT_J_mol_K` uses the ideal gas at the same temperature and pressure:

    Sres_PT = Sres + R*log(Z)

It corresponds to Gross–Sadowski Appendix A, Eqs. A.47–A.48. Consequently:

    Hres - T*Sres_PT = Ares + RT*(Z - 1 - log(Z))

The public table's displayed compressibility field is Z minus one. The test fixture uses its derived Z values.

Constants are R = 8.31446261815324 J/(mol K), Avogadro's constant = 6.02214076e23 mol⁻¹, and 1 angstrom³ = 1e-30 m³. The corresponding Boltzmann constant is R/Avogadro's constant. Internal molecular number density is in angstrom⁻³; external density is molar density.

## Numerical methods and scope

A shared Helmholtz expression implements hard-sphere, chain, and both dispersion contributions. A small internal scalar derivative type propagates first and second derivatives. The contact expression includes the squared denominator from Eq. A.7. Differentiating the chain energy automatically includes the explicit component logarithm omitted from printed Eq. A.35.

Pressure turning points partition the density range for bracketed root refinement. Local pressure-derivative minima are refined to help resolve narrow spinodal regions. Admissible roots have positive pressure derivative and positive Z.

`"vapor"` selects the lowest-density admissible root; `"liquid"` selects the highest. `"stable"` minimizes Gibbs energy among homogeneous roots at the supplied composition. If only one root exists, all three choices use it. This selection is not a global mixture flash or a tangent-plane stability calculation.

The bubble solver uses pressure equality and equality of both component chemical potentials, with density and composition transformations, damped Newton steps, saturation-derived guesses, and additional parameter-based starting guesses. Returned candidates are independently checked against the liquid and vapor pressure roots and component fugacity equalities. Trial negative liquid pressures are permitted internally; returned coexistence pressures must be positive.

Root pressure closure uses a relative tolerance of 2e-8 with a numerical roundoff allowance. Final binary log-fugacity mismatch must be below 1e-7. Near critical coalescence, extremely low saturation pressures, or unresolved branch structure, a calculation may report failure. Distinct coexistence requires a liquid-to-vapor molar-density ratio greater than 1.0001. The packing fraction is restricted to the segment close-packing bound pi/(3*sqrt(2)).

Association, polar corrections, total ideal-gas caloric properties, solid heat capacities, ternary systems, and alkanofer transport models are outside this project's scope.

## References and verification record

The equations and universal coefficients follow Gross and Sadowski, “Perturbed-Chain SAFT: An Equation of State Based on a Perturbation Theory for Chain Molecules,” Industrial & Engineering Chemistry Research 40 (2001), 1244–1260, DOI: https://doi.org/10.1021/ie0003887.

The supplied Cordier Fortran implementation and Titan paper inform the examples and the chain-derivative correction. The Titan nitrogen parameters in the example are retained rather than replaced by the different nitrogen parameters in Gross's Table 2.

`test/public_states.csv` contains the 20 supplied frozen reference states. These rows are used only by tests. The tests also check thermodynamic identities, finite-difference derivatives, ideal-gas behavior, pressure round trips, component permutation, diameter scaling, mass independence of molar thermodynamics, zero-composition limits, phase branches, bubble fugacity closure, pure endpoints, and invalid-input rejection. Public comparisons allow rounded-reference and numerical differences; identities use tighter tolerances.

Manual reasoning checks covered equations, derivative rules, units, entropy conventions, interface signatures, phase selection, and failure handling. No compilation or numerical tests were executed during the tool-free attempt. The included self-checks are provided for the runner.