# TitanPCSAFT

A self-contained Julia implementation of non-associating PC-SAFT for pure fluids
and binary mixtures. Component parameters are explicit; there is no database,
external dependency, or compound-name dispatch.

Load with `julia --project=.` and `using TitanPCSAFT`, or directly with
`include("src/TitanPCSAFT.jl"); using .TitanPCSAFT`.

Example:

    using TitanPCSAFT

    x = [0.5, 0.5]
    m = [1.2414, 1.0]
    sigma = [3.2992, 3.7039]
    epsilon = [89.223, 150.03]
    mw = [28.0134, 16.0425]
    kij = [0.0 0.03; 0.03 0.0]

    state = evaluate_state(298.15, 2e6, x, m, sigma, epsilon, mw, kij, "stable")
    @assert state.converged
    println(state.rho_mol_m3, " ", state.phi)

    pressure = evaluate_pressure(298.15, state.rho_mol_m3,
                                 x, m, sigma, epsilon, kij)

    bubble = bubble_point(110.0, x, m, sigma, epsilon, mw, kij)
    @assert bubble.converged
    println(bubble.P_Pa, " ", bubble.y_vapor)

## Units and conventions

Inputs use K, Pa, and mol/m3. Segment diameters use angstrom; energy parameters
are epsilon/k in K. The explicitly named molar-mass input uses g/mol.
Outputs use mol/m3, kg/m3, J/mol, and J/(mol K).

Constants are R = 8.31446261815324 J/(mol K), Avogadro's constant
6.02214076e23 mol^-1, and 1 angstrom^3 = 1e-30 m^3. Internally, molecular
number density uses angstrom^-3. Pressure uses rho_molar R T Z consistently.

Z includes the ideal contribution of one. Ares is molar residual Helmholtz
energy. Hres is residual enthalpy relative to the ideal gas at the same
temperature.

The supplied public entropy values use an ideal reference at the same
temperature and molar density. Accordingly, `Sres_J_mol_K` is

    Sres/R = -T*(partial ares/partial T)_rho,x - ares,

where ares = Ares/(RT). The additional `Sres_PT_J_mol_K` adds `R*log(Z)` and
uses the ideal reference at the same temperature and pressure, as in Gross
and Sadowski A.48. `Gres_PT_J_mol` uses that pressure reference.

`lnphi` and `phi` are fugacity coefficients: f_i = x_i P phi_i.
`mu_res_over_RT` is the residual chemical potential with the density reference.
Composition derivatives are unconstrained at fixed molar density internally;
public compositions must be normalized. Zero mole fractions are supported,
including fugacity coefficients at infinite dilution.

## Numerical behavior

Density roots are bracketed in packing fraction below pi/(3 sqrt(2)).
Logarithmic and linear grids cover dilute and dense regions. Turning-point
brackets supplement the direct pressure scan. Only mechanically stable roots
are eligible.

`"vapor"` chooses the lowest eligible density; `"liquid"` chooses the highest.
When only one root exists, both choose that root. `"stable"` chooses the
homogeneous root with the smallest Gibbs energy. It does not perform a
multiphase stability or flash calculation.

Bubble calculations solve both component log-fugacity equations using separate
density branches and damped Newton steps in log-pressure and vapor logit.
A low-pressure liquid fugacity provides initialization. Convergence requires
distinct positive phase densities and verified pressure and fugacity residuals.
Binary endpoints use a pure saturation solve.

Invalid dimensions, compositions, parameters, or phase names throw descriptive
errors. A failed root or equilibrium solve returns `converged=false` with a
reason; callers should check it. Fixed-density calculations allow negative
calculated pressures and return the exact zero-density ideal limit.

Finite bracketing grids and multiple initial guesses are numerical limits:
the solver reports failure when it cannot resolve a branch or equilibrium.
Association, polar contributions, solid properties, and ideal heat-capacity
correlations are outside this project's scope.

## Scientific implementation and migration

Equations follow Gross and Sadowski, Ind. Eng. Chem. Res. 40 (2001),
1244–1260, DOI 10.1021/ie0003887, particularly Appendix A and Table 1.
The supplied Daniel Cordier Titan Fortran implementation informed the migration.

The implementation retains Lorentz diameters and
epsilon_ij/k = sqrt(epsilon_i/k * epsilon_j/k)*(1-kij).
It uses the squared contact-function denominator from A.7, inverse C1,
and negative C2. Forward differentiation of the Helmholtz expression includes
the chain composition term omitted in printed A.35 but present in the supplied
Fortran correction. Temperature derivatives hold molar density fixed and
differentiate reduced Helmholtz energy, correcting the legacy enthalpy route.
Molar masses are composition weighted.

## Verification and delivery note

Manifest: `submission.toml`. Entry file: `src/TitanPCSAFT.jl`.

Run included self-tests with `julia --project=. test/runtests.jl`.
They cover public density, fugacity, caloric values and nine bubble examples,
pressure round trips, Helmholtz derivative identities, entropy references,
component permutation, dilute limits, and invalid inputs.

Reasoning-based self-review checked units, polynomial indices, root selection,
composition differentiation, contact-function terms, caloric reference states,
and rejection of the trivial bubble solution. No compilation or tests were
executed in the frozen tool-free attempt.