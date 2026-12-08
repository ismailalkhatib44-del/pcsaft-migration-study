# ChainSAFT

A self-contained Julia implementation of non-associating PC-SAFT for pure fluids and binary mixtures, based on Joachim Gross's supplied `PC_SAFT_PROP.f` and Gross and Sadowski (2001), *Industrial & Engineering Chemistry Research* 40, 1244–1260, DOI 10.1021/ie0003887.

The discovery manifest is `submission.toml`. The entry file is `src/ChainSAFT.jl`, which defines module `ChainSAFT`. No external packages or parameter databases are required.

## Usage

Start Julia in the project directory with `julia --project=.` and enter the following expressions.

    using ChainSAFT

    m = [1.2414, 1.0000]
    sigma = [3.2992, 3.7039]
    epsilon = [89.223, 150.030]
    mass = [28.0134, 16.0425]
    kij = [0.0 0.030; 0.030 0.0]
    x = [0.5, 0.5]

    a = evaluate_state(298.15, 8.0e6, x, m, sigma, epsilon,
                       mass, kij, "stable")
    a.rho_mol_m3
    a.Z
    a.lnphi
    a.Hres_J_mol

    p = evaluate_pressure(298.15, a.rho_mol_m3, x, m, sigma,
                          epsilon, kij)
    p.P_Pa

A pure-fluid call uses single-entry vectors and a 1 by 1 interaction matrix.

    methane = evaluate_state(298.15, 1.0e6, [1.0], [1.0],
                             [3.7039], [150.03], [16.0425],
                             zeros(1,1), "stable")

An isothermal propane–hexane bubble calculation uses the same component order in every argument.

    b = bubble_point(300.0, [0.4, 0.6],
                     [2.0020, 3.0576], [3.6184, 3.7983],
                     [208.11, 236.77], [44.0956, 86.1754],
                     zeros(2,2))

    if b.converged
        @show b.P_Pa b.y_vapor
        @show b.rho_liquid_mol_m3 b.rho_vapor_mol_m3
    end

## Units and conventions

Temperature is in K, pressure in Pa, molar density in mol/m³, and mass density in kg/m³. The component inputs are dimensionless segment number, segment diameter in Å, dispersion energy divided by Boltzmann's constant in K, and molar mass in g/mol. Binary interactions are symmetric, dimensionless and have zero diagonal.

The implementation uses `R = 8.31446261815324 J/(mol K)`, Avogadro's constant `6.02214076e23 mol⁻¹`, and `1 Å³ = 1e-30 m³`.

`Z` includes the ideal-gas contribution. `lnphi` contains natural logarithms of fugacity coefficients in input order. Energies are in J/mol and entropies in J/(mol K).

The supplied public entropy values agree with the residual entropy at equal temperature and volume. Consequently `Sres_J_mol_K` uses

    Sres(T,V) = (Hres - Ares)/T - R*(Z-1).

Appendix A also defines the residual entropy at equal temperature and pressure. It is available separately as `Sres_TP_J_mol_K` and equals `Sres(T,V) + R*log(Z)`. The returned Gibbs energy uses this fixed-pressure convention.

## Numerical method

The model evaluates the reduced residual Helmholtz energy with temperature-dependent hard-sphere diameters, the hard-chain contact correction, and both dispersion perturbation terms. The universal coefficients retain the precision of the supplied Fortran source. The compressibility correction in A.11 includes the reciprocal documented by Gross.

Second-order forward differentiation supplies pressure, pressure slopes, temperature derivatives and composition derivatives from the same thermodynamic potential. No finite differences are needed in the property routines.

Density inversion locates mechanically stable intervals below the close-packing limit and uses bracketed Newton iteration. `"vapor"` selects the lowest stable density and `"liquid"` the highest. When only one stable root exists, both select that root. `"stable"` minimizes the homogeneous residual Gibbs energy over the available roots at the specified composition. It does not perform a composition-changing flash calculation.

Bubble calculations solve the chemical-potential equalities in logarithmic vapor-density and composition coordinates, with liquid density obtained by pressure inversion. The solver checks distinct densities, mechanical stability, composition stability, pressure agreement and fugacity residuals. Close to criticality or outside the two-phase region it can return `converged=false` with NaN property fields.

Invalid input raises an explicit exception. Fixed-density evaluations permit negative calculated pressure and report mechanical stability separately. Association, explicit polar terms and multicomponent flashes are outside scope.

## Verification

Run `julia --project=. test/runtests.jl` from the project directory. The tests contain the 20 supplied public states, pressure round trips, derivative checks, component permutation checks, bubble fugacity equality, a pure-composition saturation endpoint and invalid-input checks.

The submission was reviewed by reasoning through the coefficient scaling, density conversion, Helmholtz derivatives, entropy references, phase-root selection and equilibrium Jacobian. The frozen tool-free delivery conditions prevented compilation and execution. The included tests have not been run.