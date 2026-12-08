# PCSAFT

A self-contained Julia implementation of non-associating PC-SAFT for one or two components, using Gross and Sadowski (2001), Table 1 and Appendix A. Only Julia standard libraries are used. Component parameters and binary interactions are explicit inputs.

Load with `using PCSAFT` in this project's environment, or use `include("src/PCSAFT.jl"); using .PCSAFT`. The evaluator entry points are declared in `submission.toml`.

## Units and inputs

External units are K, Pa, mol/m³, kg/m³, J/mol, and J/(mol K). `sigma_A` is in angstrom, `epsilon_K` is epsilon/k in K, and input molar masses are in g/mol.

Constants are R = 8.31446261815324 J/(mol K) and N_A = 6.02214076e23 mol⁻¹. Molecular number density in Å⁻³ equals molar density times N_A times 10⁻³⁰. The implied Boltzmann constant is R/N_A.

Parameter vectors must have matching lengths of one or two. Segment numbers, diameters, and masses must be positive; energies may be zero for the hard-chain limit. Mole fractions must be nonnegative and sum to one within 10⁻⁸; accepted compositions are normalized internally. `kij` must be a finite symmetric matrix with zero diagonal. Unlike segment diameters use the arithmetic mean, and unlike energies use the geometric mean multiplied by `(1-kij)`.

## Usage

For a methane/propane state:

    using PCSAFT
    m = [1.0, 2.0020]
    sigma = [3.7039, 3.6184]
    epsilon = [150.03, 208.11]
    mass = [16.0425, 44.0956]
    kij = zeros(2, 2)
    x = [0.5, 0.5]

    s = evaluate_state(423.15, 8.0e6, x, m, sigma, epsilon, mass, kij, "stable")
    s.converged || error(s.status)
    s.rho_mol_m3
    s.lnphi

    fixed = evaluate_pressure(423.15, s.rho_mol_m3, x, m, sigma, epsilon, kij)

For a propane/hexane bubble point:

    b = bubble_point(330.0, [0.5, 0.5],
                     [2.0020, 3.0576], [3.6184, 3.7983],
                     [208.11, 236.77], [44.0956, 86.1754], zeros(2, 2))
    b.converged || error(b.status)
    b.P_Pa
    b.y_vapor

Binary pure composition endpoints and a single-component bubble call return pure-fluid saturation when it can be established.

## Thermodynamic conventions

The reduced residual Helmholtz energy is `a = Ares/(R*T)`. Compressibility is the full `Z = P/(rho*R*T)`, including the ideal contribution of one. The public reference field displaying “compressibility factor” is instead Z−1.

Temperature derivatives are evaluated at fixed molar density and composition. The required outputs use:

- `Ares_J_mol = R*T*a`.
- `Hres_J_mol = R*T*(-T*a_T + Z-1)`.
- `Sres_J_mol_K = -R*(a + T*a_T)`.

The supplied public entropy values use the ideal-gas reference at the same temperature and density. Accordingly, the required entropy field follows that convention. The additional `Sres_TP_J_mol_K` uses the ideal-gas reference at the same temperature and pressure and equals `Sres_J_mol_K + R*log(Z)`, following Appendix A.47–48.

`lnphi` contains natural logarithms of fugacity coefficients at the state's temperature and pressure. Composition derivatives treat mole fractions as independent before applying the chemical-potential projection in Appendix A.33. The additional `Gres_J_mol` uses the temperature/pressure reference. Neither absolute thermodynamic properties nor ideal-gas heat capacities are supplied.

## Numerical behavior

Pressure and compressibility are evaluated analytically. A small internal forward differentiation implementation supplies temperature and composition derivatives of the complete Helmholtz expression. Density-independent moment ratios avoid the hard-sphere formula's removable zero-density singularity.

Density calculations locate spinodals, bracket roots on mechanically stable branches, and solve scalar pressure equations by bisection. `"vapor"` selects the smallest stable density root and `"liquid"` the largest. `"stable"` selects the minimum homogeneous Gibbs energy among those roots at the specified composition. This is homogeneous root selection; it does not perform a mixture flash or a global composition stability analysis.

Pure saturation equates fugacities between separate density branches. Binary bubble calculations solve pressure equality and both component chemical-potential equalities using damped Newton iterations with multiple physical initial guesses. Successful solutions undergo an independent density-branch verification.

Invalid inputs raise informative errors. Unsuccessful density or equilibrium solves return `converged=false` and a diagnostic `status`; numerical failure outputs are NaN. Fixed-density evaluation also permits mechanically unstable homogeneous states, which are useful for examining isotherms. The packing fraction must stay below π/(3√2). Coexistence with a density ratio within 1.001 of unity is deliberately reported as unresolved. Very low saturation pressures may exceed Float64 liquid-pressure resolution.

Always inspect `converged`. A failed bubble search means no solution was verified by this solver, and does not establish that coexistence is physically impossible.

## Self-checks and delivery note

Run the included standard-library tests with:

    julia --project=. -e 'using Pkg; Pkg.test()'

The tests cover all 20 supplied rounded public states, fixed-density pressure reconstruction, independent finite-difference thermodynamic and chemical-potential derivatives, component permutation, zero density, pure and binary coexistence, and invalid inputs. Reference rows occur only in the tests.

Manifest: `submission.toml`. Entry file: `src/PCSAFT.jl`. A reasoning-based review checked SI conversion, coefficient ordering, the C1 derivative sign, complete chain composition derivatives, entropy references, density branch selection, and exclusion of trivial coexistence solutions. Compilation and tests were not executed because the delivery envelope prohibits tools.