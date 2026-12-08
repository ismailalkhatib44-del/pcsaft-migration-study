# TitanPCSAFT

A self-contained Julia implementation of non-associating PC-SAFT for explicit one-component and binary parameter sets. It requires Julia 1.6 or later and has no runtime dependencies outside Julia Base.

The scientific kernel follows the supplied Daniel Cordier Titan implementation and its Gross and Sadowski (2001) equations. It includes the hard-sphere, chain, and dispersion contributions, the supplied seven universal coefficient rows, and Lorentz–Berthelot mixing:

    sigma_ij = (sigma_i + sigma_j)/2
    epsilon_ij/k = sqrt(epsilon_i/k * epsilon_j/k) * (1 - kij)

Association, polar contributions, and the legacy empirical heat-capacity routines are outside the submission scope. No database, external executable, reference-result lookup, or component-name dispatch is used.

## Usage

Start Julia with `julia --project=.`. For example:

    using TitanPCSAFT
    x = [0.2, 0.8]
    m = [1.2414, 1.0]
    sigma = [3.2992, 3.7039]
    epsilon = [89.223, 150.030]
    masses = [28.0134, 16.0425]
    kij = [0.0 0.03; 0.03 0.0]

    vapor = evaluate_state(90.0, 150000.0, x, m, sigma, epsilon,
                           masses, kij, "vapor")
    liquid = evaluate_state(90.0, 150000.0, x, m, sigma, epsilon,
                            masses, kij, "liquid")

    fixed = evaluate_pressure(90.0, liquid.rho_mol_m3,
                              x, m, sigma, epsilon, kij)

    bubble = bubble_point(110.0, x, m, sigma, epsilon, masses, kij)

Inspect `converged` before using a result. A pure-fluid calculation uses length-one vectors and a 1-by-1 zero interaction matrix.

The manifest `submission.toml` identifies `src/TitanPCSAFT.jl`, module `TitanPCSAFT`, and the three required functions. The file can also be loaded directly with `include("src/TitanPCSAFT.jl")` followed by `using .TitanPCSAFT`.

## Units and residual conventions

External temperatures are K, pressures Pa, molar densities mol/m3, mass densities kg/m3, energies J/mol, and entropies J/(mol K). Segment diameters are supplied in angstrom; molar masses are supplied in g/mol, as specified by the interface.

Constants are `R = 8.31446261815324 J/(mol K)` and `N_A = 6.02214076e23 mol^-1`. One angstrom is `1e-10 m`. Internal number density is molecules per cubic angstrom.

Let `a = Ares/(R*T)`. All temperature derivatives below hold molar density, composition, and the supplied interaction matrix fixed:

    Z = 1 + rho * da/drho
    Ares = R*T*a
    Ures = -R*T^2 * da/dT
    Hres = Ures + R*T*(Z - 1)
    Sres = -R*(a + T*da/dT)

The required `Sres_J_mol_K` references an ideal gas at the same temperature and density. This reproduces the entropy convention of the supplied public table. The additional `Sres_TP_J_mol_K` references the same temperature and pressure and equals `Sres + R*log(Z)`. Consequently:

    Hres - T*Sres_TP = Gres = R*T*sum(x .* lnphi)

`lnphi` contains natural logarithms of fugacity coefficients. `Z` is the total compressibility factor; the public website's displayed field was `Z - 1`.

## Numerical behavior

An internal second-order forward differentiator supplies density, temperature, and composition derivatives of one Helmholtz kernel. Thermodynamic derivatives do not depend on numerical differences or an ideal-gas heat-capacity fit.

Density inversion brackets monotonic pressure branches using spinodals, with local derivative-minimum refinement near critical conditions. `"vapor"` selects the lowest-density mechanically stable root; `"liquid"` selects the highest. `"stable"` compares homogeneous Gibbs energies at the specified composition. It does not perform a mixture flash or a global phase-split stability analysis.

The binary bubble calculation solves pressure equality and both fugacity equalities with an analytic Jacobian, positive-density variables, a vapor-composition logit, and backtracking. Accepted solutions must have separate phases, positive pressure derivatives, and the expected extreme density branches. Pure composition endpoints use pure-fluid saturation. Volatility estimates only initialize iteration; accepted outputs satisfy the full EOS.

Composition vectors must be nonnegative and sum to one within `1e-10`. Roundoff within that tolerance is normalized. Component parameters and molar masses must be finite and positive. Interaction matrices must be finite, symmetric, and have zero diagonal. Inputs are copied and never modified.

Invalid inputs raise clear exceptions. Failed state or bubble calculations return `converged=false` and a message, or raise a numerical error. Fixed-density pressure evaluation permits unstable or negative-pressure EOS states within `0 < eta < 1`; its convergence flag describes algebraic evaluation, while its pressure derivative exposes mechanical stability.

## Validation and delivery note

Run the supplied self-tests with:

    julia --project=. test/runtests.jl

The tests cover all 20 supplied public states, dilution, pressure inversion, residual identities, temperature derivatives, equivalent-component reduction, component permutation, input validation, and binary/pure-endpoint fugacity closure.

This delivery was prepared under the tool-free envelope. No compilation or tests were executed. Reasoning-based self-review checked the coefficient transcription, density conversion, dilute-limit hard-sphere reformulation, fixed-density temperature derivatives, composition projection for chemical potentials, bubble Jacobian, phase selection, and residual entropy reference.

Scientific attribution: Daniel Cordier, supplied `mod_pcsaft.f08` and demonstrations (2013–2021); Gross and Sadowski, Industrial & Engineering Chemistry Research 40 (2001), 1244–1260, as cited and transcribed in the supplied source. Public validation numbers are the supplied frozen EgiChem table.