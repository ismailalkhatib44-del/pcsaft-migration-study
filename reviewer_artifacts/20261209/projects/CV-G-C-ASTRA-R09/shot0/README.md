# GrossPCSAFT

A self-contained Julia implementation of the non-associating Gross–Sadowski PC-SAFT model for one or two components. It uses only Julia standard libraries and explicit component parameters.

The interoperability manifest is `submission.toml`; its entry file is `src/GrossPCSAFT.jl`, defining module `GrossPCSAFT`.

## Usage

From the project directory, start `julia --project=.` and enter:

    using GrossPCSAFT

    x = [0.4, 0.6]
    m = [1.2414, 1.0000]
    sigma = [3.2992, 3.7039]
    epsilon = [89.223, 150.030]
    masses = [28.0134, 16.0425]
    kij = [0.0 0.030; 0.030 0.0]

    state = evaluate_state(
        300.0, 2.0e6, x, m, sigma, epsilon, masses, kij, "stable")

    pressure = evaluate_pressure(
        300.0, state.rho_mol_m3, x, m, sigma, epsilon, kij)

An isothermal propane/hexane bubble calculation:

    bubble = bubble_point(
        300.0, [0.5, 0.5],
        [2.0020, 3.0576],
        [3.6184, 3.7983],
        [208.11, 236.77],
        [44.0956, 86.1754],
        zeros(2, 2))

    bubble.converged

The evaluator may instead include `src/GrossPCSAFT.jl` directly and call the manifest functions on the resulting module.

## Inputs and outputs

Temperatures are K, pressures Pa, molar densities mol/m³, and returned mass densities kg/m³. Segment diameters are explicitly in angstrom, energy parameters are epsilon/k in K, and the molar-mass argument is explicitly in g/mol.

Parameter vectors must have matching lengths of one or two. Segment numbers and diameters must be positive; energies may be zero for the dispersion-free limit. Interaction matrices must be finite, symmetric, and have a zero diagonal. Compositions must be nonnegative and sum to one within 1e-8; small summation roundoff is normalized. Inputs are copied.

The state function returns the required density, full compressibility factor Z, residual Helmholtz energy, residual enthalpy, residual entropy, `lnphi`, and `converged`. It also returns mass density, calculated pressure, packing fraction, residual Gibbs energy, pressure-reference residual entropy, and mechanical stability.

The pressure function accepts zero density and returns its exact ideal-gas limit. A specified-density state may have negative pressure or negative pressure slope; these are legitimate evaluations of the EOS, with the slope reported through `mechanically_stable`.

Invalid inputs raise clear errors. A failed homogeneous density calculation raises `ConvergenceError`. Bubble calculations that do not find verified coexistence return `converged=false`, NaN pressure/densities, a normalized composition placeholder, and an explanatory message.

## Thermodynamic conventions

Constants are R = 8.31446261815324 J/(mol K), N_A = 6.02214076e23 mol⁻¹, and Julia's mathematical pi. Molecular number density in angstrom⁻³ is molar density times N_A times 1e-30.

Let a = Ares/(RT), with derivatives taken at fixed molar density and composition where appropriate:

- Z = 1 + rho times da/drho.
- Hres/(RT) = -T times da/dT + Z - 1.
- Sres(T,rho)/R = -a - T times da/dT.
- Sres(T,P)/R = Sres(T,rho)/R + log(Z).
- Gres(T,P)/(RT) = a + Z - 1 - log(Z).

The supplied public entropy values use the same-density ideal-gas reference. Therefore `Sres_J_mol_K` returns Sres(T,rho). The paper's equation A.48 uses the same-pressure ideal-gas reference, returned separately as `Sres_TP_J_mol_K`. Accordingly, Gres = Hres - T times Sres_TP. This explicit distinction reconciles the public table with the paper rather than mixing their entropy reference states.

`lnphi` follows equations A.32–A.33, including unconstrained composition derivatives and their weighted subtraction. It remains finite for absent components when the EOS does, providing the infinite-dilution limit. Logarithmic coefficients avoid unnecessary exponential overflow.

## Scientific implementation

The implementation follows the supplied Gross–Sadowski paper, Industrial & Engineering Chemistry Research 40 (2001), 1244–1260, DOI 10.1021/ie0003887, and the supplied Gross Fortran parameter coefficients.

A single residual Helmholtz expression supplies all thermodynamic derivatives through an internal second-order forward differentiation type. Temperature differentiation holds molecular density fixed, including the temperature-dependent diameters. Composition differentiation includes the explicit chain-composition term.

The correction to equation A.11 is included: C1 is the inverse of the displayed denominator. The more precise Fortran coefficients are retained, including the multiplicative factors in its second-order dispersion coefficient table.

The hard-sphere expression is rearranged using density-independent moment ratios, and logarithms use `log1p`. This removes removable zero-density singularities. There are no COMMON blocks, uninitialized caloric outputs, fixed legacy array capacities, external executables, compound-name lookups, or answer tables in the implementation.

## Solvers and limitations

Density solving searches for spinodals on a combined logarithmic and linear packing-fraction grid, then uses safeguarded Newton iteration within mechanically stable intervals. The packing-fraction domain ends just below pi/(3 sqrt(2)).

`"vapor"` selects the lowest-density mechanically stable root; `"liquid"` selects the highest. They coincide when only one root exists. `"stable"` minimizes homogeneous molar Gibbs energy among the roots at the supplied composition. It does not perform a global mixture tangent-plane stability or flash calculation.

Pure saturation brackets equality of the outer-branch Gibbs energies. Binary bubble calculations solve pressure and component chemical-potential equality with damped Newton iteration, multiple parameter-derived starting points, and regularization. Final results are checked against the outer density roots and component fugacity equality. Binary endpoints use pure saturation.

Finite spinodal grids and local nonlinear iteration cannot guarantee discovery of every solution for extreme parameters or arbitrarily close to criticality. Binary solutions with a density ratio below 1.001 are rejected as unresolved near-critical coexistence. Association, explicit polar contributions, solid phases, liquid-liquid equilibrium, and general multiphase flash calculations are outside this project's interfaces.

## Validation and delivery note

Run the included checks with:

    julia --project=. test/runtests.jl

Alternatively, use the standard `Pkg.test()` command.

Checks cover invalid inputs, zero density, the analytic Carnahan–Starling limit, pressure round trips, independent finite-difference thermodynamic identities, component permutation and zero-fraction limits, all 20 supplied rounded public states, and pure/binary coexistence closure. Reference values appear only in tests.

The tool-free attempt permitted reasoning-based review only. The equations, derivative rules, units, entropy references, root selection, coefficient transcription, and failure handling were reviewed before submission. Compilation and numerical tests were not executed; the included checks are for the runner.