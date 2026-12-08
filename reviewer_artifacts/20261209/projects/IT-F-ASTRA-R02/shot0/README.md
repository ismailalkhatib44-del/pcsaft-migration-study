# TitanPCSAFT

A self-contained Julia implementation of non-associating PC-SAFT for pure fluids and binary mixtures. It uses explicit parameters and Julia Base only. Julia 1.9 or later is supported.

Load with `using TitanPCSAFT` under `julia --project=.`. The evaluator can instead include `src/TitanPCSAFT.jl` and use the module named in `submission.toml`.

## Usage

All vectors follow the same component order. Temperature is K, pressure Pa, molar density mol/m³, energy J/mol, and entropy J/(mol K). Input molar masses are g/mol, segment diameters are Å, and segment energies are epsilon/k in K.

Example Julia statements for the supplied N2/CH4 parameters:

    using TitanPCSAFT
    m = [1.2414, 1.0000]
    sigma = [3.2992, 3.7039]
    epsilon = [89.2230, 150.0300]
    mass = [28.0134, 16.0425]
    kij = [0.0 0.03; 0.03 0.0]
    x = [0.2, 0.8]

    liquid = evaluate_state(90.0, 1.5e5, x, m, sigma, epsilon,
                            mass, kij, "liquid")
    @assert liquid.converged
    pressure = evaluate_pressure(90.0, liquid.rho_mol_m3,
                                 x, m, sigma, epsilon, kij)
    bubble = bubble_point(110.0, x, m, sigma, epsilon, mass, kij)
    @assert bubble.converged
    println((bubble.P_Pa, bubble.y_vapor))

A pure-fluid example:

    methane = evaluate_state(298.15, 1.0e6, [1.0], [1.0],
                             [3.7039], [150.03], [16.0425],
                             zeros(1, 1), "stable")

Check `converged` before using any result. Invalid inputs throw `ArgumentError` or `DomainError`. A failed state or bubble solve returns `converged=false`, an explanatory `reason`, and NaN thermodynamic outputs.

## Thermodynamic conventions

The potential is alpha = Ares/(nRT). Pressure, fugacity, and temperature derivatives come from this same potential using an internal second-order forward differentiation type.

- Z is the full compressibility factor, including the ideal contribution of one. The supplied public website's displayed compressibility quantity is Z minus one.
- Ares compares the real fluid and ideal gas at the same temperature and density.
- Hres = RT[-T alpha_T + Z - 1], with alpha_T evaluated at fixed density and composition.
- `Sres_J_mol_K` compares entropies at the same temperature and density: -R[alpha + T alpha_T]. This matches the supplied public reference table.
- `Sres_TP_J_mol_K` additionally returns the same-temperature, same-pressure convention of Gross and Sadowski A.48: Sres + R log(Z).
- `Gres_J_mol` uses the same-temperature, same-pressure ideal-gas reference.
- `lnphi` contains natural logarithms of fugacity coefficients. Component fugacity is x_i P exp(lnphi_i).

Constants are R = 8.31446261815324 J/(mol K), N_A = 6.02214076e23 mol^-1, and 1 Å = 1e-10 m. Thus the implied Boltzmann constant is R/N_A. Parameters and returned arrays are not modified in place. There is no global mutable calculation state.

Mole fractions must be finite, nonnegative, and sum to one within 1e-8. Only this rounding discrepancy is normalized. Positive finite m, sigma, epsilon, and molar masses are required; m need not be an integer or exceed one. Finite symmetric kij matrices with zero diagonal are accepted.

## Density and equilibrium calculations

Density inversion identifies spinodals, splits the isotherm into mechanically stable intervals, and solves pressure on each interval using safeguarded Newton iteration. Additional local slope minimization helps resolve narrow spinodal pairs.

`"vapor"` selects the lowest-density available stable root; `"liquid"` selects the highest. With only one root, both select it. `"stable"` selects the root with minimum molar Gibbs energy at the specified composition. This is a homogeneous root selection, not a global mixture flash or tangent-plane stability test.

Fixed-density pressure evaluation also supports mechanically unstable states and negative calculated pressures, useful for inspecting an isotherm. Its `mechanically_stable` and `dP_drho` outputs distinguish these from stable states. Density zero returns the ideal limit. Packing fractions at or above pi/(3 sqrt(2)) are rejected.

The binary bubble solver enforces both component fugacity equalities in log-pressure and vapor log-composition-ratio coordinates. It uses safeguarded density solves, line search, and several starting estimates. It requires distinct liquid and vapor densities and does not accept the trivial homogeneous solution. Pure-composition endpoints use a saturation calculation. Critical, extremely low-pressure, or unusually difficult parameter sets can return nonconvergence; convergence is not claimed to be guaranteed.

## Scientific migration

The equations follow Gross and Sadowski, Industrial & Engineering Chemistry Research 40 (2001), 1244–1260, DOI 10.1021/ie0003887, especially Appendix A and Table 1. The supplied Titan Fortran implementation by Daniel Cordier and the supplied Cordier et al. (2021) Titan alkanofers paper informed the migration and examples.

The implementation preserves the hard-chain and dispersion model, Lorentz–Berthelot mixing, and explicit kij dependence. It incorporates the squared denominator in A.7 and the chain-composition derivative term identified in the Fortran comments. Differentiating the complete potential includes that term automatically.

The legacy pressure-path enthalpy differentiation is replaced with fixed-density differentiation. Molar mass is composition weighted. The incomplete association routine and empirical ideal-heat-capacity adjustments are outside the submitted non-associating contract.

## Checks and delivery note

Run `julia --project=. test/runtests.jl`, or use `Pkg.test()`.

Included checks cover all 20 supplied rounded public states, pressure/density inversion, potential derivative identities, entropy reference conversion, component permutation, zero-composition and dilute limits, input rejection, the cryogenic source example, and binary bubble fugacity equality.

This submission was produced under the frozen tool-free envelope. No Julia execution, compilation, or numerical tests were performed before delivery. Reasoning-based self-review checked coefficient transcription, unit conversions, automatic differentiation rules, thermodynamic reference conventions, root selection, and rejection of trivial bubble solutions.

Manifest: `submission.toml`. Entry file: `src/TitanPCSAFT.jl`. Tests: `test/runtests.jl`. The reference CSV is test data only and is never accessed by the implementation.