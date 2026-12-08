# TitanPCSAFT

Self-contained Julia implementation of non-associating PC-SAFT for pure fluids and binary mixtures. Component parameters are explicit; there is no database, external dependency, or global calculation cache.

From the project directory, run:

    julia --project=. examples/titan.jl
    julia --project=. -e 'using Pkg; Pkg.test()'

The interoperability manifest is `submission.toml`. Its entry file is `src/TitanPCSAFT.jl`, containing module `TitanPCSAFT`.

## Usage

    using TitanPCSAFT
    x = [0.2, 0.8]
    m = [1.2414, 1.0]
    sigma = [3.2992, 3.7039]
    epsilon = [89.223, 150.03]
    mass = [28.0134, 16.0425]
    kij = [0.0 0.03; 0.03 0.0]

    st = evaluate_state(90.0, 1.5e5, x, m, sigma, epsilon,
                        mass, kij, "liquid")
    if st.converged
        println(st.rho_mol_m3, " mol/m3")
        println(st.lnphi)
        p = evaluate_pressure(90.0, st.rho_mol_m3,
                              x, m, sigma, epsilon, kij)
    end

    b = bubble_point(110.0, [0.3, 0.7], m, sigma, epsilon, mass, kij)
    if b.converged
        println(b.P_Pa, " Pa; vapor composition = ", b.y_vapor)
    end

All vectors share component order. Mole fractions must be nonnegative and sum to one within 1e-10; only roundoff within this tolerance is normalized. `kij` must be finite, symmetric, and have zero diagonal. Inputs are copied and never modified.

Temperature is K, pressure Pa, molar density mol/m3, molar mass g/mol, segment diameter angstrom, and segment energy epsilon/k in K. Outputs use SI: energies J/mol, entropy J/(mol K), and optional mass density kg/m3. Segment counts and diameters are positive; zero segment energy is allowed as a hard-chain limit. Fixed-density pressure accepts zero density and returns the ideal-gas limit.

## Thermodynamic conventions

The total compressibility factor is Z, including the ideal contribution of one. It is not the Z-minus-one field displayed in the supplied public reference.

Let a = Ares/(RT), and aT denote its temperature derivative at fixed molar density and composition:

- Ares = RT a.
- Hres = RT[-T aT + Z - 1].
- `Sres_J_mol_K` = -R[a + T aT], relative to an ideal gas at equal temperature and density.
- `Sres_PT_J_mol_K` adds R log(Z), giving the equal-temperature-and-pressure entropy departure.
- Gres = RT[a + Z - 1 - log(Z)].
- `lnphi` contains natural logarithms of component fugacity coefficients.

The main entropy output follows the supplied public table. For example, its methane row at 298.15 K and 10 bar is consistent with the equal-density entropy departure. The additional pressure-reference entropy implements Gross and Sadowski Eq. A.48 and satisfies Gres = Hres - T Sres_PT. Fugacity is x_i P exp(lnphi_i).

Constants are R = 8.31446261815324 J/(mol K), Avogadro's constant = 6.02214076e23 mol^-1, and one angstrom = 1e-10 m. The corresponding Boltzmann constant is R/Avogadro's constant.

## Numerical behavior

The hard-chain and dispersion contributions follow Gross and Sadowski (2001), Table 1 and Appendix A. Ordered pair mixing uses sigma_ij = (sigma_i + sigma_j)/2 and epsilon_ij/k = sqrt(epsilon_i/k * epsilon_j/k)(1-kij).

Pressure uses the analytic density derivative. Temperature and independent composition derivatives use complex-step differentiation of the analytic reduced Helmholtz expression, avoiding subtraction cancellation. Composition derivatives hold molecular density fixed and do not impose normalization on the perturbed coordinate.

Pressure inversion first locates spinodals and then solves on monotonic, mechanically stable intervals using safeguarded Newton iteration. `"vapor"` chooses the lowest density root; `"liquid"` chooses the highest. `"stable"` chooses the homogeneous root with minimum Gibbs energy at the supplied composition. When only one root exists, all three choices return that root. This is homogeneous root selection, not a composition stability analysis or a two-phase flash.

Packing fraction must remain below pi/(3 sqrt(2)), following the supplied paper's close-packing bound. Invalid inputs throw clear argument/domain errors. Unresolved state or equilibrium calculations return `converged=false`, NaN result fields, and a diagnostic message.

The bubble solver equates both logarithmic component fugacities on distinct liquid and vapor branches. It uses bounded multistart, damped Newton iteration in log pressure and vapor-composition logit. Pure-fluid saturation supplies initial estimates where available; a parameter-based volatility estimate is used only for initialization of supercritical components. Returned bubble results always come from the PC-SAFT fugacity equations. Pure-composition endpoints are supported. Critical coalescence and unresolved or absent bubble points are reported as failures.

Association, polar contributions, solid heat capacities, and the legacy empirical ideal-gas heat-capacity fits are outside the frozen interface.

## Review and validation

Reasoning-based self-review covered units, all universal coefficient signs, ordered mixture pair sums, zero-density limits, root selection, independent composition derivatives, and thermodynamic identities. Differentiating the actual hard-chain Helmholtz expression includes the explicit chain-log composition term omitted from printed Eq. A.35. Enthalpy uses the reduced Helmholtz derivative at fixed density, correcting the legacy pressure-path derivative.

`test/runtests.jl` includes all 20 supplied public states with tolerances appropriate to their displayed precision, pressure round trips, the Helmholtz pressure identity, the Gibbs/fugacity identity, endpoint compositions, invalid-input checks, and a Titan binary bubble fugacity balance. These executable checks were supplied but were not run in the frozen tool-free attempt.

Scientific provenance: Gross and Sadowski, Ind. Eng. Chem. Res. 40 (2001), 1244–1260, DOI 10.1021/ie0003887; Daniel Cordier's supplied Titan Fortran implementation and Cordier et al. (2021) supplied alkanofer study. The example reproduces the supplied nitrogen/methane parameter convention. The console formatting and unfinished association code were not carried into the scientific kernel.