# TitanPCSAFT

A self-contained Julia implementation of non-associating PC-SAFT for one or two components. It uses explicit parameters and Julia Base; the test suite additionally uses the standard library Test.

Start Julia with `julia --project=.` and use:

    using TitanPCSAFT
    m = [1.2414, 1.0]
    sigma = [3.2992, 3.7039]
    epsilon = [89.223, 150.030]
    mass = [28.0134, 16.0425]
    kij = [0.0 0.03; 0.03 0.0]
    x = [0.2, 0.8]
    s = evaluate_state(90.0, 1.5e5, x, m, sigma, epsilon, mass, kij, "liquid")
    p = evaluate_pressure(90.0, s.rho_mol_m3, x, m, sigma, epsilon, kij)
    b = bubble_point(110.0, x, m, sigma, epsilon, mass, kij)

Run the example with `julia --project=. examples/titan.jl`. Run tests with `julia --project=. test/runtests.jl` or `julia --project=. -e 'using Pkg; Pkg.test()'`.

## Inputs and outputs

Temperature is K, pressure Pa, molar density mol/m3, mass density kg/m3, energies J/mol, and entropy J/(mol K). Component inputs are segment number `m`, diameter `sigma_A` in angstrom, energy `epsilon_K = epsilon/kB` in K, and molar mass in g/mol. Composition must be nonnegative and sum to one within 1e-8; small rounding discrepancies are normalized. Component vectors must have matching dimensions. Interaction matrices must be finite, symmetric, and have zero diagonal. Inputs are copied, and calls do not mutate caller data.

The constants are R = 8.31446261815324 J/(mol K), Avogadro's number = 6.02214076e23 mol^-1, Boltzmann's constant = 1.380649e-23 J/K, and 1 angstrom = 1e-10 m. Pressure and molar energies consistently use the specified R.

`evaluate_state` returns density, total Z, residual Helmholtz energy, residual enthalpy, residual entropy, log fugacity coefficients, and convergence status. Additional outputs include mass density, residual Gibbs energy, residual chemical potentials divided by RT, packing fraction, and pressure-reference residual entropy.

There are two entropy reference conventions in the supplied material. The supplied public table uses an ideal gas at the same temperature and density. Accordingly, the required `Sres_J_mol_K` field is:

    Sres/R = -a - T*(da/dT)_rho,x

The additional `Sres_PT_J_mol_K` field uses the ideal gas at the same temperature and pressure, as in Gross and Sadowski Appendix A:

    Sres_PT = Sres + R*log(Z)

Here `a = Ares/(RT)`. Enthalpy uses `Hres/(RT) = -T*(da/dT)_rho,x + Z - 1`. These conventions give `Hres = Ares + T*Sres + RT*(Z-1)` and `Gres = Hres - T*Sres_PT`.

## Numerical behavior

The implementation uses the hard-chain reference, second-order dispersion, Table 1 constants, and Lorentz-Berthelot combining rules from Gross and Sadowski (2001). Association and polar terms are outside scope. No compound database or external thermodynamic library is required.

Pressure extrema partition the packing-fraction domain before safeguarded density root solutions. `"vapor"` selects the smallest mechanically stable root; `"liquid"` selects the largest. `"stable"` selects the root with minimum homogeneous Gibbs energy at the specified composition. This selection does not perform a mixture stability analysis or a two-phase flash.

The search domain ends below the close-packing limit pi/(3*sqrt(2)). Sampling-based identification of extrema is finite resolution; extremely narrow critical regions may require further numerical refinement. Near criticality, distinct-phase bubble solutions may be reported as unsuccessful.

Temperature and unconstrained composition derivatives use complex-step differentiation of the same Helmholtz expression. This retains the explicit chain composition term absent from the printed A.35 equation and avoids differentiating along a pressure-dependent density solution.

Bubble points solve both logarithmic fugacity equations using positive pressure and normalized vapor composition. A scalar pressure bracket with vapor substitution provides an additional solving path. Pure endpoints use equality of liquid and vapor Gibbs energy. A successful bubble has distinct phase densities; the trivial homogeneous solution is rejected.

Invalid input raises an explanatory exception. An unsuccessful density calculation raises an error. Bubble failures return `converged=false`, a message, and NaN pressure/densities. Check `converged` before using bubble results. Fixed-density pressure evaluation permits zero density and may return a negative mathematical EOS pressure without claiming phase stability.

## Provenance and review

Scientific basis: Gross and Sadowski, Ind. Eng. Chem. Res. 2001, 40, 1244-1260, DOI 10.1021/ie0003887. Migration context: Daniel Cordier's supplied Titan Fortran implementation and Cordier et al. (2021), Vertical compositional variations of liquid hydrocarbons in Titan's alkanofers. The example retains the supplied N2/CH4 parameters.

The submission manifest is `submission.toml`; its entry file is `src/TitanPCSAFT.jl`. Reasoning-based self-review checked units, coefficient order, density and temperature derivatives, fugacity composition constraints, phase selection, entropy references, endpoint behavior, and rejection of trivial bubble solutions.

No compiler or runtime checks were performed in the frozen tool-free attempt. The included executable tests cover all 20 supplied public states, thermodynamic identities, pressure closure, independent derivative checks, component permutation, ideal limits, invalid inputs, and binary/pure-endpoint fugacity equality.