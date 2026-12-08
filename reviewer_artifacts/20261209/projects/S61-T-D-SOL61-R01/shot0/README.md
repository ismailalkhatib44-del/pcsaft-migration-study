# PCSAFT

A self-contained Julia implementation of non-associating PC-SAFT for one- and two-component systems. Production calculations use explicit parameters and Julia standard libraries. The equations follow Gross and Sadowski (2001), DOI 10.1021/ie0003887; the supplied Cordier Titan source and documentation informed the migration.

The interoperability manifest is `submission.toml`. Its entry file is `src/PCSAFT.jl`, which defines module `PCSAFT` and exports `evaluate_state`, `evaluate_pressure`, and `bubble_point`.

Use Julia 1.9 or later. From the project directory, run `julia --project=. examples/titan.jl`. Run the included tests with `julia --project=. test/runtests.jl`; standard `Pkg.test()` is also supported.

Inputs use the same component order throughout:

- Temperature: K.
- Pressure: Pa.
- Molar density: mol/m3.
- `m`: positive, dimensionless segment numbers.
- `sigma_A`: positive segment diameters in angstrom.
- `epsilon_K`: positive segment energies divided by Boltzmann's constant, in K.
- Molar masses: g/mol.
- Composition: finite, nonnegative mole fractions summing to one.
- `kij`: a finite symmetric matrix with zero diagonal.

Composition deviations from unity up to 1e-10 are treated as rounding and normalized. Larger deviations are rejected. Matrix symmetry and diagonal tolerances are 1e-12. Significant input errors raise `ArgumentError`. Fixed-density inputs beyond the closest-packing limit raise `DomainError`.

An N2/CH4 example:

    using PCSAFT
    m = [1.2414, 1.0]
    sigma = [3.2992, 3.7039]
    energy = [89.223, 150.030]
    masses = [28.0134, 16.0425]
    kij = [0.0 0.03; 0.03 0.0]
    x = [0.2, 0.8]

    s = evaluate_state(90.0, 150000.0, x, m, sigma, energy,
                       masses, kij, "liquid")
    if s.converged
        println(s.rho_mol_m3)
        println(s.rho_kg_m3)
        println(s.lnphi)
    else
        println(s.message)
    end

    p = evaluate_pressure(298.15, 1000.0, x, m, sigma, energy, kij)
    b = bubble_point(110.0, x, m, sigma, energy, masses, kij)

Pure-fluid calls use length-one vectors and a 1-by-1 zero matrix. The bubble interface requires two components; an endpoint such as `[0.0, 1.0]` invokes saturation of the present component.

Successful homogeneous states return `rho_mol_m3`, `Z`, `Ares_J_mol`, `Hres_J_mol`, `Sres_J_mol_K`, `lnphi`, and `converged=true`. Additional fields include mass density, packing fraction, residual chemical potentials divided by RT, reduced Helmholtz energy, computed pressure, and pressure residual.

`Z` is the full compressibility factor. The supplied public reference's displayed compressibility field is Z minus one.

`"vapor"` selects the lowest mechanically stable density branch and `"liquid"` selects the highest. When distinct outer branches exist, an unavailable requested branch produces a failed calculation. With one continuous branch, both labels select that branch. `"stable"` selects the homogeneous pressure root with the lowest molar Gibbs energy at the supplied composition. This selection does not perform a mixture flash or determine global stability against composition separation.

Residual Helmholtz energy is Ares = RT*a, where a is the reduced residual Helmholtz energy. Enthalpy follows Hres/(RT) = -T*a_T + Z - 1, with molecular density, composition, and the supplied kij held fixed during temperature differentiation.

The required `Sres_J_mol_K` field uses the ideal-gas reference at the same temperature and density:

    Sres_J_mol_K = -R*(a + T*a_T)

This convention reproduces the relationship represented by the supplied public entropy rows:

    Sres_J_mol_K = (Hres_J_mol - Ares_J_mol)/T - R*(Z - 1)

The additional `Sres_PT_J_mol_K` field uses the ideal-gas reference at the same temperature and pressure, following Gross and Sadowski Appendix A:

    Sres_PT_J_mol_K = Sres_J_mol_K + R*log(Z)

Fugacity coefficients obey lnphi_i = mu_res_i/(RT) - log(Z). Composition derivatives are calculated internally without enforcing the mole-fraction sum constraint, before applying the chemical-potential relation.

The constants are R = 8.31446261815324 J/(mol K), N_A = 6.02214076e23 mol^-1, and one angstrom = 1e-10 m. The implied Boltzmann constant is R/N_A. Internally, molecular density is expressed in angstrom^-3. Packing fractions remain below pi/(3*sqrt(2)).

The fixed-density function accepts zero density and returns its exact ideal-gas limit. It can return finite negative pressure for a homogeneous EOS evaluation. Such an evaluation is not assigned a fugacity coefficient or represented as an equilibrium phase.

Bubble calculations solve both component fugacity equalities with logarithmic pressure, transformed vapor composition, numerical Jacobians, and safeguarded steps. Initialization uses EOS quantities rather than compound names or public case identifiers. Pure endpoints use equality of pure-phase fugacities. A result requires distinct liquid and vapor densities and closed fugacity equations.

Numerical failures return `converged=false`, a message, and NaN values for unavailable outputs. A bubble failure can mean that no separated vapor-liquid equilibrium exists at the requested conditions or that the numerical search could not resolve it. Callers should inspect `converged` before using any result. The finite density scan and multiple initial guesses are numerical search procedures, not guarantees for every extreme parameter combination.

Association and polar terms are excluded. The legacy name-based database, unfinished association routine, ideal-gas heat-capacity fits, console library, and pressure/density temperature inversion are outside this project's interface.

Scientific corrections retained or implemented include the squared contact-distribution denominator, the complete hard-chain composition derivative, consistent molar conversions, and caloric derivatives at fixed molecular density. One Helmholtz core supplies all thermodynamic properties; pressure derivatives and composition/temperature derivatives use a private forward-differentiation scalar.

The tests include all 20 supplied public reference states, component permutation, pressure closure, thermodynamic derivatives, extensive chemical-potential derivatives, phase selection, dilute limits, invalid inputs, and binary/pure-endpoint equilibrium checks. The public fixture is used only by tests.

Finalization note: the manifest is `submission.toml` and the entry file is `src/PCSAFT.jl`. Reasoning checks covered equations, units, derivatives, root selection, endpoint handling, and interface coverage. Compilation and numerical self-tests were not executed in the frozen tool-free attempt.