# TitanPCSAFT Julia migration

A self-contained Julia 1.9+ project using only Base and the Test standard library. It implements the supplied Daniel Cordier nonassociating PC-SAFT module, its additional caloric and solid correlations, and callable versions of the source demonstrations. Scientific equations and constants come exclusively from the frozen packet.

Load with `julia --project=.`, then `using TitanPCSAFT`. Discovery uses `submission.toml`; the entry file is `src/TitanPCSAFT.jl`. `capabilities.toml` inventories native routines, wrappers, units, domains, omissions and corrections.

Example:

    using TitanPCSAFT
    q = (species=["N2","CH4"], x=[0.2,0.8],
         phase="liquid", T_K=90.0, P_Pa=150000.0)
    s = pcsaft_PT(q)
    expansion = alphaV(q)
    caloric = cpcv_ssound(q)
    inverse = pcsaft_Prho(merge(q,(rho_kg_m3=s.rho,)))
    solid = cp_solid((species=["C6H6"],T_K=100.0))

Every manifest-listed implemented native capability accepts exactly one NamedTuple. Unused fields are ignored. Native output spellings are retained; for example `rho`, `muskT_k`, `ln_phi_k`, `hressRT`, `Cpsolid`, `Cp`, `Cv`, and `ssound`.

The explicit-parameter contract is independent of the two-row source database:

    m = [1.2414,1.0]
    sigma = [3.2992,3.7039]
    epsilon = [89.223,150.030]
    mass = [28.0134,16.0425]
    kij = [0.0 0.03; 0.03 0.0]
    st = evaluate_state(110.0,1e5,[0.2,0.8],
                        m,sigma,epsilon,mass,kij,"liquid")
    pr = evaluate_pressure(110.0,st.rho_mol_m3,[0.2,0.8],
                           m,sigma,epsilon,kij)
    bp = bubble_point(110.0,[0.2,0.8],m,sigma,epsilon,mass,kij)

Parameter interfaces accept any positive finite segment count, diameter, energy and molar mass, and symmetric finite interactions with zero diagonal. They support arbitrary component counts for homogeneous states and pressure; bubble points require two components. External units are K, Pa, mol/m3, kg/m3, J/mol and J/(mol K); sigma is explicitly in angstrom. Mass arguments use g/mol as required by the contract.

`phase="vapor"` selects the lowest mechanically stable density root, `"liquid"` the highest. `"stable"` selects the minimum homogeneous residual Gibbs energy among those roots at the specified composition. This is homogeneous root selection, not a multicomponent flash or a global phase-split stability calculation. A single root may satisfy either phase label.

Invalid dimensions, compositions, phase labels, nonfinite inputs and nonpositive T/P/density raise `ArgumentError`. Mole fractions must sum to one within 1e-10; rounding within that tolerance is normalized. The implementation rejects packing fractions at or above closest packing. Direct fixed-density pressure can return negative pressure, which is a legitimate homogeneous EOS evaluation; fugacity requires positive Z. Failed numerical searches return `converged=false` with NaN outputs, or a clear `NumericalFailure`. Check convergence before using results.

Bubble calculations solve both component fugacity equalities. Vapor fractions remain normalized and nonnegative. Liquid and vapor must have distinct densities; the trivial single-phase equality is rejected. Pressure is searched over a broad, parameter-scaled finite range. Near critical endpoints or when no valid bracket is found, the routine reports failure rather than claiming convergence. This implementation prioritizes explicit root checking over speed.

The residual entropy conventions require care. The supplied public table corresponds to fixed-density residual entropy:

    Sres_J_mol_K = -R*(a + T*da/dT)

For the residual entropy at the same pressure and temperature as an ideal gas, Gross & Sadowski A.48 gives:

    Sres_PT_J_mol_K = Sres_J_mol_K + R*log(Z)

Both are returned. `Hres_J_mol` uses A.46, and `Ares_J_mol=R*T*a`. `Gres_J_mol` uses A.50 and the pressure reference. The printed public “compressibility factor” values are Z-1; this project returns Z.

Constants are R=8.31446261815324 J/(mol K), source Navo=6.0221413e23 mol^-1, angstrom=1e-10 m, and kB=R/Navo. This deliberately replaces source R=8.3144621 and its independently rounded kB to satisfy the contract consistently. Source masses and molecular parameters remain unchanged.

Source-capability inventory:

- Database reading, missing-pair detection, unordered duplicate detection, property extraction, all universal constants, Lorentz-Berthelot combining rules and source `kij=a+b*1e-4*T`.
- Fixed rho/T and fixed eta/T pressure, hard-sphere, hard-chain and dispersion Helmholtz energies, chemical potentials and fugacity coefficients.
- P/T density inversion with vapor/liquid branches, P/rho temperature inversion, optional residual enthalpy.
- Volumetric thermal expansion, Cp, Cv, sound speed, active ideal-gas/empirical Cp0 correlations.
- All four experimental solid Cp tables: 49 butane, 39 benzene, 44 acetonitrile and 49 HCN points; linear interpolation, endpoint support and 4.184 J/cal conversion.
- General two-point-or-longer linear interpolation, optional derivatives, extrapolation flag, and explicit 2 by 2 solver.
- Both binary source density examples, binary inverse example, N2/CH4 bubble calculation, source composition-grid curve and text-output scripts.
- Separately retained Gross Table 2 parameter dataset, Table 4 PC-SAFT interactions, Appendix B alkane correlations, Cordier 2021 parameter/MD/enrichment tables and all public test inputs/references.

Intentionally unavailable or omitted:

- Association was explicitly unfinished, inactive and terminated with STOP in the source. No association equations are substituted. Database association metadata is preserved, and associating EOS inputs are rejected.
- The source ternary demo needs C2H6 and two interaction rows absent from the frozen source database. Its absence is reported. Explicit parameter interfaces support ternaries; the alternate Cordier paper values remain separate.
- Commented methane oscillator and Joback alternatives and commented ethane Joback code are inactive source alternatives, not additional active models.
- The papers describe regression, polymer liquid-liquid equilibria, alkanofers diffusion, Haase thermodiffusion, ice EOS, viscosity, conductivity, crust integration, clathrates and molecular dynamics. The packet does not contain their complete executable implementations or necessary physical datasets. They are documented context, not reconstructed solvers.
- The referenced notebook, experimental directories, figure assets, Dockerfile and original example-result directories were not supplied. No missing observations or plots are fabricated.
- FOUL terminal formatting, numeric field presentation, conditional helpers, global timers, compiler diagnostics and allocation-status wrappers are omitted. Their individual routines are recorded in the manifest. Julia exceptions and standard printing replace the scientific code's diagnostic STOP/output plumbing. The Fortran Makefile is replaced by Project.toml.

Independent corrections and deliberate preservation:

1. Composition derivatives are obtained by local forward differentiation of the actual Helmholtz expression at fixed molecular number density. They include the explicit `-(m_k-1)*log(g_kk)` hard-chain term already present in Cordier's code but missing in printed A.35. No normalization constraint is applied inside these derivatives.
2. Optional enthalpy differentiates reduced Helmholtz at fixed density. The source instead perturbed T along constant P and differentiated dimensional Helmholtz with an incorrect scaling.
3. P/rho inversion recomputes interactions at trial T and fixes the source Newton derivative normalization and use of uninitialized output T.
4. Caloric mixture conversion uses mole-weighted mass; `legacy_arithmetic_mass=true` restores the source arithmetic mass. Source empirical Cp0 values and signs are preserved even when unusual or negative. Invalid acoustic states are reported.
5. The database parser retains association columns and reference text rather than misreading those columns as a reference. `extract_species_prop` retains the source -99 sentinels.
6. Interpolation accepts the last endpoint and rejects duplicate grid coordinates. Solid ranges otherwise retain the exact source coverage, including temperatures above stated melting points.
7. Root searches are bounded and bracketed, use positive mechanical slope, and expose unsuccessful calculations. Repeated calls with different numbers of species have no persistent-array sizing dependency.
8. Dilute hard-sphere Helmholtz is algebraically rearranged using composition moments. This changes numerical conditioning, not the correlation.

`paper_parameters((species=["ethane"],))` returns paper parameters and their regression coverage; it does not modify the source database. In the CSV only, commas in the two dimethylbutane names are represented by semicolons; retrieve them as `"2;2-dimethylbutane"` and `"2;3-dimethylbutane"`. Table 4 retains the printed reversed nitrogen/ethylene temperature bounds without correction. Table 2 retains its printed 1-hexene mass. Protocol masses for propane and n-hexane remain distinct from paper-rounded masses.

`alkane_parameters((M_g_mol=1000.0,))` evaluates Appendix B with methane mass 16.043 g/mol. It is an n-alkane/polyethylene extrapolation, not a general unknown-compound estimator. No parameter or interaction table is used by the numerical kernel to recognize public cases.

Run examples with `julia --project=. examples/pcsaft_demo.jl` and `julia --project=. examples/binary_N2CH4_demo.jl 110 20`. Omitting the second argument restores the source 3000-grid setting and 2999 output rows. Bubble pressures in callable results are Pa; the two source-style text files use bar.

Run self-checks with `julia --project=. test/runtests.jl`, or `Pkg.test()`. Set `PCSAFT_TEST_BUBBLE=1` to include the slower VLE check. Tests cover pressure closure, Helmholtz density derivatives, enthalpy/entropy identities, component permutation, dilute behavior, solid endpoints, correlation values, validation and the 20 rounded public states.

Final frozen-delivery note: manifests are submission.toml and capabilities.toml; entry is src/TitanPCSAFT.jl. A reasoning-based review checked density/angstrom conversions, Table 1 indexing, chain derivative completeness, entropy reference conventions, root selection, inverse-temperature scaling, caloric mass conversion, all solid tables and data separation. Compilation and tests were not run; this delivery used no tools and received no evaluator feedback.

Scientific attribution: Daniel Cordier's supplied PC-SAFT-Titan implementation, Gross & Sadowski (2001), DOI 10.1021/ie0003887, and Cordier et al. (2021), arXiv:2107.06348. The original README requests citation of Cordier et al. (2021) or Cordier et al. (2017), DOI 10.1038/s41550-017-0102. FOUL by Philipp Emanuel Weidmann is identified as GPLv3 in the packet; its implementation is not copied into this Julia project. No broader source license was supplied.