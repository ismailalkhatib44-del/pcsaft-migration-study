# TitanPCSAFT

Self-contained Julia migration of the supplied Daniel Cordier PC-SAFT Titan source, using only Julia Base in the implementation and the Test standard library for tests. Julia 1.9 or newer is required.

`submission.toml` identifies `src/TitanPCSAFT.jl`, module `TitanPCSAFT`, and the three parameterized interoperability functions. `capabilities.toml` discovers the additional source interfaces. Each discovered callable accepts exactly one NamedTuple; irrelevant fields are ignored.

Load with `using TitanPCSAFT` under `julia --project=.` or include `src/TitanPCSAFT.jl` and use `.TitanPCSAFT`. Run examples with `julia --project=. examples/demo.jl`. Run tests with `julia --project=. test/runtests.jl`.

For example:

    using TitanPCSAFT
    q = (species=["N2","CH4"], x=[0.2,0.8], phase="liquid",
         T_K=90.0, P_Pa=150000.0)
    s = pcsaft_PT(q)
    s.converged || error(s.message)
    r = pcsaft_rhoT(merge(q, (rho_kg_m3=s.rho,)))
    expansion = alphaV(q)
    heat = cpcv_ssound(q)

The parameterized contract, independent of any database, is:

    s = evaluate_state(110.0, 150000.0, [0.2,0.8],
        [1.2414,1.0], [3.2992,3.7039], [89.223,150.03],
        [28.0134,16.0425], [0.0 0.03; 0.03 0.0], "liquid")

    p = evaluate_pressure(110.0, s.rho_mol_m3, [0.2,0.8],
        [1.2414,1.0], [3.2992,3.7039], [89.223,150.03],
        [0.0 0.03; 0.03 0.0])

    b = bubble_point(110.0, [0.2,0.8], [1.2414,1.0],
        [3.2992,3.7039], [89.223,150.03], [28.0134,16.0425],
        [0.0 0.03; 0.03 0.0])

The EOS core supports arbitrary numbers of nonassociating components and positive explicit segment parameters. Bubble calculations require exactly two components. External temperatures are K, pressures Pa, densities mol/m3 or explicitly named kg/m3, energy J/mol, heat capacity and entropy J/(mol K). Explicit molar masses are g/mol; native database masses are kg/mol. Segment diameters are angstrom and energy parameters epsilon/k are K.

The constants are R=8.31446261815324 J/(mol K), NA=6.02214076e23 1/mol, kB=R/NA, one angstrom=1e-10 m, and one bar=1e5 Pa. This intentionally replaces the slightly inconsistent historical R, kB and NA values in the source.

## Equations and entropy reference

The implementation preserves the nonassociating hard-chain and dispersion model, all 42 universal constants, Lorentz-Berthelot combining rules, and the source's correction to the missing explicit chain-composition term in printed equation A.35. It uses the squared denominator of Appendix A.7 and the reciprocal C1, consistent with the supplied source.

Pressure is evaluated analytically using A.24–A.31. Composition derivatives of reduced residual Helmholtz energy use complex perturbations at fixed molar density, without enforcing a sum constraint on the perturbed fractions. Temperature derivatives also use complex perturbations at fixed density. This computes the derivatives of the actual implemented Helmholtz expression and avoids subtractive finite-difference errors. The hard-sphere Helmholtz expression is algebraically rearranged using moment ratios and log1p for accuracy at low density.

With a=Ares/(RT), aT=(partial a/partial T) at fixed density:

- Hres/(RT) = -T*aT + Z - 1.
- Sres_J_mol_K = R*(-a-T*aT), relative to an ideal gas at the same T and density.
- Sres_PT_J_mol_K = Sres_J_mol_K + R*log(Z), relative to an ideal gas at the same T and pressure.
- Gres_J_mol = RT*(a+Z-1-log(Z)).
- lnphi_i = mu_res_kT_i - log(Z).

The supplied public entropy rows are consistent with the same-density reference, not the same-pressure entropy in Gross and Sadowski A.48. Both are returned explicitly. Thus Hres=Ares+T*Sres_J_mol_K+RT*(Z-1), while Gres=Hres-T*Sres_PT_J_mol_K. The field Z is the actual compressibility factor; the public display column labelled compressibility is Z-1.

## Solvers and failure behavior

Invalid dimensions, nonfinite data, nonpositive T/P/density, negative fractions, fractions not summing to one within 1e-10, nonpositive component parameters, and invalid kij matrices raise ArgumentError or DomainError. Fractions are not silently normalized. Zero component fractions are permitted. Roundoff-level kij asymmetry is symmetrized after validation. Unknown species and missing binary interactions are errors.

Density inversion locates spinodals on a combined logarithmic/linear packing-fraction mesh, then brackets pressure roots on monotone intervals. Vapor selects the smallest mechanically stable density, liquid the largest. When there is one root, both select it. Stable selects the lowest homogeneous Gibbs energy at the supplied composition. This is not a global mixture phase-stability or flash calculation.

The domain is 0<eta<pi/(3sqrt(2)). A finite mesh cannot guarantee identification of arbitrarily close critical-point roots. Failed bracketing or iteration returns converged=false rather than a fabricated state. P-rho inversion searches 0.1–100000 K and selects the root nearest the optional T_guess_K=273 in logarithmic temperature. These numerical bounds do not establish a physical validity range for any parameter fit.

The fixed-density pressure interface can return negative P or Z: this is a valid algebraic EOS evaluation, not an assertion of a stable fluid. Fugacity-bearing interfaces return converged=false when Z is nonpositive.

Bubble pressure is bracketed in log pressure; normalized vapor composition is iterated through component fugacities. The method uses only the EOS, with no vapor-pressure correlation. It rejects collapsed liquid/vapor solutions. Near critical or difficult phase envelopes it may report failure; it does not substitute a single-phase result. Pure-composition endpoints are allowed when distinct saturation roots can be found. Search range is a finite numerical range based on the EOS packing-density scale.

Native alphaV uses the original relative temperature step 1e-4. Native cpcv_ssound uses the original 1e-3 finite differences. These derivatives become sensitive near spinodals or branch changes.

## Source-capability inventory

All supplied files were considered: mod_pcsaft.f08, both demo programs, utils_dc.f08, foul.f90, Makefile, both database slices, source README, both supplied papers, protocol component/binary/test tables, the public expected table, and the submission contract.

The scientific source routines are covered as follows:

- P_pcsaft_rho and P_pcsaft_eta: pressure, compressibility, residual Helmholtz energy and residual chemical potentials.
- Zandmu_pcsaft_PT and pcsaft_PT: liquid/vapor density inversion and fugacity coefficients.
- Zandmu_pcsaft_Prho and pcsaft_Prho: temperature inversion at specified pressure and mass density.
- pcsaft_rhoT: homogeneous state at specified mass density and temperature.
- pcsaft_PT optional hressRT: corrected thermodynamic enthalpy; original expression also available separately through source_enthalpy.
- alphaV: thermal expansion at fixed pressure.
- cpcv_ssound: Cp, Cv, compressibility, thermal expansion and sound speed, retaining the source Cp0 models.
- cp0_idealgas_joback: every active source branch, independent of availability of an EOS database row.
- cp_solid: all four tables and all 181 temperature/Cp pairs, including discontinuities and data beyond nominal melting temperatures.
- read_database_pcsaft, extract_species_prop and interaction construction: species properties, provenance, association metadata, and kij=a+b*1e-4*T.
- univ_cst: all universal coefficient values.
- intext_linear: interpolation, linear extrapolation, first derivative and zero second derivative.
- binary_N2CH4_demo::resol_sys2x2: two-equation linear solver.
- binary_N2CH4_demo: fugacity equilibrium and composition continuation; native rows and example ASCII output.
- pcsaft_demo: binary liquid/vapor examples and inverse-state checks; explicit optional paper data enable its ternary example.
- association_terms: unsupported, as expressly unfinished in the source.

The new callable alkane_parameters preserves Gross and Sadowski Appendix B's three n-alkane parameter correlations. Paper Table 2 parameters and fit temperature ranges are retained in data/gross2001_table2.csv; PC-SAFT binary fits are retained separately in data/gross2001_binary_pcsaft.csv. These reference tables are not automatically installed as source database entries. Table 2's printed 1-hexene mass is retained without correction. Fitted values for SAFT and Peng-Robinson, error statistics, and graphical measurements are not computational input data for this implementation and are not reproduced as alternate models.

The source's general utilities are inventoried in capabilities.toml. FOUL ANSI formatting, fixed-width number strings, iif overloads, timing and section formatting are omitted. Julia control flow, strings, exceptions, automatic memory management and ordinary example output replace their uses. The Fortran compiler-information routine, allocation-status handler and call-path concatenation API are not emulated. The old Makefile is replaced by Project.toml.

Referenced notebooks, Dockerfile, plotting images, experimental directories, and precomputed binary-diagram files were not supplied. They are not reconstructed. The numeric binary-output workflow is recreated in examples/binary.jl.

The Cordier paper provides scientific context for the migrated EOS, enthalpy, expansion and binary equilibrium. Its alkanofer diffusion integration, Haase coefficients, water-ice/crust model, transport correlations, clathration and molecular dynamics are not routines present in the supplied source. Essential additional models and datasets are absent. This project does not claim to reproduce those studies. Likewise the Gross paper's parameter regression, alternate SAFT/PR comparisons and polymer liquid-liquid flash calculations are outside the supplied implementation.

## Data provenance and scope

The default source database contains only N2 and CH4 and their single kij=0.03 pair. No missing pair is assigned zero. File rows are whitespace-normalized, retaining all supplied numeric values and references.

Named wrappers accept parameter_set="titan2021" only when explicitly requested. This uses the supplied Cordier Table 1 ethane parameters m=1.6114, sigma=3.5245, epsilon/k=190.9926, its stated mass 30.0690 g/mol, and the paper's N2-ethane/CH4-ethane interactions 0.07/0.00. It is separate from Gross Table 2's ethane values.

parameter_set="protocol" explicitly selects the four supplied public-test components and the three supplied binary conventions. Names propane and n-hexane are protocol names; the source Cp0 routine's propane name is C3H8. No implicit alias or caloric fit is supplied for n-hexane.

Optional compound_file and interaction_file paths select user databases in the documented whitespace schema, preserving the source ability to add parameterized species. Names are single whitespace-free tokens. Every association field must be present; currently nonzero association flags are rejected by EOS wrappers. Database reading itself preserves their metadata.

The solid tables retain the source's cal/(mol K) data with exactly 4.184 J/cal. Closed table bounds are enforced. No interpolation across unprovided temperatures beyond those bounds is allowed by cp_solid.

Source Cp0 behavior is deliberately retained:

- N2 is the sound-speed-tuned constant 16.8 J/(mol K), not 7R/2.
- CH4 is the line through (90.729 K,43.5) and (100 K,44).
- C2H6 is the line through (90.36 K,2.6) and (100 K,4.6).
- C3H8 is the line through (89.49 K,-8.46700) and (200 K,20.542187).
- The other listed species use the exact active Joback-style group coefficients and signs, including the source's differing aromatic signs between benzene and ethylphenol.

As in the source, these Cp0 expressions extrapolate for positive T; no additional accuracy range is claimed. Negative results are not clipped. cpcv_ssound reports nonphysical Cv/Cp/sound-speed results as unsuccessful.

## Intentional changes and independently identified corrections

1. The common contract's R and exact NA replace historical constants.
2. The native pressure/density algorithms are bracketed, bounded and return explicit status.
3. P-rho inversion corrects the uninitialized-temperature kij construction and incorrectly scaled Newton derivative.
4. Corrected hressRT uses a reduced-Helmholtz derivative at fixed density. The source used dimensional Ares at fixed P; source_enthalpy preserves that expression for reproducibility.
5. Native cpcv_ssound preserves the arithmetic mean molecular mass by default. This is independently identified as inconsistent for unequal compositions. Setting correct_mixture_mass=true uses the mole-weighted mass explicitly.
6. Interpolation accepts the final table endpoint and rejects repeated abscissas. The source accidentally stopped at its final endpoint.
7. Database parsing reads real association metadata and references instead of leaving fields uninitialized or swallowing association columns into reference text.
8. Mathematical input checks replace warnings that allowed invalid compositions to continue.
9. Temperature-dependent kij derivatives are included in corrected named caloric properties. The explicit common contract treats its supplied kij as fixed.
10. Global Fortran SAVE caches, fixed output filenames and console side effects are removed from the scientific API. Unused re_initialize input is harmless because each call reads its selected data.

## Review and validation status

This artifact was prepared without tools, compilation or evaluator feedback. No tests are claimed to have run.

Reasoning-based self-review checked density and mass-unit conversions, C1's reciprocal and C2's sign, the powers in the hard-sphere pressure term, the explicit chain derivative, fixed-density temperature and composition derivatives, the ideal-gas limit, entropy-reference conversion, Gibbs/fugacity consistency, inverse-temperature residuals, binary fugacity equations, table endpoints, and separation of source versus paper/protocol data.

The test suite contains correlation values, invalid-input checks, interpolation endpoint checks, a 2x2 solve, EOS round trips, thermodynamic identities and all 20 supplied rounded public rows. Set TITAN_TEST_BUBBLE=1 to enable the additional binary fugacity-equilibrium test. Public rows are used only in tests; the EOS never reads case identifiers or reference outputs.

Final delivery entry: submission.toml -> src/TitanPCSAFT.jl, module TitanPCSAFT. Additional callable inventory: capabilities.toml.

Attribution: source implementation by Daniel Cordier, 2013–2021; model by Gross and Sadowski, Industrial & Engineering Chemistry Research 40 (2001), 1244–1260, DOI 10.1021/ie0003887. The supplied README requests citation of Cordier et al. (2021), Vertical compositional variations of liquid hydrocarbons in Titan's alkanofers, or Cordier et al. (2017), DOI 10.1038/s41550-017-0102. FOUL's supplied attribution is Philipp Emanuel Weidmann, copyright 2010–2011, GPL version 3; its implementation is not included in this Julia project.