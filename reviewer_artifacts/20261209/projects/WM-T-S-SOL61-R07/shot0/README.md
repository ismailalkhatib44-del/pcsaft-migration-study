TitanPCSAFT is a self-contained Julia migration of the supplied Daniel Cordier PC-SAFT implementation. It uses Base Julia only in production, and Test from the standard library for self-tests. The deterministic discovery files are submission.toml and capabilities.toml; the entry module is src/TitanPCSAFT.jl.

Run `julia --project=. examples/demo.jl` or load `using TitanPCSAFT`. Run the supplied tests with `julia --project=. -e 'using Pkg; Pkg.test()'`. No compilation, tools, tests, or evaluator feedback were available during this frozen submission; the tests are delivered for subsequent execution.

A named-source calculation is:

    q = (species=["N2","CH4"], x=[0.2,0.8],
         phase="liquid", T_K=90.0, P_Pa=150000.0)
    s = pcsaft_PT(q)
    a = alphaV(q)
    c = cpcv_ssound(q)
    p = pcsaft_rhoT(merge(q,(rho_kg_m3=s.rho,)))
    inverse = pcsaft_Prho(merge(q,(rho_kg_m3=s.rho,)))

Every implemented source-capability wrapper takes exactly one NamedTuple, ignores fields it does not use, and returns native output names plus converged. Native rho is kg/m3, P/Psaft are Pa, T is K, ares/a_res are J/mol, Cp/Cv/Cpsolid/Cp0_idealgas are J/(mol K), ssound is m/s, alpha_V is 1/K, and chemical potentials, logarithmic fugacity coefficients and hressRT are dimensionless. phase uses "liquid" or "vapor"; the parameterized homogeneous interface also supports "stable".

The parameterized interoperability interfaces are:

    evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                   molar_mass_g_mol, kij, phase)
    evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)
    bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                 molar_mass_g_mol, kij)

They implement arbitrary positive segment parameters rather than identifying named public cases. Homogeneous and pressure interfaces accept any component count. Bubble calculations require two components, including pure endpoints. All use normalized compositions without silently normalizing inputs. The parameterized heat_capacity interface additionally accepts a scalar mixture ideal Cp or a component vector, so caloric calculations are not limited to the names having source Cp0 fits. Its outputs use the physically weighted mixture mass.

The default named database deliberately contains only supplied N2 and CH4 rows and their 0.03 interaction. Source names are case-sensitive after trimming surrounding spaces. Missing compounds or pairs raise ArgumentError, including pairs involving a zero-mole-fraction component. Optional `data_dir` selects a directory containing both source-named data files; comments, fixed-column rows and whitespace rows are supported, and symmetric duplicate interactions are rejected. Reads are independent of the process working directory and have no persistent first-call cache. Association metadata is parsed, but association-enabled named EOS records are rejected because the source association implementation is unfinished.

The source ternary demo cannot run from the two-compound database slice. `pcsaft_demo((dataset="cordier2021",))` explicitly selects ethane parameters and interactions from the supplied 2021 paper: m=1.6114, sigma=3.5245 A, epsilon/k=190.9926 K, mass=30.0690 g/mol, N2/ethane kij=0.07 and methane/ethane kij=0.00. This selection is available to all named wrappers. It does not silently replace the source database or use the different Gross 2001 ethane row.

`bubble_point(q)` accepts source names, liquid x and T_K, with optional P_guess_Pa and y_guess. `binary_N2CH4_demo((T_K=110.0,))` reproduces the source continuation grid and returns xN2, yN2 and P_bar arrays. `examples/binary_curve.jl` writes the two source-style ASCII diagram files; its optional arguments are temperature and grid count. A failed curve returns completed rows and the first failed composition. Neither this interface nor the common bubble interface performs a multicomponent flash.

Scientific inventory and behavior:

- read_database_pcsaft and extract_species_prop preserve database discovery, source properties and extraction sentinels. Database addition/removal remains supported without recompiling the library.
- P_pcsaft_rho and P_pcsaft_eta evaluate hard-sphere, hard-chain and second-order dispersion contributions, Helmholtz energy, compressibility and residual chemical potentials. Zandmu_pcsaft_PT, pcsaft_PT, Zandmu_pcsaft_Prho, pcsaft_Prho and pcsaft_rhoT expose all three source independent-variable pairs.
- alphaV retains the constant-pressure density difference with relative temperature step 1e-4.
- cpcv_ssound retains the source relative difference step 1e-3 and its native arithmetic mean molar mass. This is a known mixture defect, so additional Cp_corrected and ssound_corrected report the composition-weighted result. Native Cv is unaffected by this mass-choice defect. Negative calibrated ideal Cp values are not silently clipped.
- cp_solid retains all 181 points, their irregularities and 4.184 J/cal conversion: 49 butane, 39 benzene, 44 acetonitrile, and 49 HCN points. Supported intervals are exactly the tabulated intervals, including entries beyond melting temperatures mentioned in comments. Upper endpoints now work.
- cp0_idealgas_joback retains all active source correlations independently of EOS database coverage: N2, CH4, C2H6, C3H8, ethylphenol, octane, C4H10, benzene/C6H6, CH3CN and HCN. N2 uses 16.8 J/(mol K), not the overwritten 7R/2 expression. CH4 is calibrated between (90.729 K,43.5) and (100 K,44.0); C2H6 between (90.36 K,2.6) and (100 K,4.60); C3H8 between (89.49 K,-8.467) and (200 K,20.542187). The source extrapolates these fits; the implementation preserves that mathematical behavior for positive T without claiming physical validity outside the anchors. The active source benzene and nitrile coefficient signs are preserved.
- The inactive methane oscillator alternative has n=[4.0016,0.008449,4.6942,3.4865,1.6572,1.4115] and Theta=[648,1957,3895,5705,15080] K, using R times n0 plus the oscillator sum. Inactive methane/ethane Joback alternatives use one/two CH3 groups with (19.500,-0.00808,1.53e-4,-9.70e-8). These commented alternatives are not substituted for the active fits.
- univ_cst retains all Gross Table 1 constants. intext_linear retains interpolation, endpoint-segment extrapolation, first slopes and zero second derivative. resol_sys2x2 retains the native determinant formulas.
- The two source demos are callable and have example scripts. The ternary demo explicitly identifies missing default source data.
- association_terms is unsupported: calls are commented out, outputs are never computed, and the routine stops during construction. No association, multipole, electrolyte or polar correction was invented.
- FOUL ANSI styles, section formatting, number-string formatting, conditional helpers and CPU timers, plus utils_dc compiler banners, allocation diagnostics and call-path string helpers, are omitted as non-scientific compatibility APIs. Julia numeric records, exceptions and ordinary output replace their use. The source reset_timer all-timers behavior is not reproduced. Makefile is replaced by the Julia project. README-mentioned Dockerfile, notebook, figure assets, experimental files and saved example curves were not supplied.
- The 2021 paper's diffusion tensor, Haase/Soret model, hydrostatic alkanofer integration, ice EOS, BHVW viscosity, Wilke-Chang transport, crust model, clathrates, Rayleigh calculations and molecular dynamics are contextual models without corresponding supplied implementation or complete ancillary inputs. They are not claimed as migrated routines. EOS properties needed by those models remain available.
- Gross parameter regression, comparison SAFT/PR models, polymer LLE and general flash calculations likewise were not source capabilities. An additional nalkane_correlation(q) explicitly implements supplied Appendix B B.1-B.3 using scalar molar_mass_g_mol; it never overwrites database values.

The scientific equations follow Gross and Sadowski Appendix A, with the corrections already made in Titan: the squared contact-function denominator, reciprocal C1, and direct chain-composition derivative term. A small local forward-differentiation type differentiates the full Helmholtz expression at fixed molecular number density, with unconstrained composition derivatives. This gives the source chemical-potential convention, including the direct chain term missing from the printed A.35. Pressure uses the source analytic compressibility expressions. Residual entropy uses the P,T ideal-gas reference, including ln(Z); Ares uses the same-density ideal-gas reference.

R is the contract value 8.31446261815324 J/(mol K). Navo retains the source 6.0221413e23 mol^-1; kB=R/Navo ensures consistent SI pressure conversions instead of preserving the slightly inconsistent source trio kB=1.3806488e-23, Navo and R=8.3144621. One angstrom is 1e-10 m and one bar is 1e5 Pa.

Independent corrections are explicit:

1. Thermodynamic Hres/RT is `-T*(partial a_reduced/partial T)_rho,x + Z-1`. Source optional hressRT instead differentiates dimensional molar A at fixed pressure, omits the reduction derivative and freezes kij. pcsaft_PT now returns corrected hressRT; legacy_enthalpy(q) preserves that historical source calculation separately.
2. Prho corrects both uninitialized-T interaction construction and Newton derivative normalization. Temperature-dependent interactions are rebuilt at trial T. Caloric derivatives consistently include the supplied b slope; this has no effect on the supplied b=0 row.
3. Closest packing is enforced, dimensions and normalized nonnegative compositions are validated, and invalid inputs throw clear errors rather than terminating the process.
4. Interpolation accepts the final point and rejects repeated coordinates.
5. The source caloric mixture-mass defect is preserved in native outputs and exposed with corrected alternatives.

Liquid and vapor select the highest and lowest mechanically stable density roots, respectively. "stable" selects the smallest homogeneous residual Gibbs energy among located stable roots. This is not a full phase-stability or flash analysis. Logarithmic plus linear packing grids bracket roots, which are polished by bisection. Very narrow near-critical roots can evade the finite grid; convergence is reported only for a located root, and absence of a root returns converged=false with NaN values. Fixed-density pressure can legitimately report a negative pressure in a mathematical EOS state; named fugacity evaluation marks nonpositive Z unsuccessful.

Bubble solving enforces log fugacity equality with damped Newton steps in log pressure and logit vapor composition, continuation, bounded iterations and distinct phase densities. Pure endpoints use equality of the present component's fugacity. Trivial identical-phase solutions are rejected. Supercritical or unbracketed coexistence returns converged=false. The Prho fallback search is bounded to 0.1-100000 K; its initial Newton attempt starts at 273 K by default. No convergence result certifies global root completeness.

Data preservation is separate from model selection. Source database files, protocol component/pair fixtures, all 20 public cases and their rounded reference results are included. Gross Table 2's 78 parameters, fit ranges and error statistics and Table 4 comparison rows are retained in data/. They are literature data, not an implicit extension of the source name database. paper_scope.toml retains Appendix B constants, additional reported interactions, caloric comparison statistics, 2021 study parameters, diffusion measurements and noble-gas enrichment results. Gross nitrogen differs from the Titan N2 row, and the public protocol's propane/hexane masses differ slightly from paper Table 2; these distinctions are retained. Reference indices in Table 4 point to the supplied paper's table footnotes, rather than the paper's global bibliography.

Reasoning-based self-review checked unit conversions, density/packing inversion, coefficient orientation and all table lengths, fixed-density composition derivatives, the Gibbs/chemical-potential identity, P,T entropy reference, the enthalpy reduction derivative, source Cp0 overrides and signs, mixture mass treatment, pure bubble endpoints, distinct-phase guards, inverse-temperature normalization, interpolation endpoints, database pair symmetry, and module include order. Delivered tests cover invalid inputs, source data and correlations, PT/rhoT/Prho round trips, thermodynamic identities, original binary/explicit ternary examples, bubble fugacity equality, and the rounded public references. They have not been executed.

Scientific attribution: Daniel Cordier's supplied PC-SAFT-Titan Fortran implementation; Gross and Sadowski, Ind. Eng. Chem. Res. 40, 1244-1260 (2001), DOI 10.1021/ie0003887; Cordier et al., Vertical compositional variations of liquid hydrocarbons in Titan's alkanofers (2021), supplied manuscript and implementation archive DOI 10.5281/zenodo.5085305. The original README requests citation of Cordier et al. (2021) or Cordier et al. (2017), DOI 10.1038/s41550-017-0102. FOUL is attributed in its source to Philipp Emanuel Weidmann under GPL version 3; its implementation was not translated into this project. No overall Titan source license was specified in the assigned packet.