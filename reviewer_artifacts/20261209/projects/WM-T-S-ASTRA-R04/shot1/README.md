TitanPCSAFT is a self-contained Julia migration of Daniel Cordier's supplied PC-SAFT implementation. It uses only Julia standard libraries. The default named-species database contains exactly N2 and CH4; arbitrary numerical component parameters are accepted by the common interfaces.

The discovery manifest is `submission.toml`, the module entry is `src/TitanPCSAFT.jl`, and the source-capability manifest is `capabilities.toml`. Load with `using TitanPCSAFT` under `julia --project=.` or include the module entry directly. Capability files included by the entry must not be loaded separately.

Usage:

    using TitanPCSAFT
    q = (species=["N2","CH4"], x=[0.2,0.8],
         phase="liquid", T_K=90.0, P_Pa=150000.0)
    s = pcsaft_PT(q)
    s.converged || error(s.status)
    s.rho, s.ln_phi_k, s.hressRT

    m = [1.2414,1.0]
    sigma = [3.2992,3.7039]
    epsilon = [89.223,150.03]
    mass = [28.0134,16.0425]
    kij = [0.0 0.03; 0.03 0.0]
    a = evaluate_state(298.15,8e6,[0.5,0.5],m,sigma,epsilon,mass,kij,"stable")
    p = evaluate_pressure(298.15,a.rho_mol_m3,[0.5,0.5],m,sigma,epsilon,kij)
    b = bubble_point(110.0,[0.2,0.8],m,sigma,epsilon,mass,kij)

Common-interface temperatures are K, pressures Pa, densities mol/m3, molar masses g/mol, segment diameters angstrom, and energies epsilon/k in K. Outputs Ares and Hres are J/mol; entropy outputs are J/(mol K). Named source wrappers retain mass density in kg/m3 and native source output spellings. Every wrapper accepts exactly one NamedTuple and ignores unused fields.

The bounded repair corrects the entropy reference convention. The disclosed discrepancies match the R*ln(Z) difference between the two residual entropies distinguished by Gross and Sadowski A.47. The supplied public entropy values use an ideal gas at the same temperature and density. Accordingly, `Sres_J_mol_K` now returns that quantity. The previous same-temperature-and-pressure entropy remains available as `Sres_TP_J_mol_K`. The EOS, derivatives, other properties, solvers, parameters and correlations are unchanged.

Writing a = Ares/(RT), with a_T evaluated at fixed molar density and composition:

    Hres/(RT) = -T*a_T + Z - 1
    Sres_J_mol_K/R = -T*a_T - a
    Sres_TP_J_mol_K/R = -T*a_T - a + ln(Z)

Thus `Sres_J_mol_K = -(partial Ares/partial T)_(rho,x)`, while `Sres_TP_J_mol_K` follows A.48. The corresponding identities are:

    Hres - T*Sres_J_mol_K = Ares + RT*(Z-1)
    Hres - T*Sres_TP_J_mol_K = Ares + RT*(Z-1-ln(Z))

This convention change applies to all parameterized states without reference-row lookup or fitted corrections.

The common interfaces support any positive finite component parameters and any finite symmetric zero-diagonal kij, without identifying benchmark cases. Homogeneous calculations also accept more than two components. Bubble calculations require two components. All compositions must be nonnegative and sum to one within 1e-10; only roundoff within that tolerance is normalized. Invalid inputs raise ArgumentError or DomainError. Numerical failures return `converged=false` and a status. A failed result is not a valid thermodynamic state.

The EOS is nonassociating hard-chain plus dispersion PC-SAFT. R=8.31446261815324 J/(mol K), NA=6.02214076e23 /mol, kB=R/NA and one angstrom=1e-10 m. These intentionally replace the slightly different historical constants. Table 1 coefficients are transcribed exactly. The squared denominator in g_hs, reciprocal C1, negative C2, and the explicit derivative of the chain-composition prefactor follow the corrected source implementation.

Pressure is analytical. Chemical potential and temperature derivatives use a small local forward-differentiation type. Composition derivatives hold total molecular number density fixed and do not normalize the internal perturbed composition. This preserves the additional chain derivative already present in Cordier's source but absent from printed A.35. Named-database calculations include the derivative of kij=a+b*1e-4*T when b is nonzero. Common-interface kij is temperature independent.

The source's optional enthalpy differentiates dimensional Helmholtz energy along an isobar. That is not A.46. `pcsaft_PT` corrects it; `legacy_enthalpy(q)` separately reproduces the original expression and its frozen-kij finite difference. No empirical caloric correlations have been replaced.

Density branches are split at resolved spinodals. Vapor selects the lowest mechanically stable root; liquid selects the highest. If there is one root, both select it. Stable chooses the minimum molar Gibbs energy among homogeneous roots at the supplied composition; this is not a global mixture flash or tangent-plane stability test. Roots are bounded by eta < pi/(3 sqrt(2)). A finite spinodal scan can miss exceptionally narrow or pathological branches near criticality. Failure to resolve a branch is reported; no guarantee of convergence for every mathematically possible parameter set is made.

Bubble points solve equality of both component fugacities using log pressure and logit vapor composition, finite-difference Jacobians, damping and multiple starts. No vapor-pressure correlation or assumed zero interaction is introduced. Trivial equal-density solutions are rejected. Critical or extremely dilute endpoints can fail explicitly. Pure endpoints use a pure saturation calculation. The original 2999-point isotherm is available in `examples/binary.jl`; it can be expensive because root enumeration is repeated.

Source-capability inventory:

- `P_pcsaft_rho`, `P_pcsaft_eta`: pressure, compressibility, residual chemical potentials and Helmholtz energy, unified through one EOS.
- `Zandmu_pcsaft_PT`, `pcsaft_PT`: density inversion, fugacity, optional residual enthalpy and database initialization behavior.
- `Zandmu_pcsaft_Prho`, `pcsaft_Prho`: temperature inversion. Corrected undefined-temperature kij construction and incorrect Newton derivative scaling. The bounded solver selects the bracket nearest 273 K or `T_guess_K`; `T_bounds_K` defaults to (0.01,1e6).
- `pcsaft_rhoT`: mass-density/temperature evaluation and fugacity.
- `alphaV`: original centered 1e-4 relative temperature difference at fixed pressure.
- `cpcv_ssound`: original 1e-3 differences, Cp, Cv and sound speed. The default intentionally retains the source arithmetic, unweighted species-average molar mass in Cp-Cv. Set `molar_mass_rule="mole"` for the independently identified correction. Nonphysical capacities or compressibility make convergence false.
- `cp0_idealgas_joback`: every active source branch, independently of EOS database membership. N2=16.8; methane, ethane and propane retain their adjusted straight lines. Remaining groups preserve source signs, including unusual benzene/nitrile signs. Methane's adjustment anchors are 90.729–100 K, ethane's 90.36–100 K, propane's 89.49–200 K. Source arithmetic extrapolates these lines without range checking. Such extrapolation is not a new validity claim. Negative correlation values are retained. Commented methane Setzmann/Wagner and methane/ethane Joback alternatives are not active capabilities.
- `cp_solid`: all 181 source data pairs for butane, benzene, acetonitrile and HCN, piecewise-linear interpolation, exact 4.184 conversion. Original anomalies and tabulated points beyond quoted melting temperatures remain untouched. Bounds are enforced, with the erroneous last-endpoint rejection corrected.
- `read_database_pcsaft`, `extract_species_prop`: editable data, parameter lookup, metadata, duplicate-pair detection and -99 extraction sentinels. Association metadata is parsed correctly; nonzero association flags are rejected by the EOS. A `database` NamedTuple can be supplied to named wrappers. No mutable EOS cache or explicit reinitialization is needed.
- `univ_cst`: complete 3x7 a and b matrices.
- `intext_linear`: interpolation, extrapolation, first derivative and zero second derivative; fixes endpoint and duplicate-grid behavior.
- `resol_sys2x2`: determinant-based solve with explicit singular failure.
- `pcsaft_demo`, `binary_N2CH4_demo`: recreated example scripts and callable bubble wrapper. The former's ethane example explicitly selects Cordier 2021 data, since ethane is absent from the supplied source database.
- `association_terms`: unfinished and disabled in source; remains unsupported.
- `utils_dc`: numerical types map to Float64/Julia integers; pi uses Julia's constant. Allocation failure is handled by Julia. Diagnostics, path concatenation and source aliases are exposed through `utilities`.
- FOUL: escape sequences, string splitting/lowercasing, integer/fixed/scientific formatting, conditional selection, timers and console section formatting are exposed through `utilities`. Fixed-length buffers and exact Fortran padding are intentionally replaced with dynamic strings.

Utility examples:

    utilities((operation="integer_to_string",integer_value=42,string_length=5))
    utilities((operation="real_to_string",real_value=1.25,
               integer_length=2,fractional_length=3))
    utilities((operation="start_timer",timer_id=1))
    utilities((operation="get_timer_count",timer_id=1))
    utilities((operation="write_formatted",pieces=[("text","bright red")]))
    utilities((operation="concapath",sub1="outer",sub2="inner"))

The other operation names are `get_escape_sequence` (style_string), `split_string` (string,delimiter), `lower_case` (string), `real_to_string_scientific` and `_short` (real_value, integer_length, fractional_length, exponent_length), `iif_integer`, `iif_real`, `iif_string` (expression,true_value,false_value), `get_time`, `stop_timer`, `reset_timer`, `start_section`, `end_section` (text,style), `set_formatting` (style_string), `clear_formatting`, `display_compil_numpres`, and `alloc_error` (nstat). Timer IDs default to 1. Timing uses monotonic wall seconds rather than source CPU seconds. Reset affects only the requested timer, correcting the source's all-timer reset bug. Timer storage is not thread-safe. Console operations accept optional `io`, `use_escape_codes` and `section_width`; conversion/iif results use the `result` field.

Data and paper scope:

The two default source data files are preserved. Public protocol parameters and all 20 rounded reference states are retained separately and never used by the EOS. Public-state temperatures and pressures have been converted to SI. Their source capture date was 2026-08-21, verification status verified_repeatable, and snapshots were named case_id_verified.png. The displayed EgiChem compressibility field was Z-1; the retained Z adds one.

Gross 2001 Table 2's 78 parameter rows and temperature ranges are retained as a separate reference dataset. They do not override Titan's nitrogen parameters. Its two comma-containing names use semicolons in the simple CSV. Table 4 PC-SAFT interaction fits and additional text/figure interaction values are retained with scope. Comparator SAFT/PR fits, AAD statistics, figure-only points and full paper prose are intentionally not duplicated as executable datasets. Appendix B's normal-alkane correlation is callable with `paper_alkane_parameters`; its rounded methane segment ratio does not give exactly m=1 and is not forced to do so.

Cordier 2021 Table 1, associated interaction values, diffusion Table 2 and enrichment Table 3 are retained separately. Source EOS parameters and explicit paper data should not be conflated. `examples/demo.jl` demonstrates deliberate paper-database selection.

The paper's reservoir ODEs, diffusion tensors, Haase model, MD simulations, ice EOS, clathrate model, viscosity and crust calculations are application context, not supplied executable source capabilities. Their complete auxiliary datasets and implementations are absent. They are explicitly unsupported, as are unprovided plotting notebooks and experimental files described by the source README. No missing molecular parameters or interactions are silently replaced by literature guesses.

Run the examples with `julia --project=. examples/demo.jl` and `julia --project=. examples/binary.jl 110 30`. Run self-tests with `julia --project=. test/runtests.jl`; set `TITAN_TEST_BUBBLE=1` for the slower equilibrium check.

Reasoning-based repair review checked the entropy convention against A.47, its sign, dimensions, the fixed-density Helmholtz derivative and both A/H/S identities. The tests now check both entropy conventions and retain all public comparisons and previous checks. No tools, compilation or tests were run during this repair; no repaired numerical pass claim is made. Final delivery uses `submission.toml` and `src/TitanPCSAFT.jl`.

Attribution: the scientific implementation and source correlations derive from Daniel Cordier's supplied Fortran module and examples, with Gross & Sadowski (2001), DOI 10.1021/ie0003887, and Cordier et al. (2021), arXiv:2107.06348, as supplied references. The original program asks users to cite Cordier et al. (2021) or Cordier et al. (2017), DOI 10.1038/s41550-017-0102. FOUL's source identifies Philipp Emanuel Weidmann, copyright 2010–2011, and GPL version 3; the Julia compatibility utilities retain that provenance. No license for the remaining original scientific source was included in the packet, so this project does not assert a replacement license for it.