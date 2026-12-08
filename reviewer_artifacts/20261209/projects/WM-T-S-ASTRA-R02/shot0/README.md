# TitanPCSAFT

Self-contained Julia migration of the supplied Daniel Cordier PC-SAFT-Titan code. Runtime dependencies are Julia Base only. Julia 1.9 or later is supported.

Load with `julia --project=.` and `using TitanPCSAFT`, or `include("src/TitanPCSAFT.jl"); using .TitanPCSAFT`. Discovery is through `submission.toml`; the entry file is `src/TitanPCSAFT.jl`. Additional source interfaces are enumerated in `capabilities.toml`.

Example:

    q = (species=["N2","CH4"], x=[0.2,0.8],
         phase="liquid", T_K=90.0, P_Pa=150000.0)
    r = pcsaft_PT(q)
    r.converged || error(r.message)
    alphaV(q)
    cpcv_ssound(q)
    pcsaft_rhoT(merge(q, (rho_kg_m3=r.rho,)))
    pcsaft_Prho(merge(q, (rho_kg_m3=r.rho,)))

All source wrappers take one NamedTuple. Unused fields are ignored. No API writes files implicitly. The examples include explicit binary-diagram file output.

## Common parameterized interfaces

    evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                   molar_mass_g_mol, kij, phase)
    evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)
    bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                 molar_mass_g_mol, kij)

The EOS supports arbitrary positive component parameters and arbitrary component count. The bubble interface is binary. Matrices must be finite, symmetric, and have zero diagonal. Composition must be nonnegative and sum to one within 1e-10; only roundoff-sized normalization is performed. Parameters are never selected from public case identifiers.

External quantities use K, Pa, mol/m³, kg/m³, J/mol and J/(mol K). Segment diameter is explicitly in angstrom. Explicit-interface molar masses are g/mol, as required by the contract. Source database molar masses remain kg/mol.

Constants are R = 8.31446261815324 J/(mol K), NA = 6.02214076e23 mol⁻¹, kB = R/NA and one angstrom = 1e-10 m. These replace the source's older, slightly inconsistent R, NA and kB values.

The implementation retains hard-chain and dispersion terms, Lorentz diameter mixing, Berthelot energy mixing with `(1-kij)` outside the square root, and all 42 universal coefficients. It retains the source correction `-(m_k-1)log(g_kk)` missing from printed equation A.35. A.7's squared denominator and A.31's negative sign are retained.

Composition and temperature derivatives use complex-step differentiation of the explicit Helmholtz function. Composition derivatives are unconstrained and hold total number density fixed. This is equivalent to the source analytical derivatives, including at zero mole fractions. There is no external differentiation package.

## Residual conventions

Let `a=Ares/(RT)` and `aT=(∂a/∂T)rho,x`.

- `Ares_J_mol = RT*a`.
- `Hres_J_mol = RT*(-T*aT + Z-1)`.
- `Sres_J_mol_K = R*(-T*aT-a)`: ideal reference at the same T and density.
- `Sres_PT_J_mol_K = Sres_J_mol_K + R*log(Z)`: ideal reference at the same T and pressure, equation A.48.
- `Gres_PT_J_mol = RT*(a+Z-1-log(Z))`.
- `muskT_k` is dimensionless residual chemical potential at the same T and density.
- `lnphi = muskT_k-log(Z)`.

The primary entropy field follows the supplied numerical public table. Its entropy values are consistent with the same-density convention, rather than the same-pressure convention in A.48. Both conventions are exposed explicitly. Consequently, use `Sres_PT_J_mol_K` in `Gres_PT=Hres-T*Sres_PT`. This distinction was identified by reasoning about the supplied reference rows; it is not an empirical adjustment of the EOS.

For explicit-parameter interfaces kij is held fixed with temperature. Source wrappers evaluate the documented `kij=a+b*1e-4*T` correlation and include its temperature dependence in corrected caloric properties.

## Native behavior and deliberate corrections

`pcsaft_PT(q).hressRT` preserves the original optional output calculation: finite-difference dimensional Ares along a constant-pressure branch, with kij frozen at the input temperature, followed by `-dAres/dT/R+Z-1`. This is scientifically different from A.46. The corrected value is available as `hressRT_corrected` and `Hres_J_mol`. A separate `hressRT_converged` identifies problems in that optional legacy calculation.

`cpcv_ssound` preserves the source finite-difference step 1e-3 and active ideal-Cp correlations. Its native `Cp` and `ssound` use the source arithmetic mean of component molar masses by default. This mean is incorrect for a general mixture; `Cp_corrected` uses the mole-fraction-weighted mass. Set `corrected_molar_mass=true` to use that correction for both `Cp` and sound speed. `Cp_source` is always retained. Negative fitted ideal Cp values are not silently repaired. Nonpositive resulting Cp, Cv, or compressibility produce `converged=false` for the acoustic calculation.

`pcsaft_Prho` corrects two independent source defects: pressure-residual derivative scaling by temperature, and construction of kij using the not-yet-defined output temperature. It solves P(T,rho)=Ptarget with kij evaluated at each trial T. Default search bounds are 0.001–1e6 K and default selection is the root nearest 273 K in logarithmic temperature. These are numerical search bounds, not physical validity claims. Override with `T_bounds_K` and `T_guess_K`.

Solid Cp interpolation preserves all 181 tabulated points and the factor 4.184 J/cal. The final endpoint is accepted; the source accidentally rejected it in `intext_linear`. Duplicate abscissae now fail explicitly. General interpolation still supports endpoint extrapolation, but solid Cp does not extrapolate.

## Numerical behavior

Density inversion brackets stationary points over `0<eta<pi/(3sqrt(2))`, then solves monotone pressure intervals by bisection. Liquid selects the highest-density mechanically stable root; vapor selects the lowest. If only one such root exists both requests return it. Stable selects minimum molar Gibbs energy among those roots at the specified composition. It does not establish stability against composition separation or perform a flash.

The finite stationary-point search can miss exceptionally narrow features for unusual parameters or extremely near a critical point. Failure to resolve a root is reported, not replaced with an ideal-gas value. No proof of global phase stability is claimed.

Bubble calculations solve both component log-fugacity equalities in log pressure and logit vapor composition, with finite-difference Jacobians, damping and multiple starting points. Available pure EOS saturation calculations supply initial guesses only. Pure endpoints use pure saturation. Homogeneous solutions are rejected using a density-separation threshold of 1e-5 relative. Exact critical coexistence and arbitrarily tiny phase separations are consequently unsupported. No empirical vapor-pressure or critical-property correlations are introduced.

Invalid dimensions, unknown species, missing interactions, invalid phases, nonfinite inputs, nonpositive independent T/P/density, and inadmissible packing throw `ArgumentError`. Numerical nonconvergence returns `converged=false` and a message. The low-level pressure function permits negative EOS pressures and reports mechanical stability; fugacity APIs require positive Z.

## Data scope

The two original database files are retained in `DATABASE_PCSAFT`. The default source database contains only N2 and CH4, with kij=0.03. No missing pair defaults to zero.

Two explicitly selected extensions are provided:

- `database="cordier2021"` adds C2H6 using the supplied paper's Table 1, its 30.0690 g/mol mass, and kij(N2,C2H6)=0.07 and kij(CH4,C2H6)=0.0. This enables the original ternary demo without pretending these rows were in the frozen database.
- `database="protocol"` supplies the four public-test species and only the three supplied public-test pairs. Its propane and hexane masses retain the protocol values.

`compound_path` and `interaction_path` allow alternative text databases. Records are read on each source-wrapper call; `re_initialize` therefore has no effect. Whitespace-separated rows use name, mass kg/mol, m, sigma angstrom, epsilon K, optional association flag/energy/volume, and reference text. Interactions use name1, name2, a, b, reference. Reverse duplicates are rejected. Association metadata are read correctly, but association calculations are unsupported.

The broader Gross 2001 Table 2 is archived separately in `data/gross2001_parameters.csv`; it is not an implicit species database. Its nitrogen fit differs from Titan's. Two comma-containing names use semicolons, as documented in `data/paper_scope.toml`. The archived 2-methylpentane AAD_Psat cell has an identified transcription discrepancy: read it as 0.61, not 0.74; no implemented parameter depends on that statistics column. Appendix B is callable through `alkane_parameters((molar_mass_g_mol=...,))` and is explicitly restricted to the n-alkane correlation and identified polymer extrapolation.

All active ideal-Cp correlations are independent of the EOS database:

- N2 returns the source adjusted 16.8 J/(mol K), motivated by its 77 K acoustic calibration.
- CH4 linearly connects 43.5 at 90.729 K and 44.0 at 100 K.
- C2H6 linearly connects 2.6 at 90.36 K and 4.60 at 100 K.
- C3H8 linearly connects -8.46700 at the active code's 89.49 K and 20.542187 at 200 K. The conflicting 85.48 K comment is not substituted.
- ethylphenol, octane, C4H10, benzene/C6H6, CH3CN and HCN use the exact active source Joback coefficients, including signs that differ between the benzene and ethylphenol branches.

The source extrapolated these ideal-Cp formulas without range checks. That behavior is retained for positive T; these are not universal validated ideal-gas correlations.

Solid tables retain their source labels and bounds: C4H10 12.73–268.14 K, C6H6 13–280 K, CH3CN 20–235 K, HCN 79.79–266.57 K. Abrupt values, including the CH3CN decrease at 220 K, are preserved. The code's “solid” name does not establish that every tabulated point lies below melting.

Public input/output rows are retained, with unit conversion, in `data/public_reference.csv`. They are never read by the EOS. `examples/check_public.jl` reports comparisons without treating rounded reference fields as exact identities. Supplied reference capture date: 2026-08-21; rows were labelled verified_repeatable in the packet. The reported Z column is the supplied derived Z; the original display labelled Z-1.

## Complete source-capability inventory

The scientific inventory comprises database reading and extraction; both pressure kernels (rho,T and eta,T); both inverse Z/mu kernels (P,T and P,rho); the three public state interfaces; optional residual Helmholtz and legacy enthalpy output; thermal expansion; Cp, Cv and acoustic speed; all active ideal-Cp correlations; all four solid-Cp datasets; universal coefficients; linear interpolation/extrapolation; the 2×2 solver; homogeneous binary/ternary demos; and binary liquid-vapor continuation. Each is implemented with a one-NamedTuple wrapper and a manifest record.

`association_terms` was explicitly unfinished, disabled at its call sites, and terminated without assigning its promised outputs. It remains unsupported.

Inactive commented alternatives—methane oscillator ideal Cp, alternative methane/ethane Joback expressions, and the unused density bisection fragment—are inventoried here but not activated as new scientific models.

Non-scientific omissions are explicit: FOUL ANSI console output, section formatting, integer/real/scientific string formatting, split/lowercase helpers, all three iif variants, CPU/system timers, and utils_dc compiler/precision display, allocation-status reporting and call-path concatenation. Julia Base strings, ordinary output and exceptions replace their uses. Exact Fortran formatting, global output-unit behavior and timer bugs are not preserved. The Fortran Makefile is replaced by Project.toml; Docker is unnecessary.

The supplied README mentions an experimental-data directory, saved binary results, plotting notebook and Dockerfile whose contents were not supplied. These cannot be reproduced. No digitized figure coordinates or missing experimental observations are fabricated.

The full Cordier paper also discusses diffusion tensors, Haase thermodiffusion, hydrostatic profiles, icy-crust heat transport, Darcy circulation, Rayleigh numbers, viscosity/conductivity, molecular dynamics and clathrates. Those models are not present in the supplied Fortran implementation. Their complete material correlations and input datasets were not supplied; this project does not claim to reproduce them. Available paper parameters and selected tabular model results are retained with provenance and scope. Gross-paper SAFT/PR comparison statistics, plotted figure coordinates, and literature bibliographies are not retranscribed as computational data.

## Verification and provenance

No tools, compilation, execution or evaluator feedback were available during generation. No tests are claimed to have passed.

The reasoning review checked the SI/angstrom and mass/molar conversions, coefficient indexing, dilute-limit algebra, fixed-number-density composition differentiation, chain-rule terms, fugacity/Gibbs identity, both entropy conventions, inverse-solver defects, source caloric quirks, binary normalization and trivial-root rejection, table lengths, endpoint behavior, and separation of original versus paper-derived data.

Executable checks are in `test/runtests.jl`: thermodynamic identities, pressure round trip, density derivative identity, species permutation, source database boundaries, correlation anchors, interpolation endpoints, invalid inputs, inverse temperature, and binary fugacity equality. Run `julia --project=. test/runtests.jl`. Public comparisons can be run with `julia --project=. examples/check_public.jl`.

Scientific provenance: Daniel Cordier's supplied PC-SAFT-Titan source (2013–2021); Gross and Sadowski, Ind. Eng. Chem. Res. 40 (2001), 1244–1260, DOI 10.1021/ie0003887; and the supplied Cordier et al. 2021 alkanofers paper. The original documentation requests citation of Cordier et al. 2021 or Cordier et al. 2017, DOI 10.1038/s41550-017-0102. FOUL was credited to Philipp Emanuel Weidmann and licensed GPL v3 in the supplied source; its implementation is not included in this migration.

Final delivery: `submission.toml` identifies `src/TitanPCSAFT.jl`; `capabilities.toml` records the broader migration. Validation is reasoning-based and the executable checks remain unrun.