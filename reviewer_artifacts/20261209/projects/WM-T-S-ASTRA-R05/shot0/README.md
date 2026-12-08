# TitanPCSAFT

A self-contained Julia migration of the supplied Daniel Cordier PC-SAFT-Titan implementation. Only Julia standard libraries are required. The production code has no package dependencies.

Load with `julia --project=.` followed by `using TitanPCSAFT`, or use `include("src/TitanPCSAFT.jl"); using .TitanPCSAFT`.

The discovery manifest is `submission.toml`; its entry file is `src/TitanPCSAFT.jl`. `capabilities.toml` inventories the source routines and their one-NamedTuple wrappers.

## Usage

The common parameterized interfaces support any number of nonassociating components for homogeneous calculations; bubble calculations require two components. All component arrays use the same order.

Example:

    m = [1.2414, 1.0]
    sigma = [3.2992, 3.7039]
    epsilon = [89.223, 150.030]
    mass = [28.0134, 16.0425]
    kij = [0.0 0.03; 0.03 0.0]
    s = evaluate_state(90.0, 150000.0, [0.2,0.8],
                       m, sigma, epsilon, mass, kij, "liquid")
    p = evaluate_pressure(90.0, s.rho_mol_m3, [0.2,0.8],
                          m, sigma, epsilon, kij)
    b = bubble_point(110.0, [0.2,0.8], m, sigma, epsilon, mass, kij)

Check `converged` before using a solution. Every iterative interface reports failure without terminating Julia. Invalid dimensions, unknown species, unavailable interactions, invalid composition, nonfinite inputs and nonpositive required variables raise errors. A fixed-density pressure may be negative: the pressure interface still reports a successfully evaluated homogeneous EOS. Fugacity interfaces report failure if Z is nonpositive.

Named source wrappers accept exactly one NamedTuple:

    q = (species=["N2","CH4"], x=[0.2,0.8], phase="liquid",
         T_K=90.0, P_Pa=150000.0)
    s = pcsaft_PT(q)
    expansion = alphaV(q)
    acoustic = cpcv_ssound(q)
    fixed = pcsaft_rhoT(merge(q, (rho_kg_m3=s.rho,)))
    inverse = pcsaft_Prho(merge(q, (rho_kg_m3=s.rho,)))
    cp = cp_solid((species=["C6H6"], T_K=100.0))
    cp0 = cp0_idealgas_joback((species=["C2H6"], T_K=95.0))

Unused query fields are ignored. `pcsaft_Prho` ignores `T_K`; set its separate `T_guess_K` and `T_bounds_K` options when needed.

The native source names `rho`, `P`, `Psaft`, `T`, `muskT_k`, `ln_phi_k`, `ares`, `a_res`, `hressRT`, `alpha_V`, `Cpsolid`, `Cp0_idealgas`, `Cp`, `Cv`, and `ssound` are retained. The manifest describes each output's units and mapping.

## Units and thermodynamic conventions

External common inputs use K, Pa, mol/m3, g/mol for component molar masses, and angstrom for sigma. Source wrappers use kg/m3 for density and kg/mol in extracted database records. Helmholtz and enthalpy outputs are J/mol; entropy and heat capacities are J/(mol K). Logarithms are natural.

The required constant is R=8.31446261815324 J/(mol K). NA=6.02214076e23 /mol and kB=R/NA are used consistently. These intentionally replace source R=8.3144621, NA=6.0221413e23 and kB=1.3806488e-23; the difference is small but explicit.

The supplied public entropy numbers satisfy:

    Hres = Ares + T*Sres + R*T*(Z-1)

Thus common `Sres_J_mol_K` is the residual entropy relative to an ideal gas at the same T and density (volume). It is not the equal-T,P residual entropy. Both conventions are returned:

    Sres_TP_J_mol_K = Sres_J_mol_K + R*log(Z)
    Gres_J_mol = Hres_J_mol - T*Sres_TP_J_mol_K

This is the distinction in Gross and Sadowski A.47-A.50. Hres uses A.46, a temperature derivative of reduced Helmholtz energy at fixed density and composition.

`"vapor"` chooses the smallest mechanically stable density root; `"liquid"` chooses the largest. `"stable"` chooses minimum homogeneous molar Gibbs energy among resolved roots at the specified composition. It does not perform a composition stability test or a global multiphase flash. With one admissible root, both phase labels select that root.

## Numerical implementation and limitations

The shared kernel implements Gross and Sadowski Appendix A, with the source's corrected hard-chain composition derivative. It includes temperature-dependent segment diameter, hard-sphere and chain contributions, dispersion, all 42 universal coefficients, and Lorentz-Berthelot combining rules. No association, polar, or electrolyte term is added.

Pressure is evaluated analytically. Complex-step differentiation of the same analytic Helmholtz kernel supplies unconstrained composition partial derivatives and the fixed-density temperature derivative. Composition perturbations do not normalize x or alter number density. This preserves the intended A.33 derivative convention, including the chain product-rule term absent from printed A.35 but already present in Cordier's code.

Density roots are bracketed between stationary pressures. A mixed logarithmic/linear packing-fraction grid locates stationary points. Bisection then resolves increasing-pressure branches to an absolute pressure tolerance of 1e-8 Pa or relative 1e-10. Roots beyond the close-packing limit are rejected. Exceptionally narrow extrema near criticality can evade the finite stationary-point grid; no mathematical guarantee of exhaustive root enumeration is claimed.

Binary bubble calculations solve equality of both component fugacities, with normalized liquid and vapor compositions. A damped Newton method uses logarithmic pressure and vapor logit; starting guesses are numerical seeds, not substituted vapor-pressure correlations. A same-density solution is rejected. Pure-composition endpoints use saturation-pressure bracketing. Near-critical or unresolvable states return failure. The routine finds a distinct two-branch equilibrium, not a global multiphase stability certificate.

`pcsaft_Prho` searches positive temperatures in default bounds 0.1-1e6 K and chooses the resolved root nearest 273 K in log temperature. The wide bounds are numerical search limits, not a validity claim for the parameters. Every trial recomputes the documented interaction law `kij=a+b*1e-4*T`.

## Source-capability inventory

The complete assigned executable scientific inventory is:

- `read_database_pcsaft`: compound and symmetric interaction databases, duplicate checks and extension by editing rows.
- `extract_species_prop`: standalone compound-property extraction.
- `P_pcsaft_rho`, `P_pcsaft_eta`: pressure, Z, residual chemical potentials and optional dimensional residual Helmholtz energy.
- `Zandmu_pcsaft_PT`, `Zandmu_pcsaft_Prho`: density and temperature inversion.
- `pcsaft_PT`, `pcsaft_rhoT`, `pcsaft_Prho`: named-species entry points and fugacity coefficients.
- Optional `pcsaft_PT` residual enthalpy.
- `alphaV`: volumetric thermal expansion.
- `cpcv_ssound`: Cp, Cv and acoustic speed using the source Cp0 correlations.
- `cp0_idealgas_joback`: all active empirical and group-contribution branches, including names absent from the EOS database.
- `cp_solid`: all four tables, totaling 181 points.
- `univ_cst`: all universal polynomial coefficients.
- `intext_linear`: interpolation, endpoint-segment extrapolation and optional derivatives.
- Binary demo: composition continuation, equal fugacities, two output tables, and `resol_sys2x2`.
- Density demo: two N2/CH4 examples and a ternary example requiring database entries absent from the assigned slice.
- `association_terms`: unfinished and disabled in the source; unsupported here.

The broader scientific paper topics are distinguished from supplied executable capabilities. The Cordier paper describes diffusion, Haase thermodiffusion, hydrostatic/crust integration, transport correlations, clathrates and molecular dynamics. None of their implementing source modules were supplied. They are not represented as migrated working solvers.

Gross Table 2 contains other fitted substances; the paper also describes regression, polymer and mixture studies. These do not extend the assigned source database automatically. Appendix B is available explicitly as `alkane_correlation((molar_mass_g_mol=100.0,))`. Selected paper parameter information relevant to the omitted ternary example is retained separately.

Non-scientific infrastructure inventory:

- `utils_dc`: numerical kinds/constants, compiler/IEEE diagnostics, allocation checks, path concatenation, and FOUL aliases.
- `foul_helpers`: `get_escape_sequence`, `split_string`, `lower_case`, `integer_to_string`, `real_to_string`, `real_to_string_scientific`, `real_to_string_scientific_short`.
- `foul_iif`: `iif_integer`, `iif_real`, `iif_string`.
- `foul_timing`: `get_time`, `start_timer`, `stop_timer`, `reset_timer`, `get_timer_count`.
- `foul`: `write_formatted`, `start_section`, `end_section`, `set_formatting`, `clear_formatting`, and console configuration.
- Makefile compilation and cleanup, console/date banners and Fortran allocation lifecycles.

Julia native memory management, exceptions, paths and display replace those dependencies. FOUL formatting/timing behavior is omitted. The source's timer-reset bug therefore has no migrated counterpart. The Dockerfile, plotting notebook, experimental directories and figures mentioned in the source README were not supplied.

## Data scope and preserved correlations

The two source database files are retained verbatim. By default, named EOS queries accept N2 and CH4 only; all unlike pairs require explicit interaction rows. `data_dir` selects another directory with the same two filenames. Each call rereads the database; edits and changes in component count cannot leave stale saved arrays.

The reader recognizes association columns and reference text, unlike the source format that read association columns into the reference string. Association metadata can be extracted, but a nonzero flag is rejected for named EOS calculations.

Public-test parameter files are archived under `reference/`. They are independent fixtures and do not populate the source database. The production kernel does not read public expected results or inspect case identifiers. Explicit parameter calls can use these values.

Cp0 names: N2, CH4, C2H6, C3H8, ethylphenol, octane, C4H10, benzene/C6H6, CH3CN and HCN. Active source coefficients and signs are preserved. In particular:

- N2 returns the empirical acoustic calibration 16.8 J/(mol K), not 7R/2.
- CH4 uses the line through (90.729 K,43.5) and (100 K,44.0).
- C2H6 uses (90.36 K,2.6) and (100 K,4.60).
- C3H8 uses (89.49 K,-8.46700) and (200 K,20.542187).
- Benzene and nitrile polynomial signs follow executable source values, including differences from comments or other branches.

These calibrations are not replaced with general ideal-gas correlations. The source imposed no temperature limits on Cp0, so mathematical extrapolation is retained, with no broad physical validity claim. Negative Cp0 values are possible. Inactive commented alternatives are documented, and their coefficients are archived.

Solid tables retain every source value and the 4.184 J/cal conversion. They are restricted to their tabulated intervals. Their transition features, nonmonotonic values and points beyond nominal melting temperatures are retained without a new phase interpretation.

## Intentional corrections and compatibility choices

1. The common API uses corrected fixed-density reduced-Helmholtz enthalpy. Native `hressRT` does too by default. Set `legacy_enthalpy=true` on `pcsaft_PT` to reproduce its source constant-pressure dimensional-A derivative, with kij frozen at the central T. Common Hres remains the corrected result.
2. Temperature inversion corrects undefined T during interaction construction and the inconsistent Newton derivative scaling.
3. Root bracketing replaces unconstrained Newton steps and process termination. The chosen branch can consequently differ where the old algorithm wandered or failed.
4. Physical inputs are checked on both sides of the normalization condition. Fractions within 1e-10 of unity are normalized for floating-point tolerance; larger deviations are rejected. Internal composition derivatives remain unconstrained.
5. Linear interpolation now accepts the final data point and rejects repeated abscissae.
6. Association metadata is read correctly. Extracted x retains the source -99 sentinel; association properties no longer use -99 sentinels.
7. `cpcv_ssound` defaults to the source arithmetic mean molar mass to preserve numerical behavior. `correct_molar_mass=true` uses the physically appropriate mole-weighted mean. Both retain the source finite-difference step 1e-3 and empirical Cp0. Invalid Cp/Cv/acoustic states report failure.
8. Common constants follow the submission contract. No paper parameter set silently replaces a source parameter set.

## Examples, checks and attribution

Run `julia --project=. examples/pcsaft_demo.jl`. Run `julia --project=. examples/binary_N2CH4_demo.jl` for the full source grid; it can be computationally expensive. Its files contain mole fraction and pressure in bar. Failures are reported with the failing composition.

Run `julia --project=. test/runtests.jl` for invariants, table endpoints, source/public parameter cases and round trips. `test/public_checks.jl` reports deviations for the 20 supplied public rows. Reference values are rounded display captures, not high-precision truth.

This artifact was generated without tool access, compilation or runtime feedback. Reasoning-based self-review checked units, the entropy-reference identity against the supplied table, chain/composition derivatives, the sign of C2, all universal constants, solid-table counts and endpoints, native output aliases, normalization, inverse-temperature behavior, and distinct-phase bubble acceptance. Included tests have not been executed.

Scientific attribution: Daniel Cordier's supplied 2013-2021 PC-SAFT-Titan Fortran implementation; Gross and Sadowski (2001), Ind. Eng. Chem. Res. 40,1244-1260, DOI 10.1021/ie0003887; Cordier et al. (2021), supplied Titan alkanofers manuscript. The original README requests citation to Cordier et al. (2021) or Cordier et al. (2017), DOI 10.1038/s41550-017-0102. No FOUL implementation is redistributed. Source licensing beyond the supplied FOUL notice was not included in the packet; this migration does not assert new rights over the original material.