# TitanPCSAFT

A self-contained Julia migration of Daniel Cordier's Titan PC-SAFT implementation. The package implements nonassociating hard-chain and dispersion thermodynamics, density and temperature inversion, fugacity, caloric properties, solid heat-capacity tables, and binary liquid-vapor equilibrium.

The discovery manifest is `submission.toml`. The entry file is `src/TitanPCSAFT.jl`, defining module `TitanPCSAFT`. The additional source interfaces are indexed in `capabilities.toml`.

## Running the project

From the project directory, use Julia 1.8 or later.

    julia --project=. examples/demo.jl
    julia --project=. examples/binary.jl 110
    julia --project=. -e 'using Pkg; Pkg.test()'

Only Julia standard libraries are required. The binary example writes `binary_diag_N2CH4_L.dat` and `binary_diag_N2CH4_V.dat` in the current directory and replaces existing files of those names.

## Explicit-parameter interfaces

    using TitanPCSAFT
    m = [1.2414, 1.0]
    sigma = [3.2992, 3.7039]
    epsilon = [89.223, 150.03]
    mass = [28.0134, 16.0425]
    kij = [0.0 0.03; 0.03 0.0]
    x = [0.2, 0.8]

    state = evaluate_state(90.0, 150000.0, x, m, sigma, epsilon, mass, kij, "liquid")
    if state.converged
        pressure = evaluate_pressure(90.0, state.rho_mol_m3, x, m, sigma, epsilon, kij)
        println(state.rho_kg_m3, " ", state.lnphi)
    end
    bubble = bubble_point(110.0, x, m, sigma, epsilon, mass, kij)

The state function accepts `stable`, `liquid` and `vapor`. Liquid and vapor select the largest and smallest mechanically stable density roots. Both return the unique root when only one exists. Stable selects the lowest residual Gibbs energy among these homogeneous roots at the supplied composition. This is a fixed-composition root comparison. A multicomponent flash and global phase-stability analysis are outside this interface.

The pressure function accepts prescribed molar density. It can return a negative pressure on a continuous mathematical isotherm. This is useful for investigating the equation and for numerical differentiation.

The bubble function takes two components and a liquid composition. It returns equilibrium pressure, normalized vapor composition, and both molar densities. It rejects trivial equal-density solutions. A pure endpoint is represented by a binary vector containing one zero.

### Units and conventions

| Quantity | Unit |
| --- | --- |
| T_K, epsilon_K | K |
| P_Pa | Pa |
| rho_mol_m3 | mol/m³ |
| rho_kg_m3 | kg/m³ |
| sigma_A | Å |
| molar_mass_g_mol | g/mol |
| x, m, kij, eta, Z, lnphi | dimensionless |
| Ares_J_mol, Hres_J_mol, Gres_J_mol | J/mol |
| Sres_J_mol_K, Sres_PT_J_mol_K | J/(mol K) |

`Z` includes the ideal contribution of one. `lnphi` contains natural logarithms of fugacity coefficients. `muskT_k` is the residual chemical potential divided by kT.

For the interoperability interface, R = 8.31446261815324 J/(mol K) and the Avogadro constant is 6.02214076e23 mol⁻¹. One angstrom is 1e-10 m.

The public reference entropy uses the ideal-gas reference at equal temperature and density. Accordingly, `Sres_J_mol_K = -R(a + T da/dT)`, where a is the dimensionless residual Helmholtz energy and the derivative holds molar density and composition fixed. The additional `Sres_PT_J_mol_K` uses the pressure-reference convention of Gross and Sadowski A.48, adding R ln Z. The enthalpy follows A.46 and the Gibbs energy follows A.50.

## Source-compatible interfaces

Every callable capability in the capability manifest takes a single named tuple. Fields unrelated to that calculation can be present.

    q = (species=["N2","CH4"], x=[0.2,0.8], phase="liquid",
         T_K=90.0, P_Pa=150000.0)
    w = pcsaft_PT(q)
    if w.converged
        direct = pcsaft_rhoT(merge(q,(rho_kg_m3=w.rho,)))
        inverse = pcsaft_Prho(merge(q,(rho_kg_m3=w.rho,)))
        expansion = alphaV(q)
        acoustic = cpcv_ssound(q)
    end

    properties = extract_species_prop((species=["CH4","N2"],))
    solid = cp_solid((species=["C6H6"], T_K=90.0))
    ideal = cp0_idealgas_joback((species=["C2H6"], T_K=100.0))
    tie = binary_N2CH4_demo((x=[0.3,0.7], T_K=110.0))
    curve = binary_diagram((T_K=110.0, x_grid=[0.1,0.3,0.5,0.7,0.9]))

The named wrappers retain the Fortran output spellings, such as `rho`, `muskT_k`, `ln_phi_k`, `a_res`, `ares`, `hressRT`, `Cpsolid`, `Cp0_idealgas`, `alpha_V`, `Cp`, `Cv` and `ssound`.

The native compatibility calculations use the original constants kB = 1.3806488e-23 J/K, Navo = 6.0221413e23 mol⁻¹ and R_gas = 8.3144621 J/(mol K). Pressure uses kB times Navo. Residual molar energy uses R_gas. These constants differ slightly from the explicit-parameter contract. One bar is 100000 Pa.

## Source capability inventory

| Supplied implementation | Julia coverage |
| --- | --- |
| `read_database_pcsaft`, `extract_species_prop` | Text database loading, duplicate detection, references and requested species properties |
| Interaction construction in the three state routines | `interaction_parameters`, including symmetric temperature-dependent coefficients |
| `univ_cst` | All 42 published universal coefficients |
| `P_pcsaft_rho`, `P_pcsaft_eta` | Direct pressure, density conversion, compressibility, Helmholtz energy and chemical potentials |
| `Zandmu_pcsaft_PT`, `pcsaft_PT` | Phase-selected density inversion, fugacity and optional source enthalpy diagnostic |
| `pcsaft_rhoT` | Fixed mass-density calculations with residual Helmholtz output |
| `Zandmu_pcsaft_Prho`, `pcsaft_Prho` | Temperature inversion from pressure and mass density |
| `alphaV` | Volumetric expansion at constant pressure |
| `cp_solid`, `intext_linear` | Four experimental tables and interpolation including derivatives |
| `cp0_idealgas_joback` | All active source heat-capacity branches |
| `cpcv_ssound` | Molar heat capacities and acoustic speed using the source finite differences |
| `resol_sys2x2` | Native two-equation linear solver |
| `pcsaft_demo` | Binary vapor and liquid examples and ternary liquid round trip |
| `binary_N2CH4_demo` | Single tie lines, continuation over a composition grid and two ASCII outputs |
| `association_terms` | Unsupported unfinished routine |
| `utils_dc`, `foul` | Fortran diagnostics, formatting, timing and memory helpers omitted |
| Makefile | Replaced by Julia project and examples |

Additional source-facing routines are callable even when private in the original module. The calculation paths are shared to prevent duplicated formulas from diverging.

### Data and supported scope

The two original database files are included under `DATABASE_PCSAFT`. The default dataset contains exactly N2, CH4 and their interaction a = 0.0300, b = 0.0000. No missing interaction is implicitly set to zero. The source database is separate from the arbitrary parameter interface.

The original third demonstration needs ethane, absent from the frozen database slice. The opt-in `dataset=:cordier2021` supplement uses the supplied Cordier et al. (2021) Table 1 and section 2. It adds C2H6 with mass 0.0300690 kg/mol, m = 1.6114, sigma = 3.5245 Å, epsilon/kB = 190.9926 K, and interactions 0.07 with N2 and 0.00 with CH4. The demonstration selects this supplement explicitly. It does not change default database queries.

    ternary = pcsaft_PT((species=["N2","CH4","C2H6"],
                         x=[0.2,0.2,0.6], phase="liquid",
                         P_Pa=150000.0, T_K=90.0,
                         dataset=:cordier2021))

Use `database_dir` to choose another directory containing the same filenames. Blank lines and lines beginning with `#` are ignored. Compound rows use whitespace-separated name, mass in kg/mol, segment count, diameter in Å, energy in K, optional association flag, energy and reduced volume, followed by reference text. Interaction rows use two names, a, b and reference text. Names must be single tokens. The original `COMPOUNDS_DATA_PC-SAFT.data` filename is also accepted when the withASSO file is absent. Files are reread on each named request, so the original `re_initialize` behavior is automatic.

Nonzero association flags are rejected for EOS calculations. The unfinished source subroutine is disabled at its callers, contains an unconditional stop and supplies no completed association outputs. No association or polar correction has been invented.

The Gross and Sadowski paper's broader regression tables and Appendix B correlations are scientific background. They are not silently imported into the Titan database. Arbitrary nonassociating parameters can be passed through the explicit functions. The four supplied public fixture parameter sets are retained in the tests.

The Cordier paper's geological structure, molecular diffusion, clathrate, molecular dynamics and transport simulations are applications of the EOS. Their implementing programs were not in the source packet. They are outside this migration. The plotting notebook, experimental comparison files, example result directories and Dockerfile described in the legacy README were also absent.

### Heat-capacity data

`cp_solid` reproduces the tabulations including irregular spacing and nonmonotonic values. Conversion uses 4.184 J/cal. Interpolation is linear within the tabulated limits.

| Source compound | Points | Temperature range (K) |
| --- | ---: | --- |
| C4H10 | 49 | 12.73–268.14 |
| C6H6 | 39 | 13–280 |
| CH3CN | 44 | 20–235 |
| HCN | 49 | 79.79–266.57 |

The source labels these as solid data even where a table extends beyond the stated melting temperature. The implementation preserves the table ranges without an additional phase assumption.

`cp0_idealgas_joback` preserves the active source choices. N2 uses the tuned constant 16.8 J/(mol K). CH4 uses the line through (90.729 K, 43.5) and (100 K, 44.0). C2H6 uses (90.36 K, 2.6) and (100 K, 4.60). C3H8 uses (89.49 K, -8.46700) and (200 K, 20.542187). These are empirical source adjustments. Their extrapolation is flagged, and unusual or negative values are retained. Group-contribution branches are available for ethylphenol, octane, C4H10, benzene or C6H6, CH3CN and HCN. The inactive commented methane and ethane alternatives are not substituted.

The ideal and solid heat-capacity functions work independently of the EOS database.

## Numerical method and intentional changes

The hard-chain and dispersion expressions use Gross and Sadowski (2001), Appendix A and Table 1. The effective diameter is temperature dependent. Lorentz–Berthelot mixing and the source interaction law are retained. The hard-sphere contact factor is evaluated in a factored form equivalent to A.7. Pressure uses the analytical density derivative and includes the ideal-gas term.

Complex-step differentiation of the reduced Helmholtz expression supplies the independent composition and fixed-density temperature derivatives. This retains the explicit derivative of the chain-bond coefficient that Cordier identified as missing in the printed A.35. The composition perturbations are unconstrained inside the derivative, followed by the mole-weighted projection in A.33.

The following changes are intentional.

- The three state routines use consistent input validation. They reject invalid dimensions, nonfinite inputs, negative fractions, zero or negative specified temperatures, densities and pressures, and invalid phases. Normalized compositions are accepted within 1e-10 of unity. Named routines can opt into `normized_xi_sum=false` for independent composition perturbations.
- Physical packing is limited to pi/(3 sqrt(2)), following the paper. The original solver could step outside that domain.
- Density inversion partitions the packing interval at stationary pressures and solves increasing branches with safeguarded Newton steps. This avoids negative Newton iterates and supports the additional stable-root selection.
- Temperature inversion corrects the inconsistent pressure normalization in the original Newton derivative and the read of an undefined temperature during interaction construction. The original 273 K starting guess remains. A bracket search is available if Newton fails.
- Native `hressRT` retains the original isobaric difference of dimensional residual Helmholtz energy with interactions fixed at the center temperature. The independently corrected `hressRT_A46` and `Hres_J_mol` use the reduced Helmholtz derivative at fixed density. With explicitly temperature-dependent database interactions, the latter derivative holds the model's center interaction matrix fixed, consistent with the original PC-SAFT constant-interaction equations.
- `alphaV` retains the source relative temperature step 1e-4. `cpcv_ssound` retains the source relative step 1e-3 for temperature and density. Its default `mass_mode=:source` reproduces the arithmetic mean of component masses in the Cp correction. The physically mole-weighted alternative is available with `mass_mode=:mole_weighted`. The source's saved first-call mass array is replaced by per-request component data.
- `intext_linear` accepts the final endpoint and rejects repeated grid coordinates. It reports extrapolation explicitly. `cp_solid` disallows extrapolation.
- The binary solver uses a damped three-variable Newton method in logarithmic liquid density and vapor partial densities. It solves the pressure and chemical-potential equalities equivalent to the source fugacity equations. This keeps partial densities positive and avoids out-of-range vapor composition perturbations. It requires distinct phases, positive mechanical slopes and a final equilibrium residual check. The full sweep preserves the original 2999-point output convention and uses continuation. File formatting uses deterministic headers and full-precision numeric text.
- Fortran process stops are replaced by `ArgumentError` for invalid inputs or a result with `converged=false` and a diagnostic `message` for numerical failure. The low-level fixed-density kernels retain signed pressure. Fugacity is undefined when Z is nonpositive, and the high-level density wrapper flags such cases.

## Verification and limitations

`test/reference.csv` retains the numeric information from the 20 supplied public rows, with temperatures and pressures converted to SI. The test code uses these rows only for comparisons. The thermodynamic code contains no case identifiers, fitted benchmark responses or reference-state lookups.

The self-review checked the density conversion, the hard-sphere and contact-factor algebra, the inverse C1 and derivative C2, the ideal contribution to Z, unconstrained composition derivatives, the residual energy identities, the entropy convention against the supplied values, and the equality of component fugacities in the bubble formulation. Tests additionally cover the pressure and temperature round trips, composition reversal, tabulated endpoints, the source constants and invalid inputs.

The frozen delivery environment did not allow Julia compilation or execution. The included tests have not been run. Numerical convergence and agreement remain to be verified by the runner. The bubble solver can report failure near critical coalescence, at very poorly conditioned states or when the requested two-phase solution does not exist. The finite spinodal search and temperature bracket are numerical searches, without a guarantee of finding every exotic root for arbitrary parameter sets.

## Attribution

The migrated scientific source is Daniel Cordier's Fortran 2008 PC-SAFT-Titan implementation, 2013–2021, ORCID 0000-0003-4515-6271.

The EOS reference is Gross and Sadowski (2001), *Industrial & Engineering Chemistry Research* 40, 1244–1260, DOI 10.1021/ie0003887. The Titan application and supplemental parameters are from Cordier et al. (2021), *Vertical compositional variations of liquid hydrocarbons in Titan's alkanofers*, supplied manuscript arXiv 2107.06348. The source README also requests citation of Cordier et al. (2017), DOI 10.1038/s41550-017-0102.

The original third-party FOUL library by Philipp Emanuel Weidmann is not redistributed in this Julia implementation.