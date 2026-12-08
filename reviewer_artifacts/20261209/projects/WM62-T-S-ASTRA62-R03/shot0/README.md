# TitanPCSAFT

Self-contained Julia migration of Daniel Cordier's PC-SAFT-Titan scientific routines. The equation of state covers nonassociating molecules and mixtures. The implementation uses Julia Base for all scientific calculations. The test suite uses the Test standard library.

The original implementation is attributed to Daniel Cordier, Institut UTINAM and GSMA. The principal scientific references in the supplied packet are Gross and Sadowski (2001), DOI 10.1021/ie0003887, and Cordier et al. (2021), *Vertical compositional variations of liquid hydrocarbons in Titan’s alkanofers*, arXiv 2107.06348. The source also requests citation of Cordier et al. (2017), DOI 10.1038/s41550-017-0102, or the 2021 work.

## Running

Use Julia 1.6 or later in the project directory.

    julia --project=. examples/demo.jl
    julia --project=. examples/binary.jl 110
    julia --project=. test/runtests.jl

The binary example writes `binary_diag_N2CH4_L.dat` and `binary_diag_N2CH4_V.dat` in the current directory. Existing files with those names are replaced after the complete calculation converges.

The interoperable entry points are registered in `submission.toml`. All source-oriented wrappers are listed in `capabilities.toml`. The entry file is `src/TitanPCSAFT.jl` and the module is `TitanPCSAFT`.

## Explicit-parameter interface

    using TitanPCSAFT
    m = [1.2414, 1.0]
    sigma = [3.2992, 3.7039]
    epsilon = [89.223, 150.03]
    mass = [28.0134, 16.0425]
    kij = [0.0 0.03; 0.03 0.0]
    x = [0.2, 0.8]
    s = evaluate_state(90.0, 150000.0, x, m, sigma, epsilon, mass, kij, "liquid")
    p = evaluate_pressure(90.0, s.rho_mol_m3, x, m, sigma, epsilon, kij)
    b = bubble_point(110.0, x, m, sigma, epsilon, mass, kij)

Inputs use K, Pa, mol/m³, dimensionless mole fractions and segment counts, angstrom segment diameters, energy divided by Boltzmann's constant in K, and molar masses in g/mol. The explicitly supplied symmetric interaction matrix has a zero diagonal. Component order is preserved.

`evaluate_state` supports `stable`, `liquid` and `vapor`. It returns molar and mass densities, Z, residual Helmholtz energy and enthalpy in J/mol, residual entropy in J/(mol K), dimensionless natural log fugacity coefficients `lnphi`, residual chemical potentials `muskT_k`, packing fraction, pressure residual and root count.

`evaluate_pressure` evaluates a homogeneous state directly. Signed pressures and Z values can occur in unstable regions. The output includes a mechanical stability indicator. `bubble_point` returns coexistence pressure, vapor composition, both molar densities and convergence diagnostics. Both components must be supplied, including at a pure endpoint.

### Entropy convention

The supplied public values satisfy

    Hres - T*Sres = Ares + R*T*(Z-1)

within display rounding. Accordingly, `Sres_J_mol_K` and `Sres_Trho_J_mol_K` use the ideal reference at equal temperature and density. `Sres_TP_J_mol_K` adds `R*log(Z)` as in Gross and Sadowski A.47–A.48. `Gres_J_mol` uses the pressure reference of A.50.

The common interface uses R = 8.31446261815324 J/(mol K). All density conversions use the supplied Avogadro constant 6.0221413e23 mol⁻¹ and 1 angstrom³ = 1e-30 m³. Native wrappers preserve the separate Titan values kB = 1.3806488e-23 J/K and Rgas = 8.3144621 J/(mol K). Thus native pressures use kB times Avogadro's constant, while native dimensional energies use Rgas. One bar is 100000 Pa.

## Source-oriented interface

Every manifest wrapper takes one NamedTuple and ignores unrelated fields.

    q = (species=["N2","CH4"], x=[0.2,0.8],
         phase="liquid", T_K=90.0, P_Pa=150000.0)
    l = pcsaft_PT(q)
    r = pcsaft_rhoT(merge(q,(rho_kg_m3=l.rho,)))
    inverse = pcsaft_Prho(merge(q,(rho_kg_m3=l.rho,)))
    expansion = alphaV(q)
    heat = cpcv_ssound(q)
    props = extract_species_prop(q)
    cp = cp_solid((species=["HCN"],T_K=100.0))
    ideal = cp0_idealgas_joback((species=["C2H6"],T_K=95.0))
    diagram = binary_diagram((T_K=110.0,x_grid=[0.05,0.2,0.5,0.8]))

Native `rho` is kg/m³. `P`, `Psaft` and `P_Pa` are Pa. `ares` and `a_res` are J/mol. `muskT_k` is residual chemical potential divided by kT. `ln_phi_k` is the natural logarithm of the fugacity coefficient. All vector properties follow `species` order. Native phase strings also accept `L` and `V`. For density-specified states the phase label is validated without selecting another density.

### Database scope

The two original frozen database files are retained under `DATABASE_PCSAFT`. They contain N2, CH4 and their 0.0300 interaction. Their nitrogen parameters differ from the alternate nitrogen fit in Gross and Sadowski Table 2. The frozen Titan values are authoritative for the default named interface.

The optional `cordier2021=true` field includes a separately stored C2H6 row and its two interactions. These come directly from Cordier et al. page 4, including 30.0690 g/mol, m = 1.6114, sigma = 3.5245 angstrom, epsilon/k = 190.9926 K, k(N2,C2H6) = 0.07 and k(CH4,C2H6) = 0.00. The original ternary demo explicitly activates this supplement.

    tern = (species=["N2","CH4","C2H6"],x=[0.2,0.2,0.6],
            phase="liquid",T_K=90.0,P_Pa=150000.0,cordier2021=true)
    result = pcsaft_PT(tern)

For a custom database, provide `database_dir` with both original filenames. Use the supplied row format, with a 15-character name field and whitespace-separated values. Compact whitespace-separated rows with single-token names also work. A leading `#` disables a row. Masses are kg/mol. Interaction entries specify `kij = a + b*1e-4*T`. Duplicate unordered pairs and missing required pairs are errors. Every native query reads the selected database afresh, so `re_initialize` requires no cache invalidation. The extraction wrapper retains the source's undefined `-99` markers. The database reader itself exposes the actual association metadata.

`data/component_parameters.csv` and `data/binary_parameters.csv` retain the independent public protocol fixtures. They are used for validation and do not expand the named Titan database. The public propane and n-hexane parameters can be passed to the explicit functions. No parameters are inferred from names in those functions.

## Scientific inventory

| Source capability | Julia implementation and scope |
| --- | --- |
| `read_database_pcsaft`, `extract_species_prop` | Editable component and pair data, ordered extraction, association metadata, duplicate checks |
| Interaction construction in the three state routines | `interaction_parameters` and the native EOS model evaluate the symmetric temperature-dependent combining rule |
| `univ_cst` | All 42 universal coefficients, available as two 3 by 7 matrices |
| `P_pcsaft_eta`, `P_pcsaft_rho` | Shared hard-sphere, chain and first- and second-order dispersion model, pressure, dimensional Helmholtz energy and chemical potentials |
| `Zandmu_pcsaft_PT`, `pcsaft_PT` | Phase-selected density inversion, natural log fugacity and optional historical residual enthalpy ratio |
| `pcsaft_rhoT` | Direct pressure, chemical potentials, Helmholtz energy and fugacity |
| `Zandmu_pcsaft_Prho`, `pcsaft_Prho` | Inversion for temperature at specified pressure and mass density |
| `alphaV` | Isobaric volumetric thermal expansion in K⁻¹ |
| `cp0_idealgas_joback` | All active special fits and group-contribution polynomials |
| `cp_solid`, `intext_linear` | 181 experimental pairs, caloric conversion, interpolation, slope and optional general extrapolation |
| `cpcv_ssound` | Molar Cp and Cv, speed of sound, numerical compressibility and expansion |
| `resol_sys2x2` | Two-equation determinant solver |
| `pcsaft_demo` | Both binary phase examples, ternary liquid and its temperature round trip |
| `binary_N2CH4_demo` | Single bubble point, continued isotherm through `binary_diagram`, two-column files through `write_binary_diagram` |
| Gross and Sadowski Appendix B | Additional `alkane_parameters` correlation with explicit molar mass in g/mol |

The numerical EOS handles arbitrary component counts with complete nonassociating parameters. The common bubble solver is binary. The supplied Titan demonstration uses 110 K and a nitrogen grid from 0.0001 toward 0.999. Its original loop excludes the final grid node, yielding 2999 points for `N_N2=3000`. An explicit `x_grid` is used in full. Diagram failures return the successful prefix and the first failed index.

### Heat capacity correlations

The ideal-gas routine preserves the active code's empirical inputs. Nitrogen uses 16.8 J/(mol K), adjusted in the source against acoustic data near 77 K. Methane uses the line through (90.729,43.5) and (100,44.0). Ethane uses (90.36,2.6) and (100,4.60). Propane uses (89.49,-8.46700) and (200,20.542187). Temperatures in those pairs are K.

The remaining active Joback branches are `ethylphenol`, `octane`, `C4H10`, `benzene` or `C6H6`, `CH3CN` and `HCN`. The literal group coefficients and signs from the executable source are retained. The source does not enforce a fitted temperature range for these ideal-gas expressions. Extrapolation can be unphysical, including negative values. Disabled methane and ethane alternatives have not been activated.

The independent solid tables cover C4H10 (49 points, 12.73–268.14 K), C6H6 (39 points, 13–280 K), CH3CN (44 points, 20–235 K) and HCN (49 points, 79.79–266.57 K). The original temperature and capacity pairs are in `src/heat.jl`. Capacities are converted from cal/(mol K) with 4.184 J/cal. These ranges reproduce the tables even where their endpoints exceed a melting temperature mentioned in source comments. No phase transition model is added.

## Numerical decisions and corrections

The kernel uses the reduced Helmholtz formulation in Gross and Sadowski Appendix A. The contact function is factored as `(1+u)*(1+2u)/(1-eta)`, with `u=d_i*zeta2/(2*(1-eta))`. This preserves the squared denominator in A.7. The compressibility derivative and the dispersion terms use A.11 and A.24–A.31. Complex-step differentiation of the reduced energy holds molecular density fixed for independent composition derivatives and for caloric derivatives. This retains the explicit chain logarithm present in Cordier's code and missing from the printed A.35.

The pressure solver searches for positive-slope intervals, refines spinodals and uses safeguarded Newton iterations. Vapor selects the lowest admissible density and liquid the highest. A single root serves both labels. Stable selects the lowest molar Gibbs energy among homogeneous roots at the specified composition. This selection does not constitute a multicomponent phase-stability or flash calculation.

The temperature solver brackets around the source's 273 K start and re-evaluates interactions at each temperature. This corrects two source defects, use of the output temperature before assignment and inconsistent scaling of the pressure derivative in the Newton update.

The historical `pcsaft_PT.hressRT` differences dimensional Helmholtz energies at fixed pressure using a relative temperature step of 1e-4 with frozen interactions. This differs from the thermodynamic definition in A.46 and Cordier equation 11. The native result preserves the original calculation. `hressRT_A46` and `Hres_J_mol` report the corrected fixed-density result. `hressRT_converged` separately identifies any failure of the historical optional calculation.

`cpcv_ssound` retains the source's 1e-3 finite differences, mole-weighted ideal heat capacity and arithmetic mean of component molar masses for native Cp and speed. `Cp_weighted` and `ssound_weighted` provide the independent correction using the mole-fraction-weighted molar mass. `alphaV` retains its original 1e-4 isobaric density difference. The interpolation helper accepts the maximum tabulated temperature and rejects duplicate abscissae, correcting the source endpoint test.

The bubble calculation solves the same two fugacity equalities as the Fortran demonstration. Log vapor density and log mole ratio keep iterates positive. Pressure is obtained from the vapor EOS and the liquid density is solved on its dense branch. Line search, spinodal checks and a density-separation test guard against the trivial equal-phase solution. Pure endpoints use the active component equation alone. Near critical coalescence, an extremely small phase separation or an inaccessible branch can produce a reported failure. No external saturation correlation is used.

### Invalid states and omissions

Finite positive T, pressure inputs, density inputs and component parameters are required. Mole fractions must be nonnegative and normalized within 1e-10. Small rounding discrepancies are normalized. The source's inconsistent warning-only normalization behavior is replaced by validation. Packing fractions above pi/(3 sqrt(2)) are rejected. Invalid arguments and unsuccessful homogeneous inversions raise descriptive exceptions. Bubble failures return `converged=false`. Direct pressure remains evaluable at nonpositive Z, while the corresponding log-fugacity wrapper marks failure.

The incomplete `association_terms` implementation is unsupported. Its source stops before producing the declared corrections and its calls were disabled. No association, polar term, parameter fitting, general flash, or liquid-liquid equilibrium algorithm has been added. Database rows marked associating are rejected for EOS use.

The paper's alternative fitted fluids, polymer examples, and the alkanofer study's diffusion, molecular dynamics, ice, clathrate, convection and crust models are contextual references outside the supplied executable Titan routines. They are not silently incorporated into the EOS. The source README's optional plotting notebook, experimental comparison directory, Dockerfile and precomputed diagram examples were absent from the packet.

Fortran-specific compiler flags, numerical environment printouts, diagnostic call paths, allocation-status routines, ANSI display styles, FOUL number formatting, conditional helpers and timers are omitted. Julia exceptions, typed numeric values, and ordinary file output replace those dependencies. Results contain no runtime timestamp or colored console initialization.

## Review and validation

The frozen project was reviewed by reasoning without shell, compiler or evaluator access. The supplied public reference columns were checked against the residual-energy identity to select the entropy convention. The close-packing conversion, zero-density limit, contact-factor algebra, interaction symmetry, explicit chain composition derivative, thermal derivative constraint, phase ordering and native table endpoints were reviewed.

`test/runtests.jl` contains executable checks for all 20 supplied public states, pressure inversion, Gibbs and fugacity identities, density derivatives, native examples, interpolation, input errors and binary equilibrium. `test/public.csv` combines the supplied case inputs and reported numerical reference columns in SI units for these tests only. No reference results are read by the scientific implementation. Compilation and numerical test outcomes remain unverified at submission time.