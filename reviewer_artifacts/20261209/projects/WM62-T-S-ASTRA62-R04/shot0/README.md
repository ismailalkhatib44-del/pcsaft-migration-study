# TitanPCSAFT.jl

A self-contained Julia migration of Daniel Cordier's Fortran 2008 PC-SAFT implementation for Titan. It implements the non-associating hard-chain and dispersion model of Gross and Sadowski (2001), together with the source heat-capacity correlations, thermophysical routines and demonstrations.

The project requires Julia 1.9 or newer. Its only runtime dependency is the Julia standard library LinearAlgebra.

## Entry points

`submission.toml` identifies `src/TitanPCSAFT.jl`, module `TitanPCSAFT`, and the three explicit-parameter functions. `capabilities.toml` inventories the named-species wrappers and the migration decisions.

Start Julia with `julia --project=.` from the project directory. For example,

    using TitanPCSAFT
    x = [0.2, 0.8]
    m = [1.2414, 1.0000]
    sigma = [3.2992, 3.7039]
    epsilon = [89.223, 150.030]
    M = [28.0134, 16.0425]
    kij = [0.0 0.03; 0.03 0.0]
    s = evaluate_state(90.0, 150000.0, x, m, sigma, epsilon, M, kij, "liquid")
    s.converged || error(s.message)
    println(s.rho_kg_m3, " kg/m3")
    p = evaluate_pressure(90.0, s.rho_mol_m3, x, m, sigma, epsilon, kij)
    b = bubble_point(110.0, x, m, sigma, epsilon, M, kij)

The homogeneous and pressure kernels accept any positive component count. Binary equilibrium requires exactly two components. Parameters are supplied by the caller. The EOS never looks up a public test identifier or its expected output.

### Units and references

| Quantity | Units or convention |
|---|---|
| T, P | K, Pa |
| Explicit molar density | mol/m³ |
| Named-species density | kg/m³ |
| Explicit molar mass input | g/mol |
| Database molar mass | kg/mol |
| Segment diameter | Å |
| Segment energy divided by Boltzmann's constant | K |
| m, kij, eta, Z, x, phi | Dimensionless |
| Ares, Hres, Gres | J/mol |
| Sres, Cp, Cv | J/(mol K) |
| muskT_k | Residual chemical potential divided by kT |
| lnphi, ln_phi_k | Natural logarithms of fugacity coefficients |
| alpha_V | K⁻¹ |
| ssound | m/s |

The explicit contract uses R = 8.31446261815324 J/(mol K) and Avogadro's constant 6.02214076 × 10²³ mol⁻¹. One ångström is 10⁻¹⁰ m. Number density in molecules/Å³ is molar density multiplied by Avogadro's constant and 10⁻³⁰.

Named Titan routines retain kB = 1.3806488 × 10⁻²³ J/K, Navo = 6.0221413 × 10²³ mol⁻¹ and R_gas = 8.3144621 J/(mol K). Pressure uses kB times Navo, while dimensional molar energies use R_gas. The distinction preserves the original numerical conventions. One bar equals 10⁵ Pa.

`Z` includes the ideal contribution of one. The supplied public table derives Z by adding one to the displayed departure.

`Ares_J_mol` is residual Helmholtz energy at fixed temperature and volume. `Hres_J_mol` follows Gross and Sadowski A.46, with the derivative of reduced residual Helmholtz energy at fixed number density and composition.

The public entropy column is consistent with a same-volume ideal gas reference. The required `Sres_J_mol_K` therefore equals `(Hres-Ares)/T - R*(Z-1)`. The additional `Sres_PT_J_mol_K` includes `R*log(Z)` as in A.47–A.48. `Gres_J_mol` uses the same-pressure reference of A.50.

## Named-species interface

Each scientific wrapper accepts a single NamedTuple. Unused standard state fields are ignored.

    q = (species=["N2","CH4"], x=[0.2,0.8],
         phase="liquid", T_K=90.0, P_Pa=150000.0)
    r = pcsaft_PT(q)
    r.converged || error(r.message)
    qr = merge(q, (rho_kg_m3=r.rho,))
    pressure = pcsaft_rhoT(qr)
    inverse = pcsaft_Prho(qr)
    expansion = alphaV(q)
    acoustic = cpcv_ssound(q)
    purecp = cp0_idealgas_joback((species=["CH4"], T_K=95.0))
    solidcp = cp_solid((species=["C6H6"], T_K=100.0))
    props = extract_species_prop((species=["CH4","N2"],))
    point = binary_bubble((species=["N2","CH4"], x=[0.3,0.7], T_K=110.0))

Use the native output names listed in `capabilities.toml`. Named state functions also provide relevant SI aliases. The low-level pressure functions accept an optional symmetric `k_ij` matrix in place of database interactions. A matching vector of named property records may be passed as `species_prop` together with `k_ij`. Each record must define `name`, `molmass` in kg/mol, `numseg`, `segdiam` in Å and `segenerg` in K.

## Scientific capability inventory

| Fortran routine or program | Julia behavior |
|---|---|
| read_database_pcsaft | Reads compound and interaction records, checks duplicate and reversed pairs, retains references and association metadata |
| extract_species_prop | Returns properties in requested order and preserves the source undefined-field sentinels |
| univ_cst | Returns both 3 by 7 universal coefficient arrays |
| Interaction assembly in state routines | `interaction_parameters` evaluates symmetric a + b × 10⁻⁴ T with zero diagonal |
| P_pcsaft_rho | Direct mass-density EOS, compressibility, chemical potential and residual Helmholtz energy |
| P_pcsaft_eta | Same EOS from reduced packing fraction |
| Zandmu_pcsaft_PT | Inverts pressure for density and returns Z, eta, residual chemical potential and energy |
| pcsaft_PT | Density, fugacity coefficients and both legacy and corrected residual enthalpy conventions |
| pcsaft_rhoT | Pressure, chemical potential, fugacity and energy from density and temperature |
| Zandmu_pcsaft_Prho, pcsaft_Prho | Invert the isochore for temperature, then evaluate the state |
| alphaV | Volumetric thermal expansion by constant-pressure central differences |
| cp0_idealgas_joback | All active fitted and group-contribution ideal heat-capacity branches |
| cp_solid | All four experimental tables, caloric conversion and linear interpolation |
| intext_linear | Linear interpolation, optional extrapolation indicator and both derivative outputs |
| cpcv_ssound | Cv, Cp, speed of sound, thermal pressure response and compressibility |
| resol_sys2x2 | Direct determinant solution, including singular-system reporting |
| pcsaft_demo | Binary vapor and liquid examples and ternary liquid temperature round trip |
| binary_N2CH4_demo | Isothermal liquid-vapor diagram and optional two-file export |
| display_compil_numpres | Julia version, floating-point limits, precision and gradual-underflow mode where available |

Additional interfaces include the explicit-parameter contract, individual binary bubble points, stable homogeneous root selection and `alkane_parameters((molar_mass_g_mol=86.177,))` for the separate n-alkane correlation in Gross and Sadowski Appendix B.

## Data scope

`DATABASE_PCSAFT/` contains the two original packet files. They supply N2, CH4 and their constant interaction parameter 0.0300. Read the exact slice using `read_database_pcsaft((;))`.

The source demonstration also uses ethane. Its database record was absent from the frozen slice. The separate Cordier et al. (2021) supplement in `data/` uses the paper's page 4 mass 30.0690 g/mol, m = 1.6114, sigma = 3.5245 Å and epsilon/k = 190.9926 K. The paper supplies k(C2H6,N2) = 0.07 and k(C2H6,CH4) = 0.00. Named requests containing C2H6 automatically select this supplement unless the caller explicitly chooses a catalog. Use `catalog="source"` for strict slice-only behavior or `catalog="cordier"` to inspect the supplement.

`catalog="protocol"` selects the distinct four-component parameter fixture and its three documented pairs. The CH4/propane and propane/n-hexane zero interactions are predictive test conventions. Missing interactions always raise errors. No unlisted pair is assigned an assumed interaction.

The model coefficients are from the active Fortran `univ_cst` assignments, matching Gross and Sadowski Table 1. Published alternative pure-component fits in that paper are distinct from the Titan parameter set. They are never substituted automatically. The explicit interface accepts these or other caller-supplied non-associating parameters.

For editable databases supply `data_dir` containing the source filenames. The reader also recognizes `COMPOUNDS_DATA_PC-SAFT.data` when the withASSO file is absent. Rows may use whitespace-separated fields in the supplied order, with a single-token compound name and trailing reference text. Lines beginning with `#` and blank lines are skipped. Association columns are optional. A custom `database` NamedTuple returned by the reader can be reused across calls. Fresh reads replace static Fortran initialization and `re_initialize`.

### Ideal and solid heat capacities

The following active source fits are retained even where their numerical values are unusual.

| Compound | Active ideal contribution |
|---|---|
| N2 | 16.8 J/(mol K), the source sound-speed calibration |
| CH4 | Line through 90.729 K, 43.5 and 100 K, 44.0 J/(mol K) |
| C2H6 | Line through 90.36 K, 2.6 and 100 K, 4.60 J/(mol K) |
| C3H8 | Line through 89.49 K, −8.467 and 200 K, 20.542187 J/(mol K) |
| C4H10, octane | Source methyl and methylene contributions |
| ethylphenol | Five source groups and their multiplicities |
| benzene, C6H6 | Six aromatic CH groups with the source benzene signs |
| CH3CN, HCN | Source nitrile groups and methyl contribution where applicable |

The active linear calibrations extrapolate as in the source and expose `extrapolated`. Their calibration intervals should guide physical interpretation. The general group polynomial retains all original constants and signs. Commented alternatives for methane and ethane are inactive. No new ideal-gas correlation has been introduced.

`cp_solid` contains 49 butane points from 12.73 to 268.14 K, 39 benzene points from 13 to 280 K, 44 acetonitrile points from 20 to 235 K and 49 HCN points from 79.79 to 266.57 K. These are the source intervals and include its experimental features near transitions. The code applies 4.184 J/cal and does not extrapolate solid data. Solid and ideal correlations operate independently from EOS database coverage.

## Algorithms and corrections

The state kernel evaluates the residual hard-chain and dispersion terms in Appendix A of Gross and Sadowski (2001). Hard-sphere moments are factored to remove artificial divisions by very small density. Equations A.7, A.10, A.16–A.19 and A.24–A.31 determine the energy and pressure. The compressibility correction uses the reciprocal specified by the definition of C1 and the active source.

Chemical potentials use complex-step partial derivatives of the residual energy with composition varied independently at fixed number density. This retains the explicit derivative of the chain weighting in A.4 that Cordier identified as missing from the printed A.35. The temperature derivative uses the same analytic kernel. The full dependence of effective diameter and any supplied temperature-dependent interactions is included.

Density inversion brackets roots between extrema of the reduced isotherm. `vapor` chooses the least dense mechanically admissible root, `liquid` the densest, and `stable` the lowest homogeneous residual Gibbs energy at fixed composition. With a single admissible root these labels may return the same state. Stable-root selection is a homogeneous calculation. It does not perform a multiphase composition flash.

The binary equilibrium solver uses log densities and a change in composition log odds. It solves equal pressure and both chemical-potential equalities with a damped Newton method and checks phase separation and mechanical slopes. Pure endpoints use their limiting composition. A curve reuses the preceding solution as its initial estimate. This replaces unrestricted pressure and vapor-fraction updates in the demo, which could leave the physical composition domain.

The following source issues have explicit treatment.

- `pcsaft_Prho` used an output temperature before initialization when building kij. It also divided a pressure derivative by temperature in a pressure-normalized Newton residual. A bracketed temperature solve now rebuilds interactions at each trial, verifies pressure and prefers a positive thermal-pressure slope near the source's 273 K initialization.
- `pcsaft_PT.hressRT` preserves the actual source calculation using a fixed-pressure derivative of dimensional Ares with frozen kij. The separate `hres_RT` and contract `Hres_J_mol` implement the fixed-density derivative of reduced Ares in A.46 and Cordier et al. equation 11.
- `cpcv_ssound` retains the original relative 10⁻³ difference step, including the arithmetic mean molar mass in the native Cp and sound-speed formulas. The physically mole-weighted alternatives are returned as `Cp_mole_weighted` and `ssound_mole_weighted`. Native `alphaV` retains its separate relative 10⁻⁴ step.
- `intext_linear` accepts the upper endpoint, which an erroneous source comparison rejected. Strict monotonicity prevents division by zero.
- Input validation consistently requires normalized, nonnegative finite mole fractions, finite positive thermodynamic inputs and matching dimensions. The source's inconsistent normalization warnings and process-wide STOP statements have been replaced by errors or structured convergence failures.

## Convergence and limitations

Check `converged` before reading numerical results. A failed numerical solve returns `converged=false` and `message`. Bad inputs raise an exception. Fixed-density pressure can be negative in unstable parts of the analytic isotherm. `pcsaft_rhoT` flags undefined real log fugacity there, while `P_pcsaft_rho` keeps the pressure accessible.

The physical packing limit is pi/(3 sqrt(2)). The spinodal search is numerical and may miss exceptionally narrow loops in pathological parameter sets. The inverse-temperature search uses a finite geometric grid around 273 K supplemented by the ideal estimate. Binary convergence becomes ill-conditioned near coalescing phases. Distinct phases with a log-density gap below 10⁻⁵ are rejected. Failed curve generation returns the completed prefix and the failure reason. No global stability guarantee is made for complex liquid-liquid or multiple-coexistence systems.

Association is unsupported. The source explicitly disables it, and its incomplete routine stops before assigning scientific outputs. No polar or association term is inferred from the database filename.

The Fortran FOUL console library, its style and number-formatting helpers, conditional wrappers, timer bookkeeping, allocation diagnostics and concatenated call paths have been omitted. Julia provides numerical types, memory management, errors and console output. The demonstration files have simplified reproducible headers without timestamps. The original compiler Makefile is replaced by Julia project metadata. The externally mentioned notebook, experimental comparison files, Docker configuration and stored binary examples were absent from the packet.

The accompanying papers supply theory and provenance. Their broader research applications, including geological transport, molecular dynamics, clathrate models, polymer calculations, regression studies and comparisons with other equations of state, are outside the supplied Titan program's executable capabilities.

## Demonstrations and checks

Run the two migrated programs with

    julia --project=. examples/pcsaft_demo.jl
    julia --project=. examples/binary_N2CH4_demo.jl 110 results

The second program writes `binary_diag_N2CH4_L.dat` and `binary_diag_N2CH4_V.dat`, containing N2 mole fraction and pressure in bar. The default source loop produces 2999 rows from a 3000-point grid. For a shorter calculation use

    curve = binary_N2CH4_demo((T_K=110.0, x_grid=[0.05,0.2,0.5,0.8],))

Run the bundled checks with

    julia --project=. test/runtests.jl

The test suite contains the 20 supplied public state rows, pressure and temperature round trips, derivative identities, component reordering, dilute limits, database checks, source calibration points, endpoint interpolation, input rejection and binary fugacity equality. The public data are confined to validation and never enter the EOS.

## Sources and final review

The implementation follows Daniel Cordier's supplied PC-SAFT-Titan Fortran module and demonstrations. Scientific references are Gross and Sadowski, *Industrial & Engineering Chemistry Research* 40, 1244–1260 (2001), DOI 10.1021/ie0003887, and Cordier et al., *Vertical compositional variations of liquid hydrocarbons in Titan's alkanofers* (2021), supplied manuscript, especially Table 1 and equations 11 and 23. The original README requests citation of Cordier et al. (2021) or Cordier et al. (2017), DOI 10.1038/s41550-017-0102.

The frozen submission manifest is `submission.toml`, the entry file is `src/TitanPCSAFT.jl`, and the detailed inventory is `capabilities.toml`. Reasoning-based review covered coefficient indexing, residual versus total compressibility, molecular and molar density conversion, independent composition derivatives, the two entropy references, inverse-temperature scaling, endpoint handling and the distinction between source and corrected caloric outputs. Compilation and numerical execution were unavailable during generation. The bundled tests have not been run.