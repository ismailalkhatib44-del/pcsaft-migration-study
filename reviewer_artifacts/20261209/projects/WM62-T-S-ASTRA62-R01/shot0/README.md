# TitanPCSAFT

A self-contained Julia migration of Daniel Cordier's Titan PC-SAFT implementation. It includes the nonassociating equation of state, phase-specific inversions, residual properties, caloric correlations, acoustic and expansion calculations, and binary liquid-vapor equilibrium.

The interoperability manifest is `submission.toml`. The entry file is `src/TitanPCSAFT.jl`, defining `TitanPCSAFT`. `capabilities.toml` describes the source-compatible interfaces individually.

Julia 1.6 or later is targeted. The implementation uses Julia Base only. Tests use the `Test` standard library.

## Quick start

From the project directory run `julia --project=.` and enter

    using TitanPCSAFT

    x = [0.2, 0.8]
    m = [1.2414, 1.0]
    sigma = [3.2992, 3.7039]
    energy = [89.223, 150.030]
    mass = [28.0134, 16.0425]
    kij = [0.0 0.030; 0.030 0.0]

    liquid = evaluate_state(90.0, 150000.0, x, m, sigma,
                            energy, mass, kij, "liquid")
    vapor = evaluate_state(90.0, 150000.0, x, m, sigma,
                           energy, mass, kij, "vapor")

    if liquid.converged
        pressure = evaluate_pressure(90.0, liquid.rho_mol_m3,
                                     x, m, sigma, energy, kij)
    end

    bubble = bubble_point(110.0, x, m, sigma, energy, mass, kij)

The named-species interface reproduces the source conventions.

    q = (species=["N2","CH4"], x=[0.2,0.8],
         phase="liquid", T_K=90.0, P_Pa=150000.0)

    s = pcsaft_PT(q)
    expansion = alphaV(q)
    heat = cpcv_ssound(q)
    if s.converged
        fixed = merge(q, (rho_kg_m3=s.rho,))
        direct = pcsaft_rhoT(fixed)
        inverse = pcsaft_Prho(fixed)
        residual = residual_properties(fixed)
    end

    solid = cp_solid((species=["C6H6"], T_K=90.0))
    ideal = cp0_idealgas_joback((species=["C2H6"], T_K=100.0))
    examples = pcsaft_demo((;))

    point = binary_N2CH4_demo((T_K=110.0, x=[0.2,0.8]))
    curve = binary_diagram((T_K=110.0, grid=collect(0.01:0.01:0.99)))
    if curve.converged
        write_diagram((diagram=curve, output_dir=".", overwrite=false))
    end

The default `binary_N2CH4_demo((;))` requests the original 2999-point sweep. Supplying `x` instead requests a single equilibrium point. `binary_diagram` accepts a custom grid, temperature, species pair or database. Its `point_converged` vector identifies unsuccessful rows. Export requires a complete diagram.

Run the supplied checks with `julia --project=. test/runtests.jl`.

## Common interfaces and units

All component vectors and matrix indices follow the input order. The explicit-parameter interfaces do not perform a database lookup. A pure fluid uses one-element vectors and a 1 by 1 zero matrix.

`evaluate_state(T_K,P_Pa,x,m,sigma_A,epsilon_K,molar_mass_g_mol,kij,phase)` takes kelvin, pascal, mole fractions, segment numbers, segment diameters in angstrom, segment energy divided by Boltzmann's constant in kelvin, molar masses in g/mol and dimensionless symmetric interaction parameters. Supported phases are `"stable"`, `"liquid"` and `"vapor"`.

| Returned field | Meaning and units |
|---|---|
| `rho_mol_m3` | Molar density, mol/m³ |
| `rho_kg_m3` | Mass density, kg/m³ |
| `P_Pa`, `T_K` | Calculated pressure in Pa and temperature in K |
| `Z`, `eta` | Total compressibility factor and packing fraction |
| `Ares_J_mol` | Residual molar Helmholtz energy, J/mol |
| `Hres_J_mol` | Residual molar enthalpy, J/mol |
| `Sres_J_mol_K` | Residual entropy relative to an ideal gas at the same temperature and density, J/(mol K) |
| `Sres_PT_J_mol_K` | Residual entropy at the same temperature and pressure, J/(mol K) |
| `Gres_J_mol` | Residual Gibbs energy at the same temperature and pressure, J/mol |
| `lnphi` | Natural logarithms of fugacity coefficients |
| `muskT_k` | Residual chemical potentials divided by kT |
| `ares_reduced`, `hres_RT` | Dimensionless residual Helmholtz energy and enthalpy |
| `dares_dT` | Fixed-density derivative of reduced residual Helmholtz energy, K⁻¹ |
| `converged` | Boolean calculation status |

`evaluate_pressure(T_K,rho_mol_m3,x,m,sigma_A,epsilon_K,kij)` returns `P_Pa`, `Z`, `Ares_J_mol`, `eta` and `converged`. This is the direct homogeneous EOS, including mechanically unstable regions and negative calculated pressures where the mathematical expression remains defined.

`bubble_point(T_K,x_liquid,m,sigma_A,epsilon_K,molar_mass_g_mol,kij)` requires two components and returns `P_Pa`, `y_vapor`, `rho_liquid_mol_m3`, `rho_vapor_mol_m3`, `iterations`, `residual` and `converged`. The residual measures the maximum absolute log fugacity mismatch among present components.

The common interfaces use R = 8.31446261815324 J/(mol K), Avogadro's constant 6.02214076 × 10²³ mol⁻¹, and 1 Å³ = 10⁻³⁰ m³. The native wrappers retain the source's separately rounded constants, Navo = 6.0221413 × 10²³ mol⁻¹, kB = 1.3806488 × 10⁻²³ J/K and R_gas = 8.3144621 J/(mol K). Native pressure uses kB times Navo. The source bar is 100000 Pa.

## Scientific implementation

The EOS follows Gross and Sadowski (2001), *Industrial & Engineering Chemistry Research* 40, 1244–1260, DOI 10.1021/ie0003887, particularly Table 1 and Appendix A. The original Titan code is credited to Daniel Cordier. Its documentation requests citation of Cordier et al. (2021), *Vertical compositional variations of liquid hydrocarbons in Titan's alkanofers*, or Cordier et al. (2017), DOI 10.1038/s41550-017-0102.

The hard-chain and second-order dispersion contributions share one implementation for mass-density, molar-density and packing-fraction inputs. The temperature-dependent effective diameters, arithmetic diameter combination, geometric energy combination and full double sums are retained. The hard-sphere contact expression uses Appendix A.7's squared second denominator. C1 is the reciprocal compressibility expression. Both choices agree with the supplied Fortran.

The EOS uses an algebraic rearrangement of the moment ratios to avoid zero-density divisions. It evaluates the polynomial integrals and their density derivatives together. Chemical potentials use independent composition derivatives at fixed molar density, followed by the A.33 projection. Differentiating the complete hard-chain energy retains the direct `-(m_k-1) log(g_kk)` contribution that the Fortran author identified as missing from printed A.35. Complex-step differentiation avoids finite-difference cancellation in these first derivatives.

For reduced Helmholtz energy `a` and its fixed-density derivative `a_T`, the common outputs follow

    Ares = R*T*a
    Hres = R*T*(-T*a_T + Z - 1)
    Sres_volume = R*(-a - T*a_T)
    Sres_PT = Sres_volume + R*log(Z)
    Gres = R*T*(a + Z - 1 - log(Z))

The same-volume convention for `Sres_J_mol_K` follows the supplied public observations. For example, the fourth observation gives approximately −2.72 J/(mol K) from `(Hres-Ares-RT*(Z-1))/T`. Appendix A.47 supplies the conversion to the pressure reference. The public displayed compressibility quantity is `Z-1`. The interface returns total `Z`.

### Roots and failure behavior

At fixed temperature and composition, the solver locates pressure turning points using the dimensionless pressure derivative. It brackets roots on increasing portions of the isotherm with packing fraction bounded by π/(3√2). It uses safeguarded Newton steps and bisection. Vapor selects the least dense increasing root, liquid the densest, and stable the root minimizing the homogeneous molar Gibbs energy. With only one admissible root, either phase selector returns it. Stable does not perform a multiphase flash or a global composition stability analysis.

The bubble solver imposes equal pressure by inverting the liquid branch at the trial vapor pressure. A damped two-variable Newton iteration solves the component log fugacity equations using log vapor density and log composition ratio. It checks distinct phase densities, positive slopes and the low-density vapor branch. Pure endpoints use the present component's saturation equation. Continuation reuses the previous solution when constructing diagrams.

The search is numerical. Extremely close spinodals, critical coalescence, unusual parameter sets and multiple nonstandard phase loops can defeat branch identification or bubble initialization. There is no claim of exhaustive phase enumeration. The temperature inversion searches near the source's 273 K initial value and assumes an increasing pressure crossing. Its result can be ambiguous on a nonmonotonic isochore.

Invalid inputs raise `ArgumentError` or `DomainError`. These include nonpositive independent temperatures, pressures and densities, unsupported species or interactions, inconsistent dimensions, asymmetric matrices, invalid packing and invalid mole fractions. Compositions must sum to unity within 1e-10 and are normalized only within that tolerance. Unlike the inconsistent source checks, negative fractions and substantially under-normalized compositions are rejected.

Missing numerical roots return `converged=false` and a reason. Failed common state and bubble calculations contain NaN placeholders. The direct native pressure kernels permit nonpositive computed pressure. `pcsaft_rhoT` reports failure for real log fugacity if Z is nonpositive while retaining the pressure and chemical potentials. Inspect `converged` before consuming numerical outputs.

## Source capability inventory

| Source capability | Julia interface and disposition |
|---|---|
| `read_database_pcsaft`, `extract_species_prop` | Text database loading, unordered duplicate-pair detection and independent property extraction retained. |
| Interaction assembly in the three state routines | `interaction_parameters` preserves the linear temperature correlation and mandatory unlike-pair entries. |
| `univ_cst` | All 42 universal coefficients retained. |
| `P_pcsaft_rho`, `P_pcsaft_eta` | Shared EOS with source mass units and optional explicit `k_ij`. |
| `Zandmu_pcsaft_PT`, `pcsaft_PT` | Bounded phase-root solution, residual chemical potentials, fugacity and optional source enthalpy output. |
| `pcsaft_rhoT` | Direct pressure, reduced chemical potential, fugacity and dimensional Helmholtz energy. |
| `Zandmu_pcsaft_Prho`, `pcsaft_Prho` | Temperature inversion with corrected residual handling and interaction evaluation. |
| `alphaV` | Original relative temperature perturbation of 1e-4 at constant pressure. |
| `cp_solid`, `intext_linear` | Four complete experimental tables, interpolation, generic extrapolation and derivative outputs. |
| `cp0_idealgas_joback` | All active source ideal-gas branches, independently callable. |
| `cpcv_ssound` | Original 1e-3 finite-difference heat capacities and sound speed, with additional mass-weighted alternatives. |
| `pcsaft_demo` | Binary liquid and vapor states and reconstructed ternary temperature round trip. |
| `binary_N2CH4_demo`, `resol_sys2x2` | Single bubble point, continued isotherm, two-column output and linear solve. |
| `association_terms` | Unsupported unfinished code. The source disables its calls and stops without producing the association outputs. |
| `utils_dc`, `foul`, Makefile | Fortran display, compiler reporting, timer, allocation, formatting and build infrastructure omitted. Julia supplies the necessary runtime facilities. |

The common homogeneous and fixed-density interfaces additionally accept arbitrary explicit nonassociating component parameters. The underlying EOS supports more than two components. The binary equilibrium interface is restricted to two.

### Database scope

The two files in `DATABASE_PCSAFT` retain the supplied frozen database rows and references. They contain N2 and CH4 and the constant interaction 0.0300. The N2 row uses m = 1.2414, sigma = 3.2992 Å and epsilon/k = 89.223 K. The different nitrogen fit in Gross and Sadowski Table 2 is not substituted.

`read_database_pcsaft((;))` returns the two original records and one interaction record. To use the paper's documented ternary example, request

    db = read_database_pcsaft((cordier2021=true,))
    q3 = (species=["N2","CH4","C2H6"], x=[0.2,0.2,0.6],
          T_K=90.0, P_Pa=150000.0, phase="liquid", database=db)
    ternary = pcsaft_PT(q3)

Cordier et al. (2021), page 4, supplies the additional C2H6 molar mass 30.0690 g/mol, m = 1.6114, sigma = 3.5245 Å, epsilon/k = 190.9926 K, k(N2,C2H6) = 0.07 and k(CH4,C2H6) = 0.00. This opt-in supplement is used by `pcsaft_demo`. The default source database remains unchanged.

Named wrappers accept optional `database`, `database_dir`, `component_file`, `interaction_file` and `cordier2021` fields. A supplied database object avoids rereading files. Without one, files are read on demand so the Fortran `re_initialize` flag is unnecessary.

Rows use whitespace-separated compound names without embedded spaces, molar mass in kg/mol, m, sigma in angstrom, epsilon/k in K, optional association flag, energy, volume and a trailing reference. Interaction rows contain two names, a, b and reference text. Lines beginning with `#` are comments. New nonassociating components need explicit entries for each unlike pair, even when the intended interaction is zero. The original fixed-column layout is accepted for the supplied rows. The parser also accepts ordinary whitespace-separated extensions. Association metadata are read explicitly. Nonzero association flags are rejected by the EOS.

The supplied protocol's propane and n-hexane parameterizations and zero-interaction test conventions are retained in `test/runtests.jl` and `test/public.csv`. These are explicit-parameter validation fixtures. They do not silently enlarge the Titan database. The other paper tables describe literature applications and alternative parameterizations. The migration does not import them into the source database or infer unspecified interactions.

### Caloric correlations and intentional differences

The native `pcsaft_PT.hressRT` reproduces the Fortran difference of dimensional residual Helmholtz energies along the fixed-pressure path, holding the central interaction matrix fixed. That calculation differs from the reduced-energy derivative at fixed density in Gross and Sadowski A.46 and Cordier et al. (2021) equation 11. The corrected dimensionless result is `hres_RT_corrected`. The common interface uses the corrected definition. `residual_properties` exposes the full corrected calculation at named-species mass density.

The original pressure-density inversion evaluated the interaction with an uninitialized output temperature and divided the pressure derivative by temperature while forming a pressure-normalized residual. Both problems are corrected in the Julia inversion.

`cpcv_ssound` preserves its original unweighted mean of species molar masses in the Cp-Cv increment. The extra `Cp_mole_weighted` and `ssound_mole_weighted` fields correct that mean using composition. Density conversion throughout the EOS always uses the actual mole-weighted molar mass. Native heat capacity differences use dimensional residual Helmholtz energy at constant mass density. Unphysical heat-capacity fits may give unusual values. Invalid acoustic square roots report failure.

`cp0_idealgas_joback` retains the original active fits exactly, including the nitrogen value 16.8 J/(mol K) selected in the source to reproduce an acoustic measurement. CH4 uses the two anchors 90.729 K and 100 K, C2H6 uses 90.36 K and 100 K, and C3H8 uses 89.49 K and 200 K. The linear formulas continue outside their anchors as in the code. Their extrapolations, including possible negative results, have no independent validation here. The other supported names are ethylphenol, octane, C4H10, benzene, C6H6, CH3CN and HCN. Group signs, including the differing aromatic terms in the ethylphenol and benzene cases, follow the executable source. Commented alternatives for methane and ethane are omitted.

The solid tables contain 49 butane, 39 benzene, 44 acetonitrile and 49 hydrogen cyanide values. Their original cal/(mol K) data are multiplied by 4.184. The respective inclusive ranges are 12.73–268.14, 13–280, 20–235 and 79.79–266.57 K. Benzene data are credited in the source to Oliver et al. (1948), acetonitrile to Putnam et al. (1965), and HCN to Giauque and Ruehrwein. The source tables extend through some transitions. No entries are smoothed, clipped or reassigned. The accidental final-knot rejection in `intext_linear` is corrected. Extrapolation is available only in the generic helper, with a returned flag.

The independent ideal and solid correlations are callable even when their compounds have no EOS database row. No replacement heat correlations are introduced for unsupported compounds.

### Scope exclusions

The supplied implementation contains no active hydrogen-bonding, multipole, electrolyte or association model. It also contains no general flash, liquid-liquid equilibrium, solubility or transport solver. The alkanofer paper's vertical diffusion, geothermal, clathrate and molecular-dynamics studies are applications of PC-SAFT outside the supplied program. The paper's figures, experimental comparison files, plotting notebook and Docker assets were not supplied as executable project inputs. None are required at runtime.

## Self-review and verification status

This submission was prepared without execution or compiler feedback. The included tests are unrun. The reasoning review checked the Table 1 coefficient ordering, hard-sphere moment rearrangement, reciprocal C1, the derivative of the contact logarithm, the independent-composition chemical-potential projection, the two entropy references, SI and source density conversions, the native caloric stencils and solid-table lengths. The tests cover the 20 supplied rounded public observations, thermodynamic identities, pressure and temperature round trips, branch distinction, component reversal, fugacity equality, interpolation boundaries and invalid inputs.

The public observations were transcribed into `test/public.csv` with temperatures and pressures converted to SI. They are used exclusively by the tests. No reference result or case identifier is accessed by the implementation.

The submission manifest is `submission.toml`, the source-capability manifest is `capabilities.toml`, and the loadable entry is `src/TitanPCSAFT.jl`.