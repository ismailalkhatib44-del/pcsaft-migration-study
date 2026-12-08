# TitanPCSAFT

A Julia migration of Daniel Cordier's PC-SAFT-Titan Fortran implementation for nonassociating fluids. It uses only Julia standard libraries. Julia 1.8 or newer is intended.

The discovery manifest is `submission.toml`. Its entry file is `src/TitanPCSAFT.jl`. The source capability inventory and machine-readable wrapper mappings are in `capabilities.toml`.

## Running the package

Start Julia in the project directory with `julia --project=.`.

    using TitanPCSAFT
    x = [0.2, 0.8]
    m = [1.2414, 1.0]
    sigma = [3.2992, 3.7039]
    epsilon = [89.223, 150.030]
    mass = [28.0134, 16.0425]
    k = [0.0 0.03; 0.03 0.0]
    s = evaluate_state(90.0, 150000.0, x, m, sigma, epsilon, mass, k, "liquid")
    if s.converged
        println(s.rho_mol_m3, " mol/m3")
        println(s.lnphi)
        println(evaluate_pressure(90.0, s.rho_mol_m3, x, m, sigma, epsilon, k))
    end
    b = bubble_point(110.0, x, m, sigma, epsilon, mass, k)
    println(b)

The explicit homogeneous and pressure functions accept any number of components. The bubble solver requires exactly two components. Parameters are supplied in component order. Molar mass input is g/mol, sigma is in angstrom, epsilon divided by Boltzmann's constant is in K, and `m`, `x` and `kij` are dimensionless.

`evaluate_state` accepts `"liquid"`, `"vapor"` and `"stable"`. Its main results are molar density in mol/m3, mass density in kg/m3, dimensionless `Z` and `lnphi`, residual molar Helmholtz energy and enthalpy in J/mol, and residual molar entropy in J/(mol K). `evaluate_pressure` takes molar density in mol/m3. `bubble_point` returns pressure in Pa, a normalized vapor composition and both molar densities.

## Named Titan interface

All manifest wrappers accept one NamedTuple. Extra fields are ignored unless documented as options.

    q = (species=["N2","CH4"], x=[0.2,0.8], phase="liquid",
         T_K=90.0, P_Pa=150000.0)
    l = pcsaft_PT(q)
    println(l.rho, " kg/m3")
    println(pcsaft_rhoT(merge(q,(rho_kg_m3=l.rho,))))
    println(pcsaft_Prho(merge(q,(rho_kg_m3=l.rho,))))
    println(alphaV(q))
    println(cpcv_ssound(q))
    println(extract_species_prop(q))
    println(cp_solid((species=["C6H6"],T_K=90.0)))
    println(cp0_idealgas_joback((species=["CH4"],T_K=100.0)))
    println(binary_N2CH4_demo((x=[0.2,0.8],T_K=110.0)))

The named routines return the source output names. In particular `rho` is kg/m3, `P` and `Psaft` are Pa, `T` is K, `ares` and `a_res` are J/mol, and `muskT_k` and `ln_phi_k` are dimensionless vectors.

The supplied database slice contains N2 and CH4, with interaction 0.0300. The records are preserved under `DATABASE_PCSAFT/`. The package resolves the directory relative to its own location. An optional `database_dir` selects compatible files elsewhere. Records are whitespace-separated using the original column order, with a trailing reference and optional association metadata. Names are case sensitive and cannot contain whitespace. Blank lines and lines beginning with `#` are ignored.

A component requires its molar mass in kg/mol, segment count, diameter in angstrom and energy in K. Each unlike pair requires one interaction record. The diagonal is zero. The same pair in either order is treated as a duplicate. Missing interactions are errors. The mixing coefficient is `a + b*1e-4*T`. Reading is stateless, so changes are visible on the next call without a cache reset.

The original ternary demo requires C2H6, which is absent from the supplied database slice. For that demo, `database=:cordier` adds the explicitly documented values from Cordier et al. (2021), page 4. These are 0.0300690 kg/mol, 1.6114 segments, 3.5245 angstrom and 190.9926 K, with N2 and CH4 interactions 0.07 and 0.00. Select this supplement explicitly for other named calls. `cordier_database()` returns the corresponding database object. Other paper parameterizations do not override the Titan records.

`P_pcsaft_rho`, `P_pcsaft_eta` and the two `Zandmu` wrappers also accept `species_prop` records with `molmass`, `numseg`, `segdiam`, `segenerg` and `x`, together with a dimensionless `k_ij` matrix. A separate `x` overrides the record compositions. This permits direct parameter-driven use of the native molecular-unit kernels.

## Equations and conventions

The implementation follows Gross and Sadowski (2001), DOI 10.1021/ie0003887, Table 1 and Appendix A, and the supplied `mod_pcsaft.f08`. The Titan context and the supplementary ternary parameters follow Cordier et al. (2021), *Vertical compositional variations of liquid hydrocarbons in Titan's alkanofers*, arXiv 2107.06348. The original README also requests citation of Cordier et al. (2017), DOI 10.1038/s41550-017-0102, or Cordier et al. (2021).

The explicit contract uses R = 8.31446261815324 J/(mol K) and Avogadro's number 6.02214076e23 mol^-1. One angstrom is 1e-10 m. One bar is 1e5 Pa. The named migration preserves the source values kB = 1.3806488e-23 J/K, Navo = 6.0221413e23 mol^-1 and R_gas = 8.3144621 J/(mol K). Its pressure uses kB times Navo, and dimensional energies use R_gas. Small numerical differences between the two interfaces follow from these constants.

The reduced residual Helmholtz energy `a` is the sum of hard-chain and dispersion contributions. Pressure uses the analytic density derivative from A.22 through A.31. The contact value follows the squared denominator in A.7 and the inverse in C1 follows the source. Independent composition derivatives at fixed molar density are computed by complex steps on the analytic energy. This retains the explicit derivative of the chain logarithm present in Titan's code and missing from the printed A.35.

The common enthalpy uses `Hres/(RT) = -T*a_T + Z - 1`, with composition and molar density fixed. The public entropy column uses the ideal gas at the same temperature and density. Its reported `Sres_J_mol_K` is `R*(-T*a_T-a)`. The alternative ideal gas at the same temperature and pressure is available as `Sres_PT_J_mol_K`, adding `R*log(Z)` as in A.47 and A.48. The reference compressibility column was displayed as Z minus one, so the implementation returns full Z.

The native optional `hressRT` preserves the Fortran calculation, including its isobaric difference of dimensional residual Helmholtz energy and frozen interaction at the central temperature. That expression differs from A.46. The additional `hressRT_corrected` and `Hres_J_mol` use the fixed-density reduced-energy derivative. The latter also includes any selected temperature dependence of interactions.

## Numerical behavior

The solver separates increasing pressure branches by locating stationary points over the physical packing interval. It brackets pressure roots on those branches. Liquid selects the densest root and vapor selects the least dense. A unique root is used for either request. Stable selects the minimum residual Gibbs energy at the specified composition. This is a homogeneous branch selection, without a global mixture stability or flash calculation.

The binary coexistence calculation solves pressure equality and both component chemical-potential equalities together. It uses damped Newton iteration in logarithmic coordinates, numerical Jacobians, multiple density starts and continuation for diagrams. The formulation permits limiting pure compositions through the ratio of equilibrium factors. It verifies pressure and chemical-potential residuals, positive isothermal slopes and distinct densities. Very close to a critical point, roots can merge or a narrow pressure extremum can escape the finite search grid. A relative liquid-vapor density separation below 1e-4 is rejected. A missing solution is reported as failure.

Pressure-density inversion starts at 273 K and uses a damped pressure-residual Newton iteration with a logarithmic bracket search fallback. The original routine divided the pressure derivative by temperature while using a pressure-normalized residual, and constructed interactions from an undefined output temperature. Both problems are corrected. The fallback prefers the root nearest 273 K if multiple roots are visible. `iterations=0` indicates the fallback.

Invalid input raises `ArgumentError`, including inconsistent dimensions, nonfinite or nonpositive physical inputs, negative fractions, a composition sum differing from unity by more than 1e-10, an asymmetric interaction matrix, a nonzero diagonal, missing data or packing above pi/(3 sqrt(2)). Native calls permit `independent_x=true` to evaluate unnormalized positive-sum compositions for derivative work. Ordinary calls validate and normalize within tolerance. This replaces inconsistent source warnings and process termination.

Numerical solver failures return `converged=false` and a message. Check this field before using a result. Fixed-density pressure can legitimately be negative on the mathematical EOS. The low-level pressure routines preserve that result and return NaN for undefined logarithmic fugacity. `pcsaft_rhoT` flags that case as unsuccessful. Near an extremum, centered finite differences can cross branches, so derived response properties require a smooth phase branch.

## Source capability inventory

| Original source | Julia implementation and scope |
| --- | --- |
| `read_database_pcsaft`, `extract_species_prop` | Database records, references, pair checks and extraction, including native -99 placeholders. Actual association metadata is parsed explicitly. |
| Repeated interaction construction | `interaction_parameters` and the common parameter builder implement the temperature correlation and unordered lookup. |
| `univ_cst` | Full 3 by 7 arrays for both dispersion series. |
| `P_pcsaft_rho`, `P_pcsaft_eta` | One shared EOS kernel for both independent density conventions, Z, pressure, residual Helmholtz energy and chemical potentials. |
| `Zandmu_pcsaft_PT`, `pcsaft_PT` | Phase-directed pressure inversion, mass density, fugacity and native optional enthalpy. |
| `Zandmu_pcsaft_Prho`, `pcsaft_Prho` | Corrected temperature inversion and associated state properties. |
| `pcsaft_rhoT` | Direct state evaluation with mass density. |
| `alphaV` | Original centered isobaric density derivative with relative step 1e-4. |
| `cpcv_ssound` | Original 1e-3 finite differences of pressure and dimensional residual energy, ideal contributions, Cp, Cv and sound speed. |
| `cp0_idealgas_joback` | All active empirical and group-contribution branches, independent of EOS database membership. |
| `cp_solid`, `intext_linear` | All 181 source measurements and generic interpolation with derivatives. The final tabulated point is accepted. |
| `resol_sys2x2` | Original two-equation determinant solution and explicit singular failure. |
| `pcsaft_demo` | Binary vapor and liquid, supplemented ternary liquid, and inverse temperature example. |
| `binary_N2CH4_demo` | Single bubble points, isothermal continuation, and optional ASCII export. |
| `display_compil_numpres`, `concapath` | Julia numeric diagnostics and routine-path joining. |
| `association_terms` | Unsupported. The disabled source prototype stops before producing its declared results. |
| `alloc_error`, `foul.f90` | Fortran allocation diagnostics, ANSI styling, integer and real formatting, string splitting and case conversion, `iif` overloads, section output and timer management are omitted. Julia exceptions and standard output cover the relevant demo behavior. |
| Makefile and README deployment instructions | Replaced by the Julia project and runnable examples. The referenced notebook, external measurements, saved diagram examples, Dockerfile and figures were absent from the packet. |

The source uses an unweighted average of component molar masses in `cpcv_ssound` when converting the difference between Cp and Cv. This is preserved in the native `Cp` and `ssound` fields. The additional `Cp_weighted` and `ssound_weighted` use the mole-fraction-weighted mass consistent with the density conversion. The implementation avoids the original saved-array size dependency between calls.

The ideal heat capacity routine retains the active N2 value 16.8 J/(mol K), the source linear fits for CH4, C2H6 and C3H8, and the exact Joback groups for ethylphenol, octane, C4H10, benzene or C6H6, CH3CN and HCN. The fit anchor ranges are 90.729–100 K, 90.36–100 K and 89.49–200 K, respectively. Extrapolation is preserved and flagged. These are source-specific empirical choices, including negative values for some temperatures. The inactive methane oscillator and alternative methane and ethane Joback code remain excluded.

The solid Cp tables cover C4H10 at 12.73–268.14 K, C6H6 at 13–280 K, CH3CN at 20–235 K and HCN at 79.79–266.57 K. The source conversion is 4.184 J/cal. The tabulated limits are retained even where a source comment gives a lower melting temperature. No extrapolation is admitted for solid Cp. The standalone interpolation helper permits extrapolation and marks it.

The papers provide scientific background and parameter evidence. The surrounding alkanofer diffusion, crust, molecular dynamics, clathrate, polymer, parameter-regression and comparison models described in those papers were not routines of the supplied Titan implementation. They are outside this migration. No missing interaction or ideal heat-capacity correlation is inferred from those discussions.

## Examples and verification

Run the supplied demonstrations from the project root.

    julia --project=. examples/pcsaft_demo.jl
    julia --project=. examples/binary_N2CH4_demo.jl 110

The latter writes `binary_diag_N2CH4_L.dat` and `binary_diag_N2CH4_V.dat` in the current directory. The first column is the first component's mole fraction and the second is pressure in bar. The original default grid has 3000 nominal points between 0.0001 and 0.999, with its final point excluded by the source loop. Use `binary_diagram((T_K=115.0,x_grid=[0.01,0.1,0.2,0.5],))` for a shorter sweep without file output. Failed diagrams include the converged prefix and failed index.

Run `julia --project=. test/runtests.jl` for the included checks. The public reference rows are confined to test data. Component order in that file is N2, CH4, propane and n-hexane. The two hydrocarbon reference pairs use the supplied predictive zero interaction convention. No reference outputs participate in EOS evaluation.

The pre-submission review was reasoning-based. It checked molecular-to-SI conversions, both dispersion series, the contact-factor algebra, constant-density differentiation, entropy convention against the public thermodynamic identity, root selection, named output units, solid-table sizes and endpoint behavior. Tests also cover pressure round trips, composition-weighted fugacity identities, coexistence and invalid inputs. Compilation and execution were unavailable before freezing, so the project and numerical checks remain unverified by execution.