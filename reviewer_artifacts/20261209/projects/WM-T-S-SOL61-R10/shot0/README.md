# TitanPCSAFT

A self-contained Julia migration of the supplied nonassociating Titan PC-SAFT implementation. Julia 1.9 or later is sufficient; production code uses Base only.

Run `julia --project=. examples/demo.jl`. Run the supplied checks with `julia --project=. test/runtests.jl`. Neither command was executed during this frozen, tool-free submission.

The interoperability manifest is `submission.toml`; the entry file is `src/TitanPCSAFT.jl`. `capabilities.toml` discovers the additional source-compatible NamedTuple wrappers. The full source-capability inventory and scientific changes are in `docs/INVENTORY.md`.

## Explicit parameter interfaces

Load `using TitanPCSAFT`. A nitrogen/methane state is:

    m = [1.2414, 1.0]
    sigma = [3.2992, 3.7039]
    epsilon = [89.223, 150.030]
    masses = [28.0134, 16.0425]
    kij = [0.0 0.03; 0.03 0.0]
    s = evaluate_state(90.0, 150000.0, [0.2,0.8],
                       m, sigma, epsilon, masses, kij, "liquid")
    p = evaluate_pressure(90.0, s.rho_mol_m3, [0.2,0.8],
                          m, sigma, epsilon, kij)
    b = bubble_point(110.0, [0.2,0.8],
                     m, sigma, epsilon, masses, kij)

`evaluate_state` accepts `"liquid"`, `"vapor"`, or `"stable"`. Liquid and vapor select the largest and smallest resolved mechanically stable density roots. Stable minimizes homogeneous molar Gibbs energy among those roots; it does not perform a multicomponent flash or global phase-split stability analysis. If only one root exists, both phase requests return it.

Inputs are K, Pa, molar mass in g/mol, dimensionless m/x/kij, and segment diameter in angstrom. Pressure evaluation takes mol/m3. State outputs include density in mol/m3 and kg/m3, Z including the ideal contribution, residual A and H in J/mol, residual S at the same P,T in J/(mol K), and dimensionless lnphi. The implementation supports arbitrary component count for homogeneous states and pressure, and exactly two components for bubble calculations.

Invalid input raises `ArgumentError` or `DomainError`. Unresolved density or temperature inversion raises `ConvergenceError`. Unresolved bubble points return `converged=false`; never consume their NaN result fields. Pure binary endpoints are supported as pure saturation calculations. No saturation point is promised above a critical point. Near criticality, finite density separation or unresolved roots can cause an explicit unsuccessful result.

## Source-name interfaces

    q = (species=["N2","CH4"], x=[0.2,0.8],
         phase="liquid", T_K=90.0, P_Pa=150000.0)
    r = pcsaft_PT(q)
    a = alphaV(q)
    c = cpcv_ssound(q)
    back = pcsaft_Prho(merge(q, (rho_kg_m3=r.rho,)))
    fixed = pcsaft_rhoT(merge(q, (rho_kg_m3=r.rho,)))

Native names and units are preserved: `rho` is kg/m3; `muskT_k` and `ln_phi_k` are dimensionless; `ares`/`a_res` are J/mol. Each wrapper takes exactly one NamedTuple and ignores unused fields. Source-name phases also accept `"L"` and `"V"`.

The default source database contains **only N2 and CH4**, exactly as supplied. Missing species or interaction pairs raise an error. The four-component public protocol CSV is retained separately and does not silently enlarge that database.

`read_database_pcsaft((;))` returns source property and interaction rows. To extend the source-name layer, supply `compound_file` and `interaction_file` using the retained text schema, or pass a `database` result explicitly. All native EOS wrappers honor this selection. Files accept blank lines, comments beginning with `#`, and names without spaces. Interaction pairs are symmetric and use `kij(T)=a+b*1e-4*T_K`; omitted pairs are errors.

`paper_titan_database((;))` explicitly adds the ethane parameters and pairs from the supplied Cordier 2021 paper. For example:

    db = paper_titan_database((;))
    ternary = pcsaft_PT((species=["N2","CH4","C2H6"], x=[0.2,0.2,0.6],
                        T_K=90.0, P_Pa=150000.0,
                        phase="liquid", database=db))

This uses the paper's ethane parameters, not the different Gross 2001 ethane row.

## Additional scientific capabilities

`cp_solid((species=["C4H10"],T_K=100.0))` interpolates the supplied solid tables. `cp0_idealgas_joback((species=["CH4"],T_K=100.0))` evaluates the active source calibration. Both work without EOS database entries for the selected compound. The source Cp0 functions contain empirical acoustic calibrations; their name does not imply a conventional ideal-gas correlation for every species.

`cpcv_ssound` preserves the source arithmetic mean molar mass in Cp by default. Set `correct_molar_mass=true` to use the independently identified mole-weighted correction. Both values are returned as `Cp_source` and `Cp_mole_weighted`. Nonpositive heat capacities or stiffness produce `converged=false` and an undefined sound speed.

`pcsaft_PT.hressRT` intentionally retains the source's optional fixed-pressure finite-difference computation with frozen kij. That legacy quantity is scientifically different from residual enthalpy. Use `Hres_J_mol` or `hressRT_thermodynamic` for the corrected thermodynamic value. The common positional interface always uses the corrected definition.

`native_bubble_point(q)` exposes the source equilibrium equations with named species. `binary_N2CH4_demo((T_K=110.0,write_files=true))` performs the source 2999-point continuation and writes its liquid/vapor ASCII files in bar. It can be expensive; reduce `N_N2` for exploratory use. A failed continuation returns the completed prefix and `failed_index`.

`intext_linear`, `resol_sys2x2`, `univ_cst`, and explicit Gross Appendix B `alkane_parameters((M_g_mol=114.231,))` are also callable.

## Constants, thermodynamics and review

The common contract uses R=8.31446261815324 J/(mol K). Molecular density conversion retains source Navo=6.0221413e23 mol^-1; its matching common-interface kB is R/Navo. Native wrappers retain source kB=1.3806488e-23 J/K and R=8.3144621 J/(mol K). The small inconsistency between source kB*Navo and source R is preserved only in native units.

First derivatives are obtained by a small internal forward derivative type, directly from the supplied hard-chain and dispersion Helmholtz equations. Composition derivatives hold number density fixed and do not enforce sum(x)=1 during differentiation. Caloric derivatives hold density fixed. Native acoustic and expansion routines retain their specified finite-difference steps.

The reasoning review checked unit conversions, all universal constants, chain composition differentiation, C1/C2 signs, the squared contact-function denominator, residual entropy pressure convention, source calibration overrides, table lengths, source upper-endpoint failure, inversion derivative scaling, missing database scope, and rejection of trivial bubble solutions. No compilation or runtime success is claimed.

The frozen public observations are retained unchanged. Their A,H,S columns are not universally consistent with the Gibbs identity required by Gross Appendix A. For example PUB-03 gives H-T*S about -93.17 J/mol, while A+RT*(Z-1-ln Z) is about -46.44 J/mol. The implementation follows the supplied thermodynamic definitions and does not fit a correction to those observations. The comparison script reports discrepancies; invariant tests independently check the required identities.