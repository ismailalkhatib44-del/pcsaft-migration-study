# TitanPCSAFT

A self-contained Julia migration of the supplied nonassociating Titan PC-SAFT implementation. Production code uses Base only. Julia 1.9 or later is required.

The interoperability manifest is `submission.toml`; its entry is `src/TitanPCSAFT.jl`. Additional source interfaces are described in `capabilities.toml` and `docs/INVENTORY.md`.

Run `julia --project=. examples/demo.jl`, or checks with `julia --project=. test/runtests.jl`. Neither command was executed during this tool-free repair.

## Explicit parameters

    using TitanPCSAFT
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

Inputs are K, Pa, mol/m3, molar mass in g/mol, dimensionless m/x/kij, and segment diameter in angstrom. State outputs include `rho_mol_m3`, `rho_kg_m3`, `Z`, residual A/H in J/mol, residual S in J/(mol K), and dimensionless `lnphi`. Density aliases `molar_density_mol_m3` and `mass_density_kg_m3` are also returned.

`Sres_J_mol_K` uses an ideal-gas reference at the same temperature and molar volume, matching the disclosed public entropy convention. It is also returned as `Sres_V_J_mol_K`. `Sres_PT_J_mol_K` gives the residual entropy relative to an ideal gas at the same temperature and pressure. Both are calculated for the resolved actual state.

`"vapor"` and `"liquid"` select the smallest and largest resolved mechanically stable density roots. `"stable"` minimizes homogeneous Gibbs energy among those roots; it is not a mixture flash. When only one root exists both branch requests return it. Homogeneous calculations support any component count; bubbles require two components.

Invalid inputs raise `ArgumentError` or `DomainError`. Unresolved state inversions raise `ConvergenceError`. Unresolved bubbles return `converged=false` with NaN result fields. Binary pure endpoints use pure saturation. Finite density separation is required, so merged roots are not reported as bubbles.

## Source interfaces

Each native routine takes one NamedTuple and ignores unused fields:

    q = (species=["N2","CH4"], x=[0.2,0.8],
         phase="liquid", T_K=90.0, P_Pa=150000.0)
    r = pcsaft_PT(q)
    fixed = pcsaft_rhoT(merge(q, (rho_kg_m3=r.rho,)))
    back = pcsaft_Prho(merge(q, (rho_kg_m3=r.rho,)))
    a = alphaV(q)
    c = cpcv_ssound(q)

Native `rho` is kg/m3; `muskT_k` and `ln_phi_k` are dimensionless; `ares` and `a_res` are J/mol. Native phases also accept `"L"` and `"V"`. Additional entropy fields use the same explicit conventions as the common interface.

The default database contains only the supplied N2/CH4 rows and their interaction. Missing species and pairs raise errors. `read_database_pcsaft((;))` reads those files. Custom `compound_file` and `interaction_file`, or a `database` result, can be supplied to native calls. Names contain no spaces. Comments and blank lines are accepted. Interactions use `kij(T)=a+b*1e-4*T_K`. Database reading occurs at call time, so loading and explicit-parameter calculations do not depend on database IO.

`paper_titan_database((;))` explicitly adds the supplied Cordier 2021 ethane parameters and interactions:

    db = paper_titan_database((;))
    s = pcsaft_PT((species=["N2","CH4","C2H6"], x=[0.2,0.2,0.6],
                   T_K=90.0, P_Pa=150000.0,
                   phase="liquid", database=db))

This distinct paper parameter set does not change the default database.

`cp_solid` retains all supplied solid tables and converts cal to J with 4.184. `cp0_idealgas_joback` retains every active source branch, including empirical acoustic calibrations. These correlations work without EOS database entries.

`cpcv_ssound` preserves arithmetic mean molar mass by default. Set `correct_molar_mass=true` for the mole-weighted correction. Both Cp variants are returned. Nonphysical heat capacities or stiffness give `converged=false`.

Native `pcsaft_PT.hressRT` preserves the source optional fixed-pressure finite difference with frozen kij. Correct thermodynamic residual enthalpy is separately returned as `Hres_J_mol` and `hressRT_thermodynamic`. The common interface uses the thermodynamic definition.

`native_bubble_point`, `binary_N2CH4_demo`, `pcsaft_demo`, `intext_linear`, `resol_sys2x2`, `univ_cst`, and `alkane_parameters` retain their scientific capabilities. Diagram file writing requires `write_files=true`; its outputs use bar. The default diagram has 2999 computed points and may be expensive.

## Constants and thermodynamics

The common interface uses R=8.31446261815324 J/(mol K). Molecular density conversion retains source Navo=6.0221413e23 mol^-1; matching common kB is R/Navo. Native wrappers retain kB=1.3806488e-23 J/K and R=8.3144621 J/(mol K).

Derivatives follow the supplied hard-chain and dispersion Helmholtz equations. Composition derivatives hold number density fixed and are unconstrained. Temperature derivatives hold density fixed. With reduced residual Helmholtz energy `a`, the conventions are:

    H/(RT) = -T*a_T + Z - 1
    Sres_V/R = -T*a_T - a
    Sres_PT/R = Sres_V/R + log(Z)
    Gres/(RT) = a + Z - 1 - log(Z)
    Gres = Hres - T*Sres_PT = RT*sum(x*lnphi)

The entropy conversion is Gross Appendix A.47; A.48 gives the pressure-reference form. The density-reference entropy also follows directly from `Sres_V=-(d Ares/dT)_(v,x)`.

## Repair 2 review

The newest report lists only entropy failures. Their offsets agree, within displayed-reference precision, with the `R*log(Z)` conversion between the two ideal-gas entropy references. This repair makes the required entropy field use the density reference and exposes the pressure-reference result separately. It applies to arbitrary parameters and all state wrappers. No reference data or case identifiers enter EOS evaluation. Pressure, density, A, H, fugacity, root selection, bubble equations and source correlations retain their prior implementation.

Reasoning-only checks covered the disclosed offsets, entropy reference conversion, dimensional Helmholtz derivative, Gibbs/fugacity identities, related wrappers and output finiteness. Executable tests include both entropy conventions and a fixed-density finite-difference check. No code, compilation or tests were executed during this repair.