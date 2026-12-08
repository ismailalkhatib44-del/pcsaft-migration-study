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

Inputs are K, Pa, mol/m3, molar mass in g/mol, dimensionless m/x/kij, and segment diameter in angstrom. State outputs include `rho_mol_m3`, `rho_kg_m3`, `Z`, residual A/H in J/mol, residual S at the same P,T in J/(mol K), and dimensionless `lnphi`. Density aliases `molar_density_mol_m3` and `mass_density_kg_m3` are also returned.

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

Native `rho` is kg/m3; `muskT_k` and `ln_phi_k` are dimensionless; `ares` and `a_res` are J/mol. Native phases also accept `"L"` and `"V"`.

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

`native_bubble_point`, `binary_N2CH4_demo`, `pcsaft_demo`, `intext_linear`, `resol_sys2x2`, `univ_cst`, and `alkane_parameters` retain their prior scientific capabilities. Diagram file writing requires `write_files=true`; its outputs use bar. The default diagram has 2999 computed points and may be expensive.

## Constants and thermodynamics

The common interface uses R=8.31446261815324 J/(mol K). Molecular density conversion retains source Navo=6.0221413e23 mol^-1; matching common kB is R/Navo. Native wrappers retain kB=1.3806488e-23 J/K and R=8.3144621 J/(mol K).

Derivatives follow the supplied hard-chain and dispersion Helmholtz equations. Composition derivatives hold number density fixed and are unconstrained. Temperature derivatives hold density fixed. Residual entropy follows Gross Appendix A.48:

    H/(RT) = -T*a_T + Z - 1
    S(P,T)/R = -T*a_T - a + log(Z)

The public A/H/S reference columns are not universally consistent with the accompanying Gibbs identity. They remain unaltered reference observations; no case-specific adjustment is applied.

## Repair review note

The disclosed report contains missing/nonfinite results for every public state and supplies no load error or stack trace. It therefore does not establish a numerical equation error or identify a unique runtime cause. This repair concentrates on the common execution boundary: the internal derivative scalar now explicitly implements the Number/literal-power protocol, chemical potentials are assembled elementwise, module loading performs no database reads, and explicit density aliases are returned. The EOS constants, equations, roots, bubble algorithm and source correlations are preserved.

Reasoning-only checks covered include paths, scalar derivative operations, output fields, SI conversions, chemical-potential construction and thermodynamic identities. Added executable checks cover scalar powers, pure/binary finite outputs and manifest-based direct inclusion. Compilation, test passage and evaluator success are not claimed.