# TitanPCSAFT

A self-contained Julia migration of Daniel Cordier's supplied nonassociating PC-SAFT implementation. Julia 1.9 or later; only Base and the Test standard library are used.

Load with `using TitanPCSAFT` under `julia --project=.` or `include("src/TitanPCSAFT.jl"); using .TitanPCSAFT`.

The discovery manifest is `submission.toml`; the entry file is `src/TitanPCSAFT.jl`. Source capability discovery is in `capabilities.toml`.

Example:

    q = (species=["N2","CH4"], x=[0.2,0.8],
         phase="liquid", T_K=90.0, P_Pa=150000.0)
    st = pcsaft_PT(q)
    expansion = alphaV(q)
    heat = cpcv_ssound(q)
    inverse = pcsaft_Prho(merge(q, (rho_kg_m3=st.rho,)))
    solid = cp_solid((species=["HCN"], T_K=100.0))
    cp0 = cp0_idealgas_joback((species=["C2H6"], T_K=95.0))

The frozen name-based EOS database contains **N2 and CH4 only**. Independent heat-capacity correlations retain all their original compound names and do not require an EOS database entry. Supply `database_dir` to source wrappers to read additional locally supplied parameter rows; missing pairs are errors, never assumed zero.

The minimum contract accepts explicit parameters and is independent of compound names:

    m = [1.2414,1.0]
    sigma = [3.2992,3.7039]
    epsilon = [89.223,150.030]
    M = [28.0134,16.0425]
    kij = [0.0 0.03; 0.03 0.0]
    state = evaluate_state(110.0,1e5,[0.2,0.8],m,sigma,epsilon,M,kij,"liquid")
    pressure = evaluate_pressure(110.0,state.rho_mol_m3,
                                 [0.2,0.8],m,sigma,epsilon,kij)
    bubble = bubble_point(110.0,[0.2,0.8],m,sigma,epsilon,M,kij)

External contract units are K, Pa, mol/m³, J/mol, J/(mol K), with diameters in angstrom and input molar masses in g/mol. Source wrappers retain kg/m³ and kg/mol where the Fortran routines used them.

`Sres_J_mol_K` uses the ideal-gas reference at the same temperature, density and composition, matching the supplied public entropy values. `Sres_PT_J_mol_K` exposes the same-temperature, same-pressure departure: `Sres_PT_J_mol_K = Sres_J_mol_K + R*log(Z)`, following Gross and Sadowski A.47. Use the latter in `Hres - T*Sres_PT = Gres`. This entropy reference distinction is the bounded repair; the EOS, enthalpy, fugacity and solvers are unchanged.

`evaluate_state` supports `"vapor"`, `"liquid"` and `"stable"`. Vapor/liquid select the lowest/highest resolved mechanically stable density root. A single root serves both labels. Stable selects the minimum molar Gibbs energy among those homogeneous roots; it does not perform a mixture flash or tangent-plane stability calculation.

Invalid inputs raise `ArgumentError`. Unsuccessful common state/bubble calculations return `converged=false`, NaN outputs and a message. Name-based numerical failures raise a descriptive exception. A successful direct pressure calculation can have negative pressure; logarithmic fugacity cannot. Source wrappers accept exactly one NamedTuple, use their applicable fields, and ignore unrelated fields.

The source optional `hressRT` has a dimensional/fixed-pressure derivative error. Its original calculation is retained explicitly. Use `Hres_J_mol` or `hressRT_corrected` for the corrected thermodynamic enthalpy. Likewise `cpcv_ssound` retains the source arithmetic molar-mass average by default; opt into `correct_molar_mass=true` for composition weighting. See `docs/SCIENTIFIC_NOTES.md` before interpreting source acoustic correlations outside their cryogenic calibration context.

Run examples with `julia --project=. examples/demo.jl` and `julia --project=. examples/binary_diagram.jl`. The binary script accepts an optional number of grid points and temperature, writes pressure in bar, and stops if continuation fails.

The complete source capability inventory, omitted support routines, paper scope and corrections are in `docs/INVENTORY.md`. All active solid heat-capacity data are retained in `src/Correlations.jl`; source database files are preserved verbatim. Supplemental parameter tables are archival reference data, not automatically selected by calculations.

Reasoning-based self-review covered units, mixture derivatives, source/paper typographical differences, caloric reference states, root selection, endpoint interpolation, database scope and convergence failure paths. The disclosed entropy discrepancies were checked against the A.47 reference-state conversion. No compilation or tests were run during this tool-free repair. `test/runtests.jl` includes both entropy identities and a fixed-density Helmholtz temperature-difference check; `test/public_validation.jl` reports all 20 public comparisons for subsequent execution.