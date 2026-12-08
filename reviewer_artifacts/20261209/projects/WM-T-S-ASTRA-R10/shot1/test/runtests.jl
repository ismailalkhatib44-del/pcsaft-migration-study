using Test
using TitanPCSAFT

const TP = TitanPCSAFT
m = [1.2414,1.0]
s = [3.2992,3.7039]
e = [89.223,150.030]
M = [28.0134,16.0425]
K = [0.0 0.03;0.03 0.0]
x = [0.2,0.8]

@testset "Data and source correlations" begin
    db = read_database_pcsaft((;))
    @test db.converged
    @test length(db.compdatabase) == 2
    @test length(db.compdatabase_interac) == 1
    @test extract_species_prop((species=["N2"],)).species_prop[1].molmass == 0.0280134
    @test cp0_idealgas_joback((species=["N2"],T_K=90.0)).Cp0_idealgas == 16.8
    @test cp0_idealgas_joback((species=["CH4"],T_K=100.0)).Cp0_idealgas == 44.0
    @test cp0_idealgas_joback((species=["C2H6"],T_K=100.0)).Cp0_idealgas == 4.60
    @test cp0_idealgas_joback((species=["C3H8"],T_K=200.0)).Cp0_idealgas == 20.542187
    for (name,count) in (("C4H10",49),("C6H6",39),("CH3CN",44),("HCN",49))
        t,y = TP.SOLID_DATA[name]
        @test length(t) == length(y) == count
        for i in eachindex(t)
            @test cp_solid((species=[name],T_K=t[i])).Cpsolid ≈ 4.184*y[i]
        end
        j = length(t)÷2
        @test cp_solid((species=[name],T_K=(t[j]+t[j+1])/2)).Cpsolid ≈
              4.184*(y[j]+y[j+1])/2
        @test_throws ArgumentError cp_solid((species=[name],T_K=t[end]+1))
    end
    @test intext_linear((x=[1.,2.],y=[2.,4.],x0=2.)).y0 == 4
    @test !resol_sys2x2((A=[1. 1.;2. 2.],B=[1.,2.])).converged
    @test univ_cst((;)).a[3,7] == -8.6728470368
end

@testset "Thermodynamic consistency and inversion" begin
    T,n = 298.15,2500.0
    r = evaluate_pressure(T,n,x,m,s,e,K)
    dn = n*1e-5
    a1 = evaluate_pressure(T,n-dn,x,m,s,e,K).Ares_J_mol/(TP.R*T)
    a2 = evaluate_pressure(T,n+dn,x,m,s,e,K).Ares_J_mol/(TP.R*T)
    @test r.Z-1 ≈ n*(a2-a1)/(2dn) rtol=1e-6 atol=1e-9
    st = evaluate_state(T,r.P_Pa,x,m,s,e,M,K,"stable")
    @test st.converged
    @test st.rho_mol_m3 ≈ n rtol=1e-7
    @test sum(x .* st.muskT_k) ≈ st.Ares_J_mol/(TP.R*T)+st.Z-1 atol=1e-10
    @test st.Sres_J_mol_K == st.Sres_Trho_J_mol_K
    @test st.Sres_TP_J_mol_K-st.Sres_Trho_J_mol_K ≈ TP.R*log(st.Z) atol=1e-12
    @test st.Hres_J_mol-T*st.Sres_TP_J_mol_K ≈
        st.Ares_J_mol+TP.R*T*(st.Z-1-log(st.Z)) atol=1e-7
    @test st.Hres_J_mol-T*st.Sres_J_mol_K ≈
        st.Ares_J_mol+TP.R*T*(st.Z-1) atol=1e-7
    h = 1e-3*T
    Am = evaluate_pressure(T-h,n,x,m,s,e,K).Ares_J_mol
    Ap = evaluate_pressure(T+h,n,x,m,s,e,K).Ares_J_mol
    hf = st.Ares_J_mol-T*(Ap-Am)/(2h)+TP.R*T*(st.Z-1)
    @test st.Hres_J_mol ≈ hf rtol=1e-5
    @test st.Sres_J_mol_K ≈ -(Ap-Am)/(2h) rtol=1e-5
    dilute = evaluate_pressure(300.,1e-6,x,m,s,e,K)
    @test dilute.Z ≈ 1 atol=1e-8
    @test_throws ArgumentError evaluate_pressure(0.,n,x,m,s,e,K)
    @test_throws ArgumentError evaluate_pressure(T,n,[0.2,0.2],m,s,e,K)
    @test_throws ArgumentError evaluate_state(T,0.,x,m,s,e,M,K,"liquid")
    q = (species=["N2","CH4"],x=x,phase="liquid",T_K=90.,P_Pa=150000.)
    l = TP.native_PT(q;source_enthalpy=false)
    v = TP.native_PT(merge(q,(phase="vapor",));source_enthalpy=false)
    @test l.converged && v.converged
    @test l.rho > v.rho
    @test l.Sres_J_mol_K == l.Sres_TP_J_mol_K
    rt = pcsaft_rhoT(merge(q,(rho_kg_m3=l.rho,)))
    @test rt.P ≈ q.P_Pa rtol=1e-7
    back = pcsaft_Prho(merge(q,(rho_kg_m3=l.rho,)))
    @test back.converged
    @test back.T ≈ q.T_K rtol=1e-6
    @test alphaV(q).converged
end

@testset "Binary coexistence residual" begin
    b = bubble_point(110.,x,m,s,e,M,K)
    @test b.converged
    if b.converged
        @test sum(b.y_vapor) ≈ 1
        @test b.rho_liquid_mol_m3 > b.rho_vapor_mol_m3
        l = evaluate_state(110.,b.P_Pa,x,m,s,e,M,K,"liquid")
        v = evaluate_state(110.,b.P_Pa,b.y_vapor,m,s,e,M,K,"vapor")
        @test maximum(abs.(log.(x).+l.lnphi.-log.(b.y_vapor).-v.lnphi)) < 1e-6
    end
end

@testset "Supplied rounded public references" begin
    dir = joinpath(@__DIR__,"..","data")
    comps = Dict{String,Vector{Float64}}()
    for row in readlines(joinpath(dir,"component_parameters.csv"))[2:end]
        f = split(row,',')
        comps[f[1]] = parse.(Float64,f[2:5])
    end
    cases = readlines(joinpath(dir,"public_tests_egichem.csv"))[2:end]
    refs = readlines(joinpath(dir,"expected_results.csv"))[2:end]
    @test length(cases) == length(refs) == 20
    for (row,reference) in zip(cases,refs)
        f,g = split(row,','),split(reference,',')
        names = isempty(f[7]) ? [f[6]] : [f[6],f[7]]
        vals = [comps[z] for z in names]
        masses = [z[1] for z in vals]
        mm,ss,ee = [z[2] for z in vals],[z[3] for z in vals],[z[4] for z in vals]
        xx = length(names)==1 ? [1.] : [parse(Float64,f[5]),1-parse(Float64,f[5])]
        kk = zeros(length(names),length(names))
        if length(names)==2
            kk[1,2] = kk[2,1] = parse(Float64,f[8])
        end
        st = evaluate_state(parse(Float64,f[3])+273.15,parse(Float64,f[4])*1e5,
                            xx,mm,ss,ee,masses,kk,"stable")
        @test st.converged
        @test st.rho_mol_m3 ≈ parse(Float64,g[2]) rtol=0.003
        @test st.Z ≈ parse(Float64,g[5]) rtol=0.003 atol=0.0001
        @test st.Ares_J_mol ≈ parse(Float64,g[6]) rtol=0.004 atol=0.05
        @test st.Hres_J_mol ≈ parse(Float64,g[7]) rtol=0.004 atol=0.1
        @test st.Sres_J_mol_K ≈ parse(Float64,g[8]) rtol=0.006 atol=0.003
    end
end