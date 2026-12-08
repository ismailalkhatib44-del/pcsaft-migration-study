using Test
using TitanPCSAFT

const M = [1.2414,1.0,2.0020,3.0576]
const SIG = [3.2992,3.7039,3.6184,3.7983]
const E = [89.223,150.030,208.110,236.770]
const MW = [28.0134,16.0425,44.0956,86.1754]

@testset "Public reference rows and EOS identities" begin
    lines = readlines(joinpath(@__DIR__,"public.csv"))
    @test length(lines) == 21
    for line in lines[2:end]
        T,P,i,j,f,k,r,z,a,h,s = parse.(Float64,split(line,','))
        ix = j == 0 ? [Int(i)] : [Int(i),Int(j)]
        x = j == 0 ? [1.0] : [f,1-f]
        K = j == 0 ? zeros(1,1) : [0.0 k; k 0.0]
        st = evaluate_state(T,P,x,M[ix],SIG[ix],E[ix],MW[ix],K,"stable")
        @test st.converged
        if st.converged
            @test isapprox(st.rho_mol_m3,r;rtol=5e-4,atol=0.02)
            @test isapprox(st.Z,z;rtol=5e-4,atol=1e-4)
            @test isapprox(st.Ares_J_mol,a;rtol=2e-3,atol=0.03)
            @test isapprox(st.Hres_J_mol,h;rtol=2e-3,atol=0.05)
            @test isapprox(st.Sres_J_mol_K,s;rtol=2e-3,atol=0.001)
            pr = evaluate_pressure(T,st.rho_mol_m3,x,M[ix],SIG[ix],E[ix],K)
            @test isapprox(pr.P_Pa,P;rtol=1e-8)
            @test isapprox(pr.Ares_J_mol,st.Ares_J_mol;rtol=1e-10)
            rt = TitanPCSAFT.R*T
            @test isapprox(sum(x .* st.lnphi),
                st.Ares_J_mol/rt+st.Z-1-log(st.Z);atol=2e-11)
            @test isapprox(st.Hres_J_mol-st.Ares_J_mol-rt*(st.Z-1),
                           T*st.Sres_J_mol_K;atol=1e-8)
        end
    end
end

@testset "Named Titan routines" begin
    q = (species=["N2","CH4"],x=[0.2,0.8],T_K=90.0,P_Pa=1.5e5,phase="liquid")
    l = pcsaft_PT(q)
    v = pcsaft_PT(merge(q,(phase="vapor",)))
    @test l.converged && v.converged
    @test l.rho > v.rho
    @test interaction_parameters(q).k_ij == [0.0 0.03;0.03 0.0]
    @test length(read_database_pcsaft((;)).compdatabase) == 2
    @test extract_species_prop(q).species_prop[1].molmass ≈ 0.0280134
    q2 = merge(q,(rho_kg_m3=l.rho,))
    @test isapprox(pcsaft_rhoT(q2).P,q.P_Pa;rtol=1e-7)
    @test isapprox(pcsaft_Prho(q2).T,q.T_K;rtol=1e-6)
    @test isapprox(P_pcsaft_eta(merge(q,(eta=l.eta,))).rho,l.rho;rtol=1e-9)
    @test alphaV(q).alpha_V > 0
    cc = cpcv_ssound(q)
    @test cc.converged && cc.Cp > cc.Cv && cc.ssound > 0
    @test pcsaft_demo((;)).converged
    @test_throws ArgumentError pcsaft_PT(merge(q,(x=[0.2,0.7],)))
    @test_throws ArgumentError pcsaft_PT(merge(q,(T_K=0.0,)))
    @test_throws ArgumentError pcsaft_PT(merge(q,(phase="solid",)))
    @test_throws ArgumentError extract_species_prop((species=["absent"],))
end

@testset "Heat capacity tables and helper calculations" begin
    @test cp0_idealgas_joback((species=["N2"],T_K=77.0)).Cp0_idealgas == 16.8
    @test cp0_idealgas_joback((species=["CH4"],T_K=100.0)).Cp0_idealgas == 44.0
    @test cp0_idealgas_joback((species=["C2H6"],T_K=90.36)).Cp0_idealgas ≈ 2.6
    @test cp0_idealgas_joback((species=["C3H8"],T_K=89.49)).Cp0_idealgas ≈ -8.467
    for (name,(grid,cp)) in TitanPCSAFT.SOLID
        @test length(grid) == length(cp)
        for i in eachindex(grid)
            @test cp_solid((species=[name],T_K=grid[i])).Cpsolid ≈ 4.184*cp[i]
        end
        @test_throws ArgumentError cp_solid((species=[name],T_K=last(grid)+1))
    end
    @test intext_linear((x=[1,2],y=[3,5],x0=2)).y0 == 5
    @test resol_sys2x2((A=[2.0 0.0;0.0 4.0],B=[4.0,8.0])).X == [2.0,2.0]
end

@testset "Binary coexistence" begin
    k = [0.0 0.03;0.03 0.0]
    x = [0.2,0.8]
    ix = 1:2
    b = bubble_point(110.0,x,M[ix],SIG[ix],E[ix],MW[ix],k)
    @test b.converged
    if b.converged
        @test b.rho_liquid_mol_m3 > b.rho_vapor_mol_m3
        @test sum(b.y_vapor) ≈ 1
        @test b.y_vapor[1] > x[1]
        l = evaluate_state(110.0,b.P_Pa,x,M[ix],SIG[ix],E[ix],MW[ix],k,"liquid")
        v = evaluate_state(110.0,b.P_Pa,b.y_vapor,M[ix],SIG[ix],E[ix],MW[ix],k,"vapor")
        @test isapprox(x .* exp.(l.lnphi),b.y_vapor .* exp.(v.lnphi);rtol=1e-6)
    end
    @test_throws ArgumentError evaluate_pressure(100.0,500.0,[1.0],[1.0],[3.0],[100.0],[1.0 0.0;0.0 1.0])
end