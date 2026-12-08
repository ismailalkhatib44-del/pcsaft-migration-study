using Test
using TitanPCSAFT

const m = [1.2414,1.0]
const sigma = [3.2992,3.7039]
const epsK = [89.223,150.030]
const mass = [28.0134,16.0425]
const kij = [0.0 0.03;0.03 0.0]

@testset "EOS equations and dimensions" begin
    s = evaluate_state(298.15,2e6,[0.5,0.5],m,sigma,epsK,mass,kij,"stable")
    @test s.converged
    p = evaluate_pressure(298.15,s.rho_mol_m3,[0.5,0.5],m,sigma,epsK,kij)
    @test p.converged
    @test isapprox(p.P_Pa,2e6;rtol=1e-7)
    @test isapprox(s.rho_kg_m3,s.rho_mol_m3*sum([0.5,0.5].*mass)/1000;rtol=1e-12)
    @test isapprox(s.Hres_J_mol-298.15*s.Sres_PT_J_mol_K,s.Gres_J_mol;rtol=1e-11,atol=1e-8)
    @test isapprox(s.Sres_PT_J_mol_K-s.Sres_J_mol_K,
                   TitanPCSAFT.R*log(s.Z);rtol=1e-11,atol=1e-12)
    @test isapprox(s.Hres_J_mol-298.15*s.Sres_J_mol_K,
                   s.Ares_J_mol+TitanPCSAFT.R*298.15*(s.Z-1);rtol=1e-11,atol=1e-8)
    @test isapprox(sum([0.5,0.5].*s.lnphi)*TitanPCSAFT.R*298.15,
                   s.Gres_J_mol;atol=1e-8)
    r = s.rho_mol_m3
    step = 1e-5
    am = evaluate_pressure(298.15,r*(1-step),[0.5,0.5],m,sigma,epsK,kij).Ares_J_mol
    ap = evaluate_pressure(298.15,r*(1+step),[0.5,0.5],m,sigma,epsK,kij).Ares_J_mol
    zd = 1+(ap-am)/(2*step*TitanPCSAFT.R*298.15)
    @test isapprox(zd,s.Z;rtol=1e-7,atol=1e-8)
    dilute = evaluate_pressure(298.15,1e-6,[0.5,0.5],m,sigma,epsK,kij)
    @test isapprox(dilute.Z,1;atol=1e-8)
end

@testset "Invalid inputs" begin
    @test_throws ArgumentError evaluate_pressure(0.0,100.0,[1.0],[1.0],[3.0],[100.0],zeros(1,1))
    @test_throws ArgumentError evaluate_pressure(100.0,-1.0,[1.0],[1.0],[3.0],[100.0],zeros(1,1))
    @test_throws ArgumentError evaluate_pressure(100.0,1.0,[0.9],[1.0],[3.0],[100.0],zeros(1,1))
    @test_throws ArgumentError evaluate_pressure(100.0,1.0,[0.5,0.5],m,sigma,epsK,[0.0 0.1;0.2 0.0])
    @test_throws ArgumentError extract_species_prop((species=["C2H6"],))
end

@testset "Source correlations and endpoints" begin
    @test cp0_idealgas_joback((species=["N2"],T_K=77.0)).Cp0_idealgas == 16.8
    @test isapprox(cp0_idealgas_joback((species=["CH4"],T_K=90.729)).Cp0_idealgas,43.5;atol=1e-12)
    @test isapprox(cp0_idealgas_joback((species=["C2H6"],T_K=100.0)).Cp0_idealgas,4.6;atol=1e-12)
    @test isapprox(cp_solid((species=["C4H10"],T_K=268.14)).Cpsolid,31.46*4.184;atol=1e-10)
    @test isapprox(cp_solid((species=["C6H6"],T_K=13.0)).Cpsolid,0.685*4.184;atol=1e-10)
    @test isapprox(cp_solid((species=["CH3CN"],T_K=220.0)).Cpsolid,17.73*4.184;atol=1e-10)
    @test isapprox(cp_solid((species=["HCN"],T_K=266.57)).Cpsolid,16.920*4.184;atol=1e-10)
    @test_throws DomainError cp_solid((species=["HCN"],T_K=10.0))
    a = intext_linear((x=[0.0,1.0],y=[2.0,4.0],x0=1.0))
    @test a.y0==4.0 && a.dydx0==2.0 && a.d2ydx20==0.0
    @test resol_sys2x2((A=[2.0 0.0;0.0 3.0],B=[4.0,9.0])).X == [2.0,3.0]
end

@testset "Named source states and temperature inverse" begin
    q = (species=["N2","CH4"],x=[0.2,0.8],phase="liquid",T_K=90.0,P_Pa=150000.0)
    s = pcsaft_PT(q)
    @test s.converged
    rt = pcsaft_rhoT(merge(q,(rho_kg_m3=s.rho,)))
    @test rt.converged
    @test isapprox(rt.P,q.P_Pa;rtol=1e-7)
    invs = pcsaft_Prho(merge(q,(rho_kg_m3=s.rho,)))
    @test invs.converged
    @test isapprox(invs.T,q.T_K;rtol=1e-6)
    @test alphaV(q).converged
end

@testset "Binary equilibrium" begin
    b = bubble_point(110.0,[0.2,0.8],m,sigma,epsK,mass,kij)
    @test b.converged
    if b.converged
        l = evaluate_state(110.0,b.P_Pa,[0.2,0.8],m,sigma,epsK,mass,kij,"liquid")
        v = evaluate_state(110.0,b.P_Pa,b.y_vapor,m,sigma,epsK,mass,kij,"vapor")
        @test l.converged && v.converged
        @test b.rho_liquid_mol_m3 > b.rho_vapor_mol_m3
        @test isapprox(sum(b.y_vapor),1.0;atol=1e-12)
        @test maximum(abs.(log.([0.2,0.8])+l.lnphi-log.(b.y_vapor)-v.lnphi)) < 1e-7
    end
end

@testset "Public rounded density, Z, Ares and entropy references" begin
    params = Dict(
        "N2" => (28.0134,1.2414,3.2992,89.223),
        "CH4" => (16.0425,1.0,3.7039,150.030),
        "propane" => (44.0956,2.0020,3.6184,208.110),
        "n-hexane" => (86.1754,3.0576,3.7983,236.770))
    cases = readlines(joinpath(@__DIR__,"..","data","protocol","public_tests_egichem.csv"))[2:end]
    expected = readlines(joinpath(@__DIR__,"..","data","public_reference","expected_results.csv"))[2:end]
    for (cline,eline) in zip(cases,expected)
        c,e = split(cline,','),split(eline,',')
        names = isempty(c[7]) ? [c[6]] : [c[6],c[7]]
        rows = [params[n] for n in names]
        x = length(names)==1 ? [1.0] : [parse(Float64,c[5]),1-parse(Float64,c[5])]
        kk = zeros(length(names),length(names))
        if length(names)==2
            kk[1,2]=kk[2,1]=parse(Float64,c[8])
        end
        T = parse(Float64,c[3])+273.15
        s = evaluate_state(T,parse(Float64,c[4])*1e5,x,
                           [r[2] for r in rows],[r[3] for r in rows],
                           [r[4] for r in rows],[r[1] for r in rows],kk,"stable")
        @test s.converged
        @test isapprox(s.rho_mol_m3,parse(Float64,e[2]);rtol=0.005,atol=0.05)
        @test isapprox(s.Z,parse(Float64,e[5]);rtol=0.005,atol=0.0002)
        @test isapprox(s.Ares_J_mol,parse(Float64,e[6]);rtol=0.01,atol=0.1)
        @test isapprox(s.Sres_J_mol_K,parse(Float64,e[8]);rtol=0.005,atol=0.005)
        @test isapprox(s.Hres_J_mol-T*s.Sres_PT_J_mol_K,
                       s.Gres_J_mol;rtol=1e-11,atol=1e-8)
    end
end