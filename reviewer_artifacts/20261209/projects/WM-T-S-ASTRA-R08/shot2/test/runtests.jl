using Test
include(joinpath(@__DIR__,"..","src","TitanPCSAFT.jl"))
using .TitanPCSAFT

@testset "PC-SAFT scientific identities and entropy references" begin
    m = [1.2414,1.0]
    sigma = [3.2992,3.7039]
    epsilon = [89.223,150.030]
    mass = [28.0134,16.0425]
    kij = [0.0 0.03;0.03 0.0]
    x = [0.3,0.7]
    T,P = 298.15,8e6
    R = TitanPCSAFT.R
    s = evaluate_state(T,P,x,m,sigma,epsilon,mass,kij,"stable")
    @test s.converged
    @test isapprox(s.P_Pa,P;rtol=3e-8)
    pr = evaluate_pressure(T,s.rho_mol_m3,x,m,sigma,epsilon,kij)
    @test pr.converged
    @test isapprox(pr.P_Pa,P;rtol=3e-8)

    G = s.Ares_J_mol+R*T*(s.Z-1-log(s.Z))
    @test isapprox(G,s.Gres_J_mol;atol=1e-8)
    @test isapprox(G,s.Hres_J_mol-T*s.Sres_TP_J_mol_K;atol=1e-8)
    @test s.Sres_J_mol_K == s.Sres_Trho_J_mol_K
    @test isapprox(s.Sres_TP_J_mol_K-s.Sres_J_mol_K,R*log(s.Z);atol=1e-12)
    @test isapprox(s.Hres_J_mol-T*s.Sres_J_mol_K,
                   s.Ares_J_mol+R*T*(s.Z-1);atol=1e-8)
    @test isapprox(sum(x.*s.lnphi),G/(R*T);atol=2e-11)

    # Independent real finite difference of dimensional Helmholtz energy
    # verifies the same-density entropy without relying on log(Z).
    dt = T*1e-5
    atm = evaluate_pressure(T-dt,s.rho_mol_m3,x,m,sigma,epsilon,kij).Ares_J_mol
    atp = evaluate_pressure(T+dt,s.rho_mol_m3,x,m,sigma,epsilon,kij).Ares_J_mol
    @test isapprox(-(atp-atm)/(2dt),s.Sres_J_mol_K;rtol=2e-7,atol=2e-8)

    h = s.rho_mol_m3*1e-5
    am = evaluate_pressure(T,s.rho_mol_m3-h,x,m,sigma,epsilon,kij).Ares_J_mol
    ap = evaluate_pressure(T,s.rho_mol_m3+h,x,m,sigma,epsilon,kij).Ares_J_mol
    z_fd = 1+s.rho_mol_m3*(ap-am)/(2h*R*T)
    @test isapprox(z_fd,s.Z;rtol=2e-7,atol=2e-8)

    perm = [2,1]
    sp = evaluate_state(T,P,x[perm],m[perm],sigma[perm],epsilon[perm],
                        mass[perm],kij[perm,perm],"stable")
    @test sp.converged
    @test isapprox(sp.rho_mol_m3,s.rho_mol_m3;rtol=1e-10)
    @test all(isapprox.(sp.lnphi,s.lnphi[perm];atol=1e-10))
    @test isapprox(sp.Sres_J_mol_K,s.Sres_J_mol_K;atol=1e-10)
    zero_state = evaluate_pressure(T,0.0,x,m,sigma,epsilon,kij)
    @test zero_state.Z == 1
    @test zero_state.P_Pa == 0
    @test zero_state.Ares_J_mol == 0
    @test_throws ArgumentError evaluate_state(T,-1,x,m,sigma,epsilon,mass,kij,"stable")
    @test_throws ArgumentError evaluate_pressure(T,1.0,[0.2,0.2],m,sigma,epsilon,kij)

    fail = TitanPCSAFT.state_failure(T,P,2,"test failure shape")
    @test !fail.converged
    @test isnan(fail.Sres_J_mol_K)
    @test isnan(fail.Sres_Trho_J_mol_K)
    @test isnan(fail.Sres_TP_J_mol_K)
end

@testset "Source data and ancillary science" begin
    db = read_database_pcsaft((;))
    @test length(db.compdatabase) == 2
    @test db.compdatabase[1].numseg == 1.2414
    @test interaction_parameters((species=["N2","CH4"],T_K=90.0)).k_ij[1,2] == 0.03
    @test cp0_idealgas_joback((species=["N2"],T_K=77.0)).Cp0_idealgas == 16.8
    @test isapprox(cp0_idealgas_joback((species=["CH4"],T_K=90.729)).Cp0_idealgas,43.5)
    @test isapprox(cp0_idealgas_joback((species=["C2H6"],T_K=100.0)).Cp0_idealgas,4.6)
    @test isapprox(cp_solid((species=["C6H6"],T_K=280.0)).Cpsolid,31.59*4.184)
    @test isapprox(cp_solid((species=["CH3CN"],T_K=220.0)).Cpsolid,17.73*4.184)
    @test_throws ArgumentError cp_solid((species=["HCN"],T_K=20.0))
    @test intext_linear((grid_x=[0.0,1.0],grid_y=[2.0,4.0],x0=1.0)).y0 == 4.0
    @test resol_sys2x2((A=[2.0 0.0;0.0 4.0],B=[4.0,8.0])).X == [2.0,2.0]
    @test !resol_sys2x2((A=[1.0 1.0;1.0 1.0],B=[1.0,1.0])).converged
    q = (species=["N2","CH4"],x=[0.2,0.8],phase="liquid",T_K=90.0,P_Pa=1.5e5)
    s = pcsaft_PT(q)
    @test s.converged
    invstate = pcsaft_Prho(merge(q,(rho_kg_m3=s.rho,)))
    @test invstate.converged
    @test isapprox(invstate.T,90.0;rtol=2e-7)
    @test alphaV(q).converged
    fixed = pcsaft_rhoT(merge(q,(rho_kg_m3=s.rho,)))
    @test fixed.converged
    @test isapprox(fixed.Sres_J_mol_K,s.Sres_J_mol_K;atol=1e-8)
    @test isapprox(s.Gres_J_mol,s.Hres_J_mol-q.T_K*s.Sres_TP_J_mol_K;atol=1e-8)
end

@testset "Binary equilibrium" begin
    x = [0.2,0.8]
    m = [1.2414,1.0]
    sig = [3.2992,3.7039]
    e = [89.223,150.030]
    M = [28.0134,16.0425]
    k = [0.0 0.03;0.03 0.0]
    b = bubble_point(110.0,x,m,sig,e,M,k)
    @test b.converged
    if b.converged
        @test isapprox(sum(b.y_vapor),1.0;atol=1e-14)
        @test b.rho_liquid_mol_m3 > b.rho_vapor_mol_m3
        L = evaluate_state(110.0,b.P_Pa,x,m,sig,e,M,k,"liquid")
        V = evaluate_state(110.0,b.P_Pa,b.y_vapor,m,sig,e,M,k,"vapor")
        @test maximum(abs.(log.(x).+L.lnphi.-log.(b.y_vapor).-V.lnphi)) < 1e-6
    end
end

@testset "Disclosed public entropy convention" begin
    # Fixture reading is confined to tests; the EOS never reads these rows.
    datadir = joinpath(@__DIR__,"..","data")
    components = Dict{String,Vector{Float64}}()
    for line in readlines(joinpath(datadir,"component_parameters.csv"))[2:end]
        f = split(line,',')
        components[String(f[1])] = parse.(Float64,f[2:5])
    end
    expected = Dict{String,Float64}()
    for line in readlines(joinpath(datadir,"expected_results.csv"))[2:end]
        f = split(line,',')
        expected[String(f[1])] = parse(Float64,f[8])
    end
    for line in readlines(joinpath(datadir,"public_tests_egichem.csv"))[2:end]
        f = split(line,',')
        id = String(f[1])
        names = isempty(f[7]) ? [String(f[6])] : [String(f[6]),String(f[7])]
        n = length(names)
        rows = [components[name] for name in names]
        M = [r[1] for r in rows]
        m = [r[2] for r in rows]
        sig = [r[3] for r in rows]
        e = [r[4] for r in rows]
        x1 = parse(Float64,f[5])
        x = n == 1 ? [1.0] : [x1,1-x1]
        k = zeros(n,n)
        if n == 2
            k[1,2] = k[2,1] = parse(Float64,f[8])
        end
        T = parse(Float64,f[3])+273.15
        P = parse(Float64,f[4])*1e5
        s = evaluate_state(T,P,x,m,sig,e,M,k,"stable")
        @testset "$id" begin
            @test s.converged
            @test abs(s.Sres_J_mol_K-expected[id]) <= 0.005+0.005*abs(expected[id])
            @test isapprox(s.Gres_J_mol,s.Hres_J_mol-T*s.Sres_TP_J_mol_K;atol=1e-8)
        end
    end
end