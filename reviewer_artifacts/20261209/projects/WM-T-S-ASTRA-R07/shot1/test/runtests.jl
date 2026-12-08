using Test
using TitanPCSAFT

const TP = TitanPCSAFT

@testset "input and data integrity" begin
    db = read_database_pcsaft((;))
    @test length(db.compdatabase) == 2
    @test db.compdatabase[1].name == "N2"
    @test db.compdatabase[1].numseg == 1.2414
    @test db.compdatabase_interac[1].a == 0.03
    @test_throws ArgumentError evaluate_pressure(0, 1, [1.], [1.], [3.7], [150.], zeros(1,1))
    @test_throws ArgumentError evaluate_pressure(100, 1, [0.7], [1.], [3.7], [150.], zeros(1,1))
    @test_throws ArgumentError pcsaft_PT((species=["C2H6"], x=[1.], phase="liquid", T_K=100., P_Pa=1e5))
    @test size(univ_cst((;)).a) == (3,7)
end

@testset "all supplied solid tables and active Cp0 anchors" begin
    @test sum(length(v[1]) for v in values(TP.SOLID_DATA)) == 181
    for (name, (tt, cc)) in TP.SOLID_DATA
        @test length(tt) == length(cc)
        @test all(diff(tt) .> 0)
        for i in eachindex(tt)
            s = cp_solid((species=[name], T_K=tt[i]))
            @test s.converged
            @test isapprox(s.Cpsolid, cc[i]*4.184; atol=1e-10)
        end
    end
    @test cp0_idealgas_joback((species=["N2"], T_K=77.)).Cp0_idealgas == 16.8
    @test cp0_idealgas_joback((species=["CH4"], T_K=100.)).Cp0_idealgas == 44.0
    @test cp0_idealgas_joback((species=["C2H6"], T_K=100.)).Cp0_idealgas == 4.6
    @test isapprox(cp0_idealgas_joback((species=["C3H8"], T_K=89.49)).Cp0_idealgas, -8.467; atol=1e-12)
    @test intext_linear((x=[1.,2.], y=[2.,4.], x0=2.)).y0 == 4
    @test intext_linear((x=[1.,2.], y=[2.,4.], x0=3.)).extrapolated
end

@testset "thermodynamic identities and inversion" begin
    x = [0.3,0.7]
    m = [1.2414,1.0]
    sig = [3.2992,3.7039]
    en = [89.223,150.03]
    M = [28.0134,16.0425]
    k = [0.0 0.03; 0.03 0.0]
    T, P = 298.15, 8e6
    s = evaluate_state(T,P,x,m,sig,en,M,k,"stable")
    @test s.converged
    check = evaluate_pressure(T,s.rho_mol_m3,x,m,sig,en,k)
    @test isapprox(check.P_Pa,P; rtol=1e-8)
    @test isapprox(s.Z,P/(s.rho_mol_m3*TP.R*T); rtol=1e-8)
    @test isapprox(sum(x .* s.lnphi),
                   s.Ares_J_mol/(TP.R*T)+s.Z-1-log(s.Z); atol=1e-10)
    @test isapprox(s.Hres_J_mol-T*s.Sres_PT_J_mol_K,
                   s.Ares_J_mol+TP.R*T*(s.Z-1-log(s.Z)); atol=1e-8)
    @test isapprox(s.Hres_J_mol-T*s.Sres_J_mol_K,
                   s.Ares_J_mol+TP.R*T*(s.Z-1); atol=1e-8)
    @test isapprox(s.Sres_PT_J_mol_K-s.Sres_J_mol_K,
                   TP.R*log(s.Z); atol=1e-12)
    dt = T * 1e-5
    aplus = evaluate_pressure(T+dt,s.rho_mol_m3,x,m,sig,en,k).Ares_J_mol
    aminus = evaluate_pressure(T-dt,s.rho_mol_m3,x,m,sig,en,k).Ares_J_mol
    @test isapprox(s.Sres_J_mol_K,-(aplus-aminus)/(2dt); atol=1e-6,rtol=1e-7)
    h = s.rho_mol_m3 * 1e-5
    ap = evaluate_pressure(T,s.rho_mol_m3+h,x,m,sig,en,k).Ares_J_mol
    am = evaluate_pressure(T,s.rho_mol_m3-h,x,m,sig,en,k).Ares_J_mol
    @test isapprox(s.Z-1, s.rho_mol_m3*(ap-am)/(2h*TP.R*T); atol=1e-7)
    rev = evaluate_state(T,P,reverse(x),reverse(m),reverse(sig),reverse(en),reverse(M),k,"stable")
    @test isapprox(rev.rho_mol_m3,s.rho_mol_m3; rtol=1e-10)
    @test isapprox(reverse(rev.lnphi),s.lnphi; atol=1e-9)
    q = (species=["N2","CH4"], x=x, phase="liquid", T_K=110., P_Pa=1.5e5)
    l = pcsaft_PT(q)
    @test l.converged
    if l.converged
        inv = pcsaft_Prho(merge(q,(rho_kg_m3=l.rho,)))
        @test inv.converged
        @test isapprox(inv.T,q.T_K; rtol=1e-7)
    end
end

@testset "supplied public reference states" begin
    root = normpath(joinpath(@__DIR__, "..", "data"))
    inputs = split.(readlines(joinpath(root,"public_tests_egichem.csv"))[2:end], ',')
    expected = split.(readlines(joinpath(root,"expected_results.csv"))[2:end], ',')
    pars = Dict(
        "N2" => (28.0134,1.2414,3.2992,89.223),
        "CH4" => (16.0425,1.0,3.7039,150.03),
        "propane" => (44.0956,2.0020,3.6184,208.11),
        "n-hexane" => (86.1754,3.0576,3.7983,236.77))
    for (q,e) in zip(inputs,expected)
        names = isempty(q[7]) ? [q[6]] : [q[6],q[7]]
        rows = [pars[n] for n in names]
        n = length(names)
        xx = n == 1 ? [1.] : [parse(Float64,q[5]),1-parse(Float64,q[5])]
        kk = n == 1 ? zeros(1,1) : [0.0 parse(Float64,q[8]); parse(Float64,q[8]) 0.0]
        st = evaluate_state(parse(Float64,q[3])+273.15,parse(Float64,q[4])*1e5,
            xx,[r[2] for r in rows],[r[3] for r in rows],[r[4] for r in rows],
            [r[1] for r in rows],kk,"stable")
        @test st.converged
        @test isapprox(st.rho_mol_m3,parse(Float64,e[2]); rtol=5e-4,atol=0.02)
        @test isapprox(st.Ares_J_mol,parse(Float64,e[6]); rtol=2e-3,atol=0.2)
        @test isapprox(st.Hres_J_mol,parse(Float64,e[7]); rtol=2e-3,atol=0.2)
        @test isapprox(st.Sres_J_mol_K,parse(Float64,e[8]); rtol=3e-3,atol=0.003)
    end
end

@testset "binary coexistence" begin
    m,sig,en,M = [1.2414,1.0],[3.2992,3.7039],[89.223,150.03],[28.0134,16.0425]
    k = [0.0 0.03; 0.03 0.0]
    x = [0.2,0.8]
    b = bubble_point(110.,x,m,sig,en,M,k)
    @test b.converged
    if b.converged
        @test isapprox(sum(b.y_vapor),1.; atol=1e-14)
        @test b.rho_liquid_mol_m3 > b.rho_vapor_mol_m3
        l = evaluate_state(110.,b.P_Pa,x,m,sig,en,M,k,"liquid")
        v = evaluate_state(110.,b.P_Pa,b.y_vapor,m,sig,en,M,k,"vapor")
        @test l.converged && v.converged
        @test maximum(abs.(log.(x) .+ l.lnphi .- log.(b.y_vapor) .- v.lnphi)) < 1e-6
    end
end