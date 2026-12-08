using Test
using TitanPCSAFT

const TP = TitanPCSAFT
const m = [1.2414,1.0]
const sigma = [3.2992,3.7039]
const epsK = [89.223,150.030]
const mass = [28.0134,16.0425]
const kij = [0.0 0.03;0.03 0.0]

@testset "Thermodynamic identities and component permutation" begin
    x = [0.25,0.75]
    T,P = 298.15,8e6
    s = evaluate_state(T,P,x,m,sigma,epsK,mass,kij,"stable")
    @test s.converged
    r = evaluate_pressure(T,s.rho_mol_m3,x,m,sigma,epsK,kij)
    @test r.P_Pa ≈ P rtol=1e-8
    @test s.Z ≈ 1+s.rho_mol_m3*TP.Navo*1e-30*s.da_dn rtol=1e-9
    @test s.Hres_J_mol ≈ s.Ares_J_mol+T*s.Sres_J_mol_K+TP.R*T*(s.Z-1) rtol=1e-10
    @test s.Sres_PT_J_mol_K ≈ s.Sres_J_mol_K+TP.R*log(s.Z) rtol=1e-12
    @test sum(x.*s.muskT_k) ≈ s.a_reduced+s.Z-1 rtol=1e-10
    rev = evaluate_state(T,P,reverse(x),reverse(m),reverse(sigma),
        reverse(epsK),reverse(mass),kij,"stable")
    @test rev.rho_mol_m3 ≈ s.rho_mol_m3 rtol=1e-9
    @test reverse(rev.lnphi) ≈ s.lnphi rtol=1e-9
    dilute = evaluate_pressure(350.0,1e-5,x,m,sigma,epsK,kij)
    @test dilute.Z ≈ 1.0 atol=1e-8
end

@testset "Source correlations and validation" begin
    @test cp0_idealgas_joback((species=["N2"],T_K=90.0)).Cp0_idealgas == 16.8
    @test cp0_idealgas_joback((species=["CH4"],T_K=100.0)).Cp0_idealgas ≈ 44.0
    @test cp0_idealgas_joback((species=["C2H6"],T_K=90.36)).Cp0_idealgas ≈ 2.6
    @test cp_solid((species=["C6H6"],T_K=280.0)).Cpsolid ≈ 31.59*4.184
    @test cp_solid((species=["C4H10"],T_K=12.73)).Cpsolid ≈ 0.484*4.184
    z = intext_linear((grid_x=[0.,1.],grid_y=[2.,4.],x0=1.))
    @test z.y0 == 4.0
    @test z.dydx0 == 2.0
    @test resol_sys2x2((A=[2. 0.;0. 4.],B=[6.,8.])).X == [3.,2.]
    @test_throws ArgumentError evaluate_pressure(0.0,1.0,[1.],[1.],[3.],[100.],zeros(1,1))
    @test_throws ArgumentError evaluate_pressure(100.,1.,[0.2],[1.],[3.],[100.],zeros(1,1))
    @test_throws ArgumentError pcsaft_PT((species=["C2H6"],x=[1.],phase="liquid",T_K=90.,P_Pa=1.5e5))
    @test length(read_database_pcsaft((;)).compdatabase) == 2
end

@testset "Supplied 20 public states" begin
    root = normpath(joinpath(@__DIR__,"..","data"))
    pars = Dict{String,Vector{Float64}}()
    for line in readlines(joinpath(root,"component_parameters.csv"))[2:end]
        v = split(line,",")
        pars[v[1]] = parse.(Float64,v[2:5])
    end
    cases = readlines(joinpath(root,"public_tests_egichem.csv"))[2:end]
    refs = readlines(joinpath(root,"expected_results.csv"))[2:end]
    for (line,refline) in zip(cases,refs)
        v,w = split(line,","),split(refline,",")
        names = isempty(v[7]) ? [v[6]] : [v[6],v[7]]
        pp = [pars[n] for n in names]
        xx = length(names) == 1 ? [1.] : [parse(Float64,v[5]),1-parse(Float64,v[5])]
        kk = zeros(length(names),length(names))
        if length(names) == 2
            kk[1,2] = kk[2,1] = parse(Float64,v[8])
        end
        s = evaluate_state(parse(Float64,v[3])+273.15,parse(Float64,v[4])*1e5,
            xx,[z[2] for z in pp],[z[3] for z in pp],[z[4] for z in pp],
            [z[1] for z in pp],kk,"stable")
        @test s.converged
        @test s.rho_mol_m3 ≈ parse(Float64,w[2]) rtol=3e-3
        @test s.Z ≈ parse(Float64,w[5]) atol=8e-4
        @test s.Ares_J_mol ≈ parse(Float64,w[6]) rtol=5e-3 atol=0.2
        @test s.Hres_J_mol ≈ parse(Float64,w[7]) rtol=5e-3 atol=0.2
        @test s.Sres_J_mol_K ≈ parse(Float64,w[8]) rtol=8e-3 atol=0.01
    end
end

# Optional slower VLE verification: PCSAFT_TEST_BUBBLE=1.
if get(ENV,"PCSAFT_TEST_BUBBLE","0") == "1"
    @testset "Binary fugacity equality" begin
        x = [0.2,0.8]
        b = bubble_point(110.,x,m,sigma,epsK,mass,kij)
        @test b.converged
        if b.converged
            @test sum(b.y_vapor) ≈ 1.0 atol=1e-12
            @test b.rho_liquid_mol_m3 > b.rho_vapor_mol_m3
            l = evaluate_state(110.,b.P_Pa,x,m,sigma,epsK,mass,kij,"liquid")
            v = evaluate_state(110.,b.P_Pa,b.y_vapor,m,sigma,epsK,mass,kij,"vapor")
            @test log.(x)+l.lnphi ≈ log.(b.y_vapor)+v.lnphi atol=2e-7
        end
    end
end