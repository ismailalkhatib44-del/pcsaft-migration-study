using Test
using TitanPCSAFT

const m = [1.2414,1.0]
const sigma = [3.2992,3.7039]
const epsK = [89.223,150.03]
const mass = [28.0134,16.0425]
const kij = [0.0 0.03; 0.03 0.0]

@testset "Validation and source data" begin
    @test_throws ArgumentError evaluate_state(0,1e5,[0.2,0.8],m,sigma,epsK,mass,kij,"vapor")
    @test_throws ArgumentError evaluate_pressure(90,100,[0.2,0.9],m,sigma,epsK,kij)
    @test_throws ArgumentError evaluate_pressure(90,100,[0.2,0.8],m,sigma,epsK,[0.0 0.1; 0.0 0.0])
    @test_throws ArgumentError pcsaft_PT((species=["N2","C2H6"],x=[0.2,0.8],
                                        phase="liquid",T_K=90.0,P_Pa=1.5e5))
    db = read_database_pcsaft((;))
    @test length(db.compdatabase) == 2
    @test db.compdatabase[1].molmass == 0.0280134
    @test db.compdatabase[2].assoflag == 0
    @test cp_solid((species=["C4H10"],T_K=268.14)).Cpsolid ≈ 31.46*4.184
    @test cp_solid((species=["CH3CN"],T_K=220.0)).Cpsolid ≈ 17.73*4.184
    @test cp0_idealgas_joback((species=["N2"],T_K=77.0)).Cp0_idealgas == 16.8
    @test cp0_idealgas_joback((species=["CH4"],T_K=100.0)).Cp0_idealgas ≈ 44.0
    @test !resol_sys2x2((A=[1.0 2.0; 2.0 4.0],B=[1.,2.])).converged
    @test intext_linear((x=[1.,2.],y=[3.,5.],x0=2.)).y0 == 5
end

@testset "Thermodynamic identities and original binary examples" begin
    for phase in ("vapor","liquid")
        s = evaluate_state(90.0,1.5e5,[0.2,0.8],m,sigma,epsK,mass,kij,phase)
        @test s.converged
        p = evaluate_pressure(90.0,s.rho_mol_m3,[0.2,0.8],m,sigma,epsK,kij)
        @test p.P_Pa ≈ 1.5e5 rtol=1e-8
        @test sum([0.2,0.8].*s.lnphi) ≈
              s.Ares_J_mol/(TitanPCSAFT.R*90)+(s.Z-1)-log(s.Z) atol=1e-9
        @test s.Hres_J_mol-90*s.Sres_J_mol_K ≈
              s.Ares_J_mol+TitanPCSAFT.R*90*(s.Z-1-log(s.Z)) atol=1e-7
        h = 90e-4
        a1 = evaluate_pressure(90-h,s.rho_mol_m3,[0.2,0.8],m,sigma,epsK,kij).Ares_J_mol
        a2 = evaluate_pressure(90+h,s.rho_mol_m3,[0.2,0.8],m,sigma,epsK,kij).Ares_J_mol
        href = s.Ares_J_mol-90*(a2-a1)/(2h)+TitanPCSAFT.R*90*(s.Z-1)
        @test s.Hres_J_mol ≈ href rtol=1e-6
    end
    q = (species=["N2","CH4"],x=[0.2,0.8],phase="liquid",T_K=90.0,P_Pa=1.5e5)
    s = pcsaft_PT(q)
    back = pcsaft_Prho(merge(q,(rho_kg_m3=s.rho,)))
    @test back.converged
    @test back.T ≈ 90.0 rtol=1e-7
    @test alphaV(q).converged
    @test cpcv_ssound(q).converged
    ternary = pcsaft_demo((dataset="cordier2021",))
    @test ternary.ternary.converged
end

@testset "Binary coexistence" begin
    b = bubble_point(110.0,[0.2,0.8],m,sigma,epsK,mass,kij)
    @test b.converged
    if b.converged
        @test sum(b.y_vapor) ≈ 1
        @test b.rho_liquid_mol_m3 > b.rho_vapor_mol_m3
        l = evaluate_state(110.0,b.P_Pa,[0.2,0.8],m,sigma,epsK,mass,kij,"liquid")
        v = evaluate_state(110.0,b.P_Pa,b.y_vapor,m,sigma,epsK,mass,kij,"vapor")
        @test maximum(abs.(log.([0.2,0.8])+l.lnphi-log.(b.y_vapor)-v.lnphi)) < 1e-7
    end
end

@testset "Supplied rounded public references" begin
    root = joinpath(@__DIR__,"..","data")
    params = Dict{String,Vector{Float64}}()
    for line in readlines(joinpath(root,"component_parameters.csv"))[2:end]
        c = split(line,',')
        params[c[1]] = parse.(Float64,c[2:5])
    end
    cases = readlines(joinpath(root,"public_tests_egichem.csv"))[2:end]
    refs = readlines(joinpath(root,"expected_results.csv"))[2:end]
    for (line,ref) in zip(cases,refs)
        c,r = split(line,','),split(ref,',')
        names = isempty(c[7]) ? [c[6]] : [c[6],c[7]]
        pp = [params[n] for n in names]
        xx = length(names) == 1 ? [1.0] : [parse(Float64,c[5]),1-parse(Float64,c[5])]
        kk = zeros(length(names),length(names))
        if length(names) == 2
            kk[1,2] = kk[2,1] = parse(Float64,c[8])
        end
        T,P = parse(Float64,c[3])+273.15,parse(Float64,c[4])*1e5
        s = evaluate_state(T,P,xx,[p[2] for p in pp],[p[3] for p in pp],
                           [p[4] for p in pp],[p[1] for p in pp],kk,"stable")
        @test s.converged
        @test s.rho_mol_m3 ≈ parse(Float64,r[2]) rtol=0.02
        @test s.Z ≈ parse(Float64,r[5]) atol=0.005
        @test s.Ares_J_mol ≈ parse(Float64,r[6]) rtol=0.03 atol=0.1
        @test s.Hres_J_mol ≈ parse(Float64,r[7]) rtol=0.03 atol=0.2
        @test s.Sres_J_mol_K ≈ parse(Float64,r[8]) rtol=0.03 atol=0.005
    end
end