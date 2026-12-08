using Test
using TitanPCSAFT

const D = joinpath(@__DIR__,"..","data")
csvrows(path) = [split(line,',';keepempty=true) for line in readlines(path)[2:end]
                 if !isempty(strip(line))]

@testset "All supplied public states" begin
    parameter_rows = csvrows(joinpath(D,"component_parameters.csv"))
    params = Dict(row[1] => parse.(Float64,row[2:5]) for row in parameter_rows)
    expected = Dict(row[1] => parse.(Float64,row[2:8]) for row in
                    csvrows(joinpath(D,"expected_results.csv")))
    for row in csvrows(joinpath(D,"public_tests_egichem.csv"))
        names = isempty(row[7]) ? [row[6]] : [row[6],row[7]]
        n = length(names)
        frac = parse(Float64,row[5])
        x = n == 1 ? [1.0] : [frac,1-frac]
        data = [params[name] for name in names]
        mass = [v[1] for v in data]
        m = [v[2] for v in data]
        sigma = [v[3] for v in data]
        epsilon = [v[4] for v in data]
        k = zeros(n,n)
        n == 2 && (k[1,2] = k[2,1] = parse(Float64,row[8]))
        T = parse(Float64,row[3])+273.15
        P = parse(Float64,row[4])*1e5
        s = evaluate_state(T,P,x,m,sigma,epsilon,mass,k,"stable")
        @test s.converged
        if s.converged
            ref = expected[row[1]]
            @test isapprox(s.rho_mol_m3,ref[1];rtol=2e-4,atol=0.02)
            @test isapprox(s.rho_kg_m3,ref[2];rtol=5e-4,atol=0.01)
            @test isapprox(s.Z,ref[4];atol=1e-4)
            @test isapprox(s.Ares_J_mol,ref[5];rtol=3e-4,atol=0.05)
            @test isapprox(s.Hres_J_mol,ref[6];rtol=4e-4,atol=0.10)
            @test isapprox(s.Sres_J_mol_K,ref[7];rtol=5e-4,atol=0.003)
            back = evaluate_pressure(T,s.rho_mol_m3,x,m,sigma,epsilon,k)
            @test back.converged
            @test isapprox(back.P_Pa,P;rtol=2e-8)

            # Public entropy uses an ideal gas at the same T and density.
            @test s.Sres_J_mol_K == s.Sres_rhoT_J_mol_K
            @test isapprox(s.Hres_J_mol-T*s.Sres_J_mol_K,
                s.Ares_J_mol+TitanPCSAFT.R*T*(s.Z-1);atol=1e-8)

            # A.47 converts to the same-T,P reference used by Gibbs/fugacity.
            @test isapprox(s.Sres_PT_J_mol_K-s.Sres_J_mol_K,
                TitanPCSAFT.R*log(s.Z);atol=1e-10)
            g = s.Ares_J_mol + TitanPCSAFT.R*T*(s.Z-1-log(s.Z))
            @test isapprox(s.Hres_J_mol-T*s.Sres_PT_J_mol_K,g;atol=1e-8)
            @test isapprox(sum(x .* s.lnphi),g/(TitanPCSAFT.R*T);atol=1e-9)
        end
    end
end

@testset "Thermodynamic derivatives and dilute limit" begin
    T, rho = 270.0, 1800.0
    x = [0.3,0.7]
    m, sig, eps = [1.31,2.67],[3.1,3.9],[92.0,233.0]
    k = [0.0 0.047;0.047 0.0]
    s = evaluate_pressure(T,rho,x,m,sig,eps,k)
    h = 1e-4
    a1 = evaluate_pressure(T,rho*(1-h),x,m,sig,eps,k).Ares_J_mol
    a2 = evaluate_pressure(T,rho*(1+h),x,m,sig,eps,k).Ares_J_mol
    numeric = (a2-a1)/(2h*TitanPCSAFT.R*T)
    @test isapprox(s.Z-1,numeric;rtol=2e-6,atol=1e-8)

    # Independent fixed-density definition of the repaired entropy output.
    aT1 = evaluate_pressure(T*(1-h),rho,x,m,sig,eps,k).Ares_J_mol
    aT2 = evaluate_pressure(T*(1+h),rho,x,m,sig,eps,k).Ares_J_mol
    entropy_numeric = -(aT2-aT1)/(2h*T)
    p = TitanPCSAFT.parameters(m,sig,eps,[28.0,60.0])
    t = TitanPCSAFT.thermo(T,rho,x,p,temp -> k)
    @test t.converged
    @test isapprox(t.Sres_J_mol_K,entropy_numeric;rtol=2e-6,atol=1e-7)
    @test isapprox(t.Sres_PT_J_mol_K,
        entropy_numeric+TitanPCSAFT.R*log(t.Z);rtol=2e-6,atol=1e-7)

    dilute = evaluate_pressure(300.0,1e-5,[1.0],[1.0],[3.7],[150.0],zeros(1,1))
    @test abs(dilute.Z-1) < 1e-7
    @test abs(dilute.Ares_J_mol) < 1e-4
end

@testset "Native wrappers and preserved data" begin
    db = read_database_pcsaft((;))
    @test length(db.compdatabase) == 2
    @test length(db.compdatabase_interac) == 1
    prop = extract_species_prop((species=["N2"],))
    @test prop.species_prop[1].molmass == 0.0280134
    @test prop.species_prop[1].assoflag == -99
    @test cp0_idealgas_joback((species=["N2"],T_K=90.0)).Cp0_idealgas == 16.8
    @test cp0_idealgas_joback((species=["CH4"],T_K=90.729)).Cp0_idealgas == 43.5
    @test isapprox(cp_solid((species=["C4H10"],T_K=268.14)).Cpsolid,31.46*4.184)
    @test isapprox(cp_solid((species=["C6H6"],T_K=13.0)).Cpsolid,0.685*4.184)
    @test isapprox(cp_solid((species=["CH3CN"],T_K=220.0)).Cpsolid,17.73*4.184)
    @test isapprox(cp_solid((species=["HCN"],T_K=266.57)).Cpsolid,16.920*4.184)
    interp = intext_linear((grid_x=[0.0,1.0],grid_y=[2.0,4.0],x0=1.0))
    @test interp.y0 == 4.0
    @test interp.dydx0 == 2.0
    @test interp.d2ydx20 == 0.0
    @test resol_sys2x2((A=[2.0 1.0;1.0 3.0],B=[4.0,7.0])).X ≈ [1.0,2.0]
    q = (species=["N2","CH4"],x=[0.2,0.8],phase="liquid",T_K=90.0,P_Pa=150000.0)
    s = pcsaft_PT(q)
    @test s.converged
    if s.converged
        rt = pcsaft_rhoT(merge(q,(rho_kg_m3=s.rho,)))
        @test isapprox(rt.P,q.P_Pa;rtol=2e-8)
        inverse = pcsaft_Prho(merge(q,(rho_kg_m3=s.rho,T_guess_K=90.0)))
        @test inverse.converged
        @test isapprox(inverse.T,90.0;rtol=1e-7)
    end
    @test_throws ArgumentError extract_species_prop((species=["C2H6"],))
    @test length(read_database_pcsaft((dataset="titan2021",)).compdatabase) == 3
    paper = paper_parameters((species=["nitrogen","ethane"],))
    @test paper.species_prop[1].numseg == 1.2053
    @test paper.species_prop[2].numseg == 1.6069
    @test !association_terms((species=["H2O"],)).converged
end

@testset "Invalid inputs" begin
    @test_throws ArgumentError evaluate_pressure(0.0,1.0,[1.0],[1.0],[3.0],[100.0],zeros(1,1))
    @test_throws ArgumentError evaluate_pressure(100.0,-1.0,[1.0],[1.0],[3.0],[100.0],zeros(1,1))
    @test_throws ArgumentError evaluate_pressure(100.0,1.0,[0.8],[1.0],[3.0],[100.0],zeros(1,1))
    @test_throws ArgumentError evaluate_pressure(100.0,1.0,[1.1,-0.1],
        [1.0,1.0],[3.0,3.0],[100.0,100.0],zeros(2,2))
    @test_throws ArgumentError evaluate_pressure(100.0,1.0,[0.5,0.5],
        [1.0,1.0],[3.0,3.0],[100.0,100.0],[0.0 0.1;0.2 0.0])
    @test_throws ArgumentError cp_solid((species=["HCN"],T_K=50.0))
end