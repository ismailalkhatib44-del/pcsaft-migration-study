using Test
using PCSAFT

const GAS_R = 8.31446261815324

# Validation fixtures only; the implementation takes explicit parameters.
const COMPONENTS = Dict(
    "N2" => (mass=28.0134, m=1.2414, sigma=3.2992, epsilon=89.223),
    "CH4" => (mass=16.0425, m=1.0000, sigma=3.7039, epsilon=150.030),
    "propane" => (mass=44.0956, m=2.0020, sigma=3.6184, epsilon=208.110),
    "n-hexane" => (mass=86.1754, m=3.0576, sigma=3.7983, epsilon=236.770)
)

function parameters(names, k=0.0)
    c = [COMPONENTS[name] for name in names]
    kij = zeros(length(c),length(c))
    if length(c) == 2
        kij[1,2] = k
        kij[2,1] = k
    end
    return (m=[v.m for v in c], sigma=[v.sigma for v in c],
            epsilon=[v.epsilon for v in c], mass=[v.mass for v in c], kij=kij)
end

state(T,P,x,p,phase="stable") =
    evaluate_state(T,P,x,p.m,p.sigma,p.epsilon,p.mass,p.kij,phase)

pressure(T,rho,x,p) =
    evaluate_pressure(T,rho,x,p.m,p.sigma,p.epsilon,p.kij)

bubble(T,x,p) =
    bubble_point(T,x,p.m,p.sigma,p.epsilon,p.mass,p.kij)

# Supplied public results, converted to K and Pa.
# Columns: components, T, P, x1, kij, density, Z, Ares, Hres, Srho.
const PUBLIC_ROWS = [
    ("N2","",298.15,1.0e6,1.0,0.0,404.64,0.9969,-7.9182,-68.22,-0.1768),
    ("N2","",298.15,1.0e7,1.0,0.0,4062.73,0.9929,-50.5755,-608.18,-1.8113),
    ("CH4","",298.15,1.0e6,1.0,0.0,411.07,0.9813,-46.8815,-163.74,-0.2367),
    ("CH4","",298.15,1.0e7,1.0,0.0,4815.90,0.8376,-478.8895,-1693.05,-2.7223),
    ("propane","",423.15,1.0e6,1.0,0.0,301.06,0.9441,-199.8159,-615.21,-0.5170),
    ("propane","",423.15,1.0e7,1.0,0.0,5864.61,0.4847,-2836.5004,-8681.56,-9.5284),
    ("n-hexane","",548.15,1.0e6,1.0,0.0,243.31,0.9018,-462.6493,-1444.48,-0.9745),
    ("n-hexane","",548.15,1.0e7,1.0,0.0,4475.52,0.4903,-5208.2323,-17111.90,-17.4778),
    ("N2","CH4",298.15,2.0e6,0.5,0.03,822.09,0.9814,-47.8709,-216.35,-0.4103),
    ("N2","CH4",298.15,8.0e6,0.25,0.03,3561.67,0.9061,-269.2326,-1067.81,-1.8976),
    ("N2","CH4",298.15,8.0e6,0.5,0.03,3431.49,0.9405,-177.2957,-837.18,-1.7182),
    ("N2","CH4",298.15,8.0e6,0.75,0.03,3333.73,0.9680,-103.8937,-651.16,-1.5698),
    ("CH4","propane",423.15,2.0e6,0.5,0.0,596.37,0.9532,-169.1060,-580.44,-0.5830),
    ("CH4","propane",423.15,8.0e6,0.25,0.0,3259.66,0.6976,-1287.0971,-4100.81,-4.1349),
    ("CH4","propane",423.15,8.0e6,0.5,0.0,2751.76,0.8263,-706.2933,-2441.60,-2.6569),
    ("CH4","propane",423.15,8.0e6,0.75,0.0,2483.84,0.9155,-339.8320,-1374.14,-1.7414),
    ("propane","n-hexane",548.15,2.0e6,0.5,0.0,491.64,0.8926,-512.7661,-1676.75,-1.2304),
    ("propane","n-hexane",548.15,8.0e6,0.25,0.0,3525.82,0.4978,-3623.4371,-11748.81,-10.6481),
    ("propane","n-hexane",548.15,8.0e6,0.5,0.0,2820.63,0.6223,-2363.0848,-7785.79,-6.7525),
    ("propane","n-hexane",548.15,8.0e6,0.75,0.0,2363.49,0.7427,-1472.5881,-5068.77,-4.4211)
]

@testset "Public reference states" begin
    for row in PUBLIC_ROWS
        c1,c2,T,P,x1,k,erho,eZ,eA,eH,eS = row
        names = isempty(c2) ? [c1] : [c1,c2]
        x = isempty(c2) ? [1.0] : [x1,1.0-x1]
        p = parameters(names,k)
        s = state(T,P,x,p)
        @test s.converged
        if s.converged
            @test isapprox(s.rho_mol_m3,erho; rtol=6.0e-4,atol=0.03)
            @test isapprox(s.Z,eZ; rtol=2.0e-4,atol=8.0e-5)
            @test isapprox(s.Ares_J_mol,eA; rtol=2.0e-3,atol=0.05)
            @test isapprox(s.Hres_J_mol,eH; rtol=2.0e-3,atol=0.3)
            @test isapprox(s.Sres_J_mol_K,eS; rtol=5.0e-3,atol=0.003)
            back = pressure(T,s.rho_mol_m3,x,p)
            @test back.converged
            @test isapprox(back.P_Pa,P; rtol=2.0e-8,atol=3.0e-5)
            @test isapprox(s.Gres_J_mol,
                           s.Hres_J_mol-T*s.Sres_PT_J_mol_K;
                           rtol=2.0e-11,atol=2.0e-8)
            @test isapprox(sum(x .* s.lnphi)*GAS_R*T,
                           s.Gres_J_mol; rtol=2.0e-11,atol=2.0e-8)
        end
    end
end

@testset "Zero density, dilute limit, and validation" begin
    p = parameters(["CH4"])
    z = pressure(300.0,0.0,[1.0],p)
    @test z.converged
    @test z.P_Pa == 0.0
    @test z.Z == 1.0
    @test z.Ares_J_mol == 0.0
    d = pressure(300.0,1.0e-6,[1.0],p)
    @test d.converged
    @test isapprox(d.Z,1.0; atol=1.0e-8)
    @test isapprox(d.P_Pa,1.0e-6*GAS_R*300.0; rtol=1.0e-8)

    @test_throws ArgumentError pressure(0.0,1.0,[1.0],p)
    @test_throws ArgumentError pressure(300.0,-1.0,[1.0],p)
    @test_throws ArgumentError pressure(300.0,1.0,[0.8],p)
    @test_throws ArgumentError state(300.0,0.0,[1.0],p)
    @test_throws ArgumentError state(300.0,1.0e5,[1.0],p,"unknown")
    @test_throws ArgumentError evaluate_pressure(
        300.0,1.0,[0.5,0.5],[1.0,2.0],[3.0,3.5],[100.0,200.0],
        [0.0 0.1; 0.0 0.0])
    @test_throws ArgumentError evaluate_pressure(
        300.0,1.0,[1.0],[0.0],[3.0],[100.0],zeros(1,1))

    # Valid noninteger segment numbers below one must remain supported.
    s = evaluate_pressure(300.0,100.0,[1.0],[0.9285],[3.4784],
                          [122.23],zeros(1,1))
    @test s.converged
end

@testset "Thermodynamic derivatives and permutation" begin
    p = parameters(["CH4","propane"],0.013)
    T = 423.15
    rho = 1500.0
    x = [0.37,0.63]
    v = pressure(T,rho,x,p)
    @test v.converged
    s = state(T,v.P_Pa,x,p)
    @test s.converged
    @test isapprox(s.rho_mol_m3,rho; rtol=2.0e-8)

    dr = rho*1.0e-5
    ap = pressure(T,rho+dr,x,p).Ares_J_mol
    am = pressure(T,rho-dr,x,p).Ares_J_mol
    pfd = rho*GAS_R*T+rho^2*(ap-am)/(2.0*dr)
    @test isapprox(pfd,v.P_Pa; rtol=3.0e-7,atol=0.01)

    dt = 0.002
    atp = pressure(T+dt,rho,x,p).Ares_J_mol
    atm = pressure(T-dt,rho,x,p).Ares_J_mol
    sfd = -(atp-atm)/(2.0*dt)
    @test isapprox(sfd,s.Sres_J_mol_K; rtol=2.0e-7,atol=2.0e-6)

    # Differentiate total residual Helmholtz energy at fixed volume.
    dn = 1.0e-5
    for k in 1:2
        np = copy(x)
        nm = copy(x)
        np[k] += dn
        nm[k] -= dn
        ntp = sum(np)
        ntm = sum(nm)
        fp = ntp*pressure(T,rho*ntp,np/ntp,p).Ares_J_mol
        fm = ntm*pressure(T,rho*ntm,nm/ntm,p).Ares_J_mol
        lnphifd = (fp-fm)/(2.0*dn*GAS_R*T)-log(v.Z)
        @test isapprox(lnphifd,s.lnphi[k]; rtol=2.0e-6,atol=2.0e-7)
    end

    perm = [2,1]
    rev = evaluate_state(T,v.P_Pa,x[perm],p.m[perm],p.sigma[perm],
                         p.epsilon[perm],p.mass[perm],p.kij[perm,perm],"stable")
    @test rev.converged
    @test isapprox(rev.rho_mol_m3,s.rho_mol_m3; rtol=1.0e-10)
    @test isapprox(rev.lnphi,s.lnphi[perm]; rtol=1.0e-9,atol=1.0e-10)

    endpoint = state(300.0,1.0e6,[1.0,0.0],p)
    pure = state(300.0,1.0e6,[1.0],parameters(["CH4"]))
    @test endpoint.converged && pure.converged
    @test isapprox(endpoint.rho_mol_m3,pure.rho_mol_m3; rtol=1.0e-9)
    @test all(isfinite,endpoint.lnphi)
end

@testset "Pure saturation and binary bubble closure" begin
    purep = parameters(["CH4"])
    b = bubble(150.0,[1.0],purep)
    @test b.converged
    if b.converged
        L = state(150.0,b.P_Pa,[1.0],purep,"liquid")
        V = state(150.0,b.P_Pa,[1.0],purep,"vapor")
        @test L.converged && V.converged
        @test L.rho_mol_m3 > V.rho_mol_m3
        @test abs(L.lnphi[1]-V.lnphi[1]) < 2.0e-7
    end

    p = parameters(["propane","n-hexane"])
    x = [0.5,0.5]
    b = bubble(330.0,x,p)
    @test b.converged
    if b.converged
        @test b.P_Pa > 0.0
        @test isapprox(sum(b.y_vapor),1.0; atol=1.0e-14)
        @test all(v -> v > 0.0,b.y_vapor)
        L = state(330.0,b.P_Pa,x,p,"liquid")
        V = state(330.0,b.P_Pa,b.y_vapor,p,"vapor")
        @test L.converged && V.converged
        @test isapprox(L.rho_mol_m3,b.rho_liquid_mol_m3; rtol=2.0e-7)
        @test isapprox(V.rho_mol_m3,b.rho_vapor_mol_m3; rtol=2.0e-7)
        @test maximum(abs.(log.(x)+L.lnphi-log.(b.y_vapor)-V.lnphi)) < 2.0e-6
    end

    # Supercritical pure methane cannot yield distinct saturation phases.
    no_sat = bubble(400.0,[1.0],purep)
    @test !no_sat.converged
end