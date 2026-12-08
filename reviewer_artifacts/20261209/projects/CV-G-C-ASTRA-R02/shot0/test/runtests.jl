using Test
using PCSAFT

const RG = 8.31446261815324
const AV = 6.02214076e23

@testset "Validation and limiting behavior" begin
    m, s, e, mass = [1.0], [3.7039], [150.03], [16.0425]
    k = zeros(1,1)
    @test_throws ArgumentError evaluate_pressure(0.0, 10.0, [1.0], m, s, e, k)
    @test_throws ArgumentError evaluate_pressure(300.0, -1.0, [1.0], m, s, e, k)
    @test_throws ArgumentError evaluate_pressure(300.0, 10.0, [0.5], m, s, e, k)
    @test_throws DimensionMismatch evaluate_pressure(300.0, 10.0, [1.0], m, s, e, zeros(2,2))
    @test_throws ArgumentError evaluate_state(300.0, 0.0, [1.0], m, s, e, mass, k, "stable")
    @test_throws ArgumentError evaluate_state(300.0, 1e5, [1.0], m, s, e, mass, k, "unknown")
    q = evaluate_pressure(300.0, 0.0, [1.0], m, s, e, k)
    @test q.converged
    @test q.P_Pa == 0
    @test q.Z == 1
    @test q.Ares_J_mol == 0

    # An independent analytic hard-sphere limit.
    rho, T, sig = 5000.0, 300.0, 3.5
    eta = rho*AV*1e-30*pi/6*(0.88*sig)^3
    hs = evaluate_pressure(T, rho, [1.0], [1.0], [sig], [0.0], k)
    zcs = (1+eta+eta^2-eta^3)/(1-eta)^3
    acs = eta*(4-3*eta)/(1-eta)^2
    @test isapprox(hs.Z, zcs; rtol=2e-13)
    @test isapprox(hs.Ares_J_mol/(RG*T), acs; rtol=2e-13)
end

@testset "Thermodynamic derivatives and component ordering" begin
    T, rho = 310.0, 2200.0
    x = [0.37,0.63]
    m = [1.2414,1.0]
    s = [3.2992,3.7039]
    e = [89.223,150.03]
    mass = [28.0134,16.0425]
    k = [0.0 0.03; 0.03 0.0]
    q = evaluate_pressure(T, rho, x, m, s, e, k)
    st = evaluate_state(T, q.P_Pa, x, m, s, e, mass, k, "stable")
    @test st.converged
    @test isapprox(st.rho_mol_m3, rho; rtol=2e-9)
    @test isapprox(st.Hres_J_mol-T*st.Sres_J_mol_K,
                   st.Ares_J_mol+RG*T*(st.Z-1); atol=1e-8)
    @test isapprox(st.Hres_J_mol-T*st.Sres_TP_J_mol_K,
                   st.Gres_J_mol; atol=1e-8)
    @test isapprox(sum(x .* st.lnphi)*RG*T, st.Gres_J_mol; atol=1e-8)

    # Pressure from an independent finite difference of molar Helmholtz energy.
    dr = rho*1e-4
    ap = evaluate_pressure(T, rho+dr, x, m, s, e, k).Ares_J_mol
    am = evaluate_pressure(T, rho-dr, x, m, s, e, k).Ares_J_mol
    @test isapprox(q.Z, 1+rho*(ap-am)/(2*dr*RG*T); rtol=2e-7)

    # Enthalpy from a fixed-density temperature difference.
    dt = T*1e-4
    fp = evaluate_pressure(T+dt, rho, x, m, s, e, k).Ares_J_mol/(RG*(T+dt))
    fm = evaluate_pressure(T-dt, rho, x, m, s, e, k).Ares_J_mol/(RG*(T-dt))
    hfd = RG*T*(-T*(fp-fm)/(2*dt)+q.Z-1)
    @test isapprox(st.Hres_J_mol, hfd; rtol=2e-7, atol=1e-5)

    # Chemical potentials from extensive Helmholtz derivatives at fixed V.
    h = 2e-5
    for i in 1:2
        np, nm = copy(x), copy(x)
        np[i] += h
        nm[i] -= h
        Np, Nm = sum(np), sum(nm)
        Fp = Np*evaluate_pressure(T, rho*Np, np/Np, m, s, e, k).Ares_J_mol
        Fm = Nm*evaluate_pressure(T, rho*Nm, nm/Nm, m, s, e, k).Ares_J_mol
        mufd = (Fp-Fm)/(2*h*RG*T)
        @test isapprox(mufd, st.lnphi[i]+log(st.Z); rtol=3e-7, atol=1e-8)
    end

    perm = [2,1]
    rev = evaluate_state(T, q.P_Pa, x[perm], m[perm], s[perm], e[perm],
                         mass[perm], k[perm,perm], "stable")
    @test isapprox(rev.rho_mol_m3, st.rho_mol_m3; rtol=1e-11)
    @test isapprox(rev.lnphi, st.lnphi[perm]; rtol=1e-10, atol=1e-12)

    # A zero mole fraction retains a finite infinite-dilution coefficient.
    endpoint = evaluate_state(300.0, 1e6, [0.0,1.0], m, s, e, mass, k, "stable")
    pure = evaluate_state(300.0, 1e6, [1.0], m[2:2], s[2:2], e[2:2],
                          mass[2:2], zeros(1,1), "stable")
    @test all(isfinite, endpoint.lnphi)
    @test isapprox(endpoint.rho_mol_m3, pure.rho_mol_m3; rtol=1e-10)
    @test isapprox(endpoint.lnphi[2], pure.lnphi[1]; atol=1e-10)
end

@testset "Distinct density branches" begin
    args = (150.0, 1e6, [1.0], [1.0], [3.7039], [150.03], [16.0425], zeros(1,1))
    vapor = evaluate_state(args..., "vapor")
    liquid = evaluate_state(args..., "liquid")
    stable = evaluate_state(args..., "stable")
    @test liquid.rho_mol_m3 > vapor.rho_mol_m3
    @test vapor.root_count >= 2
    @test isapprox(stable.Gres_J_mol,
                   min(vapor.Gres_J_mol, liquid.Gres_J_mol); atol=1e-7)
end

@testset "Frozen public states" begin
    ms = [1.2414,1.0,2.0020,3.0576]
    ss = [3.2992,3.7039,3.6184,3.7983]
    es = [89.223,150.03,208.11,236.77]
    masses = [28.0134,16.0425,44.0956,86.1754]
    # T, P, component indices, x1, kij, rho, Ares, Hres, Sres(T,rho).
    rows = [
        (298.15,1e6,[1],1.0,0.0,404.64,-7.9182,-68.22,-0.1768),
        (298.15,1e7,[1],1.0,0.0,4062.73,-50.5755,-608.18,-1.8113),
        (298.15,1e6,[2],1.0,0.0,411.07,-46.8815,-163.74,-0.2367),
        (298.15,1e7,[2],1.0,0.0,4815.90,-478.8895,-1693.05,-2.7223),
        (423.15,1e6,[3],1.0,0.0,301.06,-199.8159,-615.21,-0.5170),
        (423.15,1e7,[3],1.0,0.0,5864.61,-2836.5004,-8681.56,-9.5284),
        (548.15,1e6,[4],1.0,0.0,243.31,-462.6493,-1444.48,-0.9745),
        (548.15,1e7,[4],1.0,0.0,4475.52,-5208.2323,-17111.90,-17.4778),
        (298.15,2e6,[1,2],0.5,0.03,822.09,-47.8709,-216.35,-0.4103),
        (298.15,8e6,[1,2],0.25,0.03,3561.67,-269.2326,-1067.81,-1.8976),
        (298.15,8e6,[1,2],0.5,0.03,3431.49,-177.2957,-837.18,-1.7182),
        (298.15,8e6,[1,2],0.75,0.03,3333.73,-103.8937,-651.16,-1.5698),
        (423.15,2e6,[2,3],0.5,0.0,596.37,-169.1060,-580.44,-0.5830),
        (423.15,8e6,[2,3],0.25,0.0,3259.66,-1287.0971,-4100.81,-4.1349),
        (423.15,8e6,[2,3],0.5,0.0,2751.76,-706.2933,-2441.60,-2.6569),
        (423.15,8e6,[2,3],0.75,0.0,2483.84,-339.8320,-1374.14,-1.7414),
        (548.15,2e6,[3,4],0.5,0.0,491.64,-512.7661,-1676.75,-1.2304),
        (548.15,8e6,[3,4],0.25,0.0,3525.82,-3623.4371,-11748.81,-10.6481),
        (548.15,8e6,[3,4],0.5,0.0,2820.63,-2363.0848,-7785.79,-6.7525),
        (548.15,8e6,[3,4],0.75,0.0,2363.49,-1472.5881,-5068.77,-4.4211)
    ]
    for row in rows
        T,P,ids,x1,k12,rho,a,h,s = row
        n = length(ids)
        x = n == 1 ? [1.0] : [x1,1-x1]
        k = n == 1 ? zeros(1,1) : [0.0 k12; k12 0.0]
        state = evaluate_state(T,P,x,ms[ids],ss[ids],es[ids],masses[ids],k,"stable")
        @test state.converged
        @test isapprox(state.rho_mol_m3,rho; rtol=3e-4,atol=0.1)
        @test isapprox(state.Ares_J_mol,a; rtol=1e-3,atol=0.1)
        @test isapprox(state.Hres_J_mol,h; rtol=1e-3,atol=1.0)
        @test isapprox(state.Sres_J_mol_K,s; rtol=3e-3,atol=0.02)
    end
end

@testset "Binary bubble coexistence" begin
    T = 330.0
    x = [0.5,0.5]
    m = [2.0020,3.0576]
    s = [3.6184,3.7983]
    e = [208.11,236.77]
    mass = [44.0956,86.1754]
    k = zeros(2,2)
    b = bubble_point(T,x,m,s,e,mass,k)
    @test b.converged
    if b.converged
        @test isapprox(sum(b.y_vapor),1.0; atol=1e-14)
        @test b.rho_liquid_mol_m3 > b.rho_vapor_mol_m3
        @test b.max_log_fugacity_residual < 2e-7
        pl = evaluate_pressure(T,b.rho_liquid_mol_m3,x,m,s,e,k)
        pv = evaluate_pressure(T,b.rho_vapor_mol_m3,b.y_vapor,m,s,e,k)
        @test isapprox(pl.P_Pa,b.P_Pa; rtol=2e-8)
        @test isapprox(pv.P_Pa,b.P_Pa; rtol=2e-8)
    end
end