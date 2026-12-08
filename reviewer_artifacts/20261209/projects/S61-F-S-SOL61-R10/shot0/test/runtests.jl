using Test
using PCSAFT

const methane = ([1.0], [3.7039], [150.030], [16.0425])
const propane = ([2.0020], [3.6184], [208.110], [44.0956])
const hexane = ([3.0576], [3.7983], [236.770], [86.1754])
const nitrogen = ([1.2414], [3.2992], [89.223], [28.0134])

function state(T, P, x, components, k, phase="stable")
    m = [c[1][1] for c in components]
    s = [c[2][1] for c in components]
    e = [c[3][1] for c in components]
    mass = [c[4][1] for c in components]
    return evaluate_state(T, P, x, m, s, e, mass, k, phase)
end

@testset "Input boundary" begin
    @test_throws ArgumentError evaluate_pressure(
        0.0, 100.0, [1.0], methane[1], methane[2], methane[3], zeros(1,1))
    @test_throws ArgumentError evaluate_pressure(
        300.0, -1.0, [1.0], methane[1], methane[2], methane[3], zeros(1,1))
    @test_throws ArgumentError evaluate_pressure(
        300.0, 1.0, [0.7], methane[1], methane[2], methane[3], zeros(1,1))
    @test_throws DimensionMismatch evaluate_pressure(
        300.0, 1.0, [1.0], [1.0, 2.0], methane[2], methane[3], zeros(1,1))
    @test_throws ArgumentError evaluate_pressure(
        300.0, 1.0, [0.5,0.5], [1.0,2.0], [3.7,3.6], [150.0,208.0],
        [0.0 0.1; 0.0 0.0])
    @test_throws ArgumentError state(300.0, 0.0, [1.0], [methane], zeros(1,1))
end

@testset "Helmholtz identities and dilute limit" begin
    m, s, e, mass = methane
    k = zeros(1,1)
    zero_state = evaluate_pressure(300.0, 0.0, [1.0], m, s, e, k)
    @test zero_state.converged
    @test zero_state.P_Pa == 0.0
    @test zero_state.Z == 1.0
    @test zero_state.Ares_J_mol == 0.0

    dilute = evaluate_pressure(300.0, 1.0e-8, [1.0], m, s, e, k)
    @test isapprox(dilute.Z, 1.0; atol=1.0e-10)
    rho = 4000.0
    h = rho*1.0e-5
    c = evaluate_pressure(300.0, rho, [1.0], m, s, e, k)
    plus = evaluate_pressure(300.0, rho+h, [1.0], m, s, e, k)
    minus = evaluate_pressure(300.0, rho-h, [1.0], m, s, e, k)
    numerical_z = 1.0+rho*(plus.Ares_J_mol-minus.Ares_J_mol)/(2.0*h*R*300.0)
    @test isapprox(c.Z, numerical_z; rtol=1.0e-8)

    t = evaluate_state(300.0, c.P_Pa, [1.0], m, s, e, mass, k, "stable")
    @test t.converged
    @test isapprox(t.rho_mol_m3, rho; rtol=1.0e-8)
    @test isapprox(t.Z, c.P_Pa/(rho*R*300.0); rtol=1.0e-9)
    @test isapprox(t.lnphi[1],
        t.Ares_J_mol/(R*300.0)+t.Z-1.0-log(t.Z); atol=1.0e-12)
    @test isapprox(t.Sres_J_mol_K,
        (t.Hres_J_mol-t.Ares_J_mol)/300.0-R*(t.Z-1.0); atol=1.0e-10)
    @test isapprox(t.Sres_PT_J_mol_K,
        t.Sres_J_mol_K+R*log(t.Z); atol=1.0e-12)

    dt = 0.003
    ap = evaluate_pressure(300.0+dt, rho, [1.0], m, s, e, k).Ares_J_mol
    am = evaluate_pressure(300.0-dt, rho, [1.0], m, s, e, k).Ares_J_mol
    @test isapprox(t.Sres_J_mol_K, -(ap-am)/(2.0*dt); rtol=2.0e-7)
end

@testset "Component permutation and composition derivatives" begin
    x = [0.35,0.65]
    m = [1.0,2.0020]
    s = [3.7039,3.6184]
    e = [150.030,208.110]
    mass = [16.0425,44.0956]
    k = [0.0 0.02; 0.02 0.0]
    t = evaluate_state(423.15, 4.0e6, x, m, s, e, mass, k, "stable")
    u = evaluate_state(423.15, 4.0e6, reverse(x), reverse(m), reverse(s),
                       reverse(e), reverse(mass), k[[2,1],[2,1]], "stable")
    @test t.converged && u.converged
    @test isapprox(t.rho_mol_m3, u.rho_mol_m3; rtol=1.0e-10)
    @test isapprox(t.Hres_J_mol, u.Hres_J_mol; rtol=1.0e-10)
    @test isapprox(t.lnphi, reverse(u.lnphi); rtol=1.0e-10)
    @test isapprox(sum(x .* t.lnphi),
        t.Ares_J_mol/(R*423.15)+t.Z-1.0-log(t.Z); atol=1.0e-10)

    # Direct molecule-number derivative of N*a(T,N/V,n/N).
    rho = t.rho_mol_m3
    delta = 1.0e-5
    for i in 1:2
        function total_residual(change)
            amounts = copy(x)
            amounts[i] += change
            total = sum(amounts)
            c = evaluate_pressure(423.15, rho*total, amounts/total, m, s, e, k)
            return total*c.Ares_J_mol/(R*423.15)
        end
        mu = (total_residual(delta)-total_residual(-delta))/(2.0*delta)
        @test isapprox(mu-log(t.Z), t.lnphi[i]; atol=1.0e-7)
    end
end

# Public rows are validation fixtures only; no production path consults them.
# (components, T/K, P/Pa, x1, rho, Ares, Hres, Sres at fixed T,V).
const PUBLIC_ROWS = [
    ([nitrogen], 298.15, 1.0e6, 1.0, 404.64, -7.9182, -68.22, -0.1768),
    ([nitrogen], 298.15, 1.0e7, 1.0, 4062.73, -50.5755, -608.18, -1.8113),
    ([methane], 298.15, 1.0e6, 1.0, 411.07, -46.8815, -163.74, -0.2367),
    ([methane], 298.15, 1.0e7, 1.0, 4815.90, -478.8895, -1693.05, -2.7223),
    ([propane], 423.15, 1.0e6, 1.0, 301.06, -199.8159, -615.21, -0.5170),
    ([propane], 423.15, 1.0e7, 1.0, 5864.61, -2836.5004, -8681.56, -9.5284),
    ([hexane], 548.15, 1.0e6, 1.0, 243.31, -462.6493, -1444.48, -0.9745),
    ([hexane], 548.15, 1.0e7, 1.0, 4475.52, -5208.2323, -17111.90, -17.4778),
    ([nitrogen,methane], 298.15, 2.0e6, 0.5, 822.09, -47.8709, -216.35, -0.4103),
    ([nitrogen,methane], 298.15, 8.0e6, 0.25, 3561.67, -269.2326, -1067.81, -1.8976),
    ([nitrogen,methane], 298.15, 8.0e6, 0.5, 3431.49, -177.2957, -837.18, -1.7182),
    ([nitrogen,methane], 298.15, 8.0e6, 0.75, 3333.73, -103.8937, -651.16, -1.5698),
    ([methane,propane], 423.15, 2.0e6, 0.5, 596.37, -169.1060, -580.44, -0.5830),
    ([methane,propane], 423.15, 8.0e6, 0.25, 3259.66, -1287.0971, -4100.81, -4.1349),
    ([methane,propane], 423.15, 8.0e6, 0.5, 2751.76, -706.2933, -2441.60, -2.6569),
    ([methane,propane], 423.15, 8.0e6, 0.75, 2483.84, -339.8320, -1374.14, -1.7414),
    ([propane,hexane], 548.15, 2.0e6, 0.5, 491.64, -512.7661, -1676.75, -1.2304),
    ([propane,hexane], 548.15, 8.0e6, 0.25, 3525.82, -3623.4371, -11748.81, -10.6481),
    ([propane,hexane], 548.15, 8.0e6, 0.5, 2820.63, -2363.0848, -7785.79, -6.7525),
    ([propane,hexane], 548.15, 8.0e6, 0.75, 2363.49, -1472.5881, -5068.77, -4.4211)
]

@testset "Supplied public states" begin
    for (j, row) in enumerate(PUBLIC_ROWS)
        components, T, P, x1, rho, ar, hr, sr = row
        n = length(components)
        x = n == 1 ? [1.0] : [x1,1.0-x1]
        k = zeros(n,n)
        if 9 <= j <= 12
            k[1,2] = k[2,1] = 0.03
        end
        t = state(T, P, x, components, k)
        @test t.converged
        @test isapprox(t.rho_mol_m3, rho; rtol=0.003)
        @test isapprox(t.Ares_J_mol, ar; rtol=0.004, atol=0.02)
        @test isapprox(t.Hres_J_mol, hr; rtol=0.004, atol=0.1)
        @test isapprox(t.Sres_J_mol_K, sr; rtol=0.006, atol=0.003)
    end
end

@testset "Pure and binary vapor-liquid equilibrium" begin
    pure = bubble_point(150.0, [1.0], methane[1], methane[2],
                        methane[3], methane[4], zeros(1,1))
    @test pure.converged
    if pure.converged
        l = state(150.0, pure.P_Pa, [1.0], [methane], zeros(1,1), "liquid")
        v = state(150.0, pure.P_Pa, [1.0], [methane], zeros(1,1), "vapor")
        @test l.converged && v.converged
        @test l.rho_mol_m3 > v.rho_mol_m3
        @test isapprox(l.lnphi, v.lnphi; atol=2.0e-7)
    end

    x = [0.5,0.5]
    m = [2.0020,3.0576]
    s = [3.6184,3.7983]
    e = [208.110,236.770]
    mass = [44.0956,86.1754]
    k = zeros(2,2)
    b = bubble_point(300.0, x, m, s, e, mass, k)
    @test b.converged
    if b.converged
        @test isapprox(sum(b.y_vapor), 1.0; atol=1.0e-14)
        @test b.rho_liquid_mol_m3 > b.rho_vapor_mol_m3
        l = evaluate_state(300.0, b.P_Pa, x, m, s, e, mass, k, "liquid")
        v = evaluate_state(300.0, b.P_Pa, b.y_vapor, m, s, e, mass, k, "vapor")
        @test l.converged && v.converged
        @test maximum(abs.(log.(x)+l.lnphi-log.(b.y_vapor)-v.lnphi)) < 3.0e-7
    end

    supercritical = bubble_point(500.0, [1.0], methane[1], methane[2],
                                 methane[3], methane[4], zeros(1,1))
    @test !supercritical.converged
end