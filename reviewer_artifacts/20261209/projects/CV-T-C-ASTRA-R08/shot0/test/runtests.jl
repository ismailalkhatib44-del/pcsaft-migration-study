using Test
using TitanPCSAFT

# Explicit supplied parameters; these values are used only by tests.
const COMPONENTS = (
    (28.0134, 1.2414, 3.2992, 89.223),
    (16.0425, 1.0000, 3.7039, 150.030),
    (44.0956, 2.0020, 3.6184, 208.110),
    (86.1754, 3.0576, 3.7983, 236.770),
)

function inputs(ids, x, interaction=0.0)
    M = [COMPONENTS[i][1] for i in ids]
    m = [COMPONENTS[i][2] for i in ids]
    s = [COMPONENTS[i][3] for i in ids]
    e = [COMPONENTS[i][4] for i in ids]
    k = zeros(length(ids), length(ids))
    if length(ids) == 2
        k[1, 2] = interaction
        k[2, 1] = interaction
    end
    return (x=x, M=M, m=m, s=s, e=e, k=k)
end

function state(T, P, p, phase="stable")
    return evaluate_state(T, P, p.x, p.m, p.s, p.e, p.M, p.k, phase)
end

# Columns: density, Z, Ares, Hres, Sres.
# Public displays are rounded; tolerances reflect their precision.
const PUBLIC_EXPECTED = [
    404.64 0.9969 -7.9182 -68.22 -0.1768;
    4062.73 0.9929 -50.5755 -608.18 -1.8113;
    411.07 0.9813 -46.8815 -163.74 -0.2367;
    4815.90 0.8376 -478.8895 -1693.05 -2.7223;
    301.06 0.9441 -199.8159 -615.21 -0.5170;
    5864.61 0.4847 -2836.5004 -8681.56 -9.5284;
    243.31 0.9018 -462.6493 -1444.48 -0.9745;
    4475.52 0.4903 -5208.2323 -17111.90 -17.4778;
    822.09 0.9814 -47.8709 -216.35 -0.4103;
    3561.67 0.9061 -269.2326 -1067.81 -1.8976;
    3431.49 0.9405 -177.2957 -837.18 -1.7182;
    3333.73 0.9680 -103.8937 -651.16 -1.5698;
    596.37 0.9532 -169.1060 -580.44 -0.5830;
    3259.66 0.6976 -1287.0971 -4100.81 -4.1349;
    2751.76 0.8263 -706.2933 -2441.60 -2.6569;
    2483.84 0.9155 -339.8320 -1374.14 -1.7414;
    491.64 0.8926 -512.7661 -1676.75 -1.2304;
    3525.82 0.4978 -3623.4371 -11748.81 -10.6481;
    2820.63 0.6223 -2363.0848 -7785.79 -6.7525;
    2363.49 0.7427 -1472.5881 -5068.77 -4.4211;
]

@testset "Frozen public states" begin
    row = 0
    for (component, T) in ((1, 298.15), (2, 298.15),
                           (3, 423.15), (4, 548.15))
        p = inputs([component], [1.0])
        for P in (1.0e6, 1.0e7)
            row += 1
            q = state(T, P, p)
            expected = PUBLIC_EXPECTED[row, :]
            @test q.converged
            @test isapprox(q.rho_mol_m3, expected[1]; rtol=3.0e-4)
            @test isapprox(q.Z, expected[2]; atol=1.5e-4)
            @test isapprox(q.Ares_J_mol, expected[3]; atol=0.5, rtol=3.0e-4)
            @test isapprox(q.Hres_J_mol, expected[4]; atol=2.0, rtol=5.0e-4)
            @test isapprox(q.Sres_J_mol_K, expected[5]; atol=0.02, rtol=5.0e-4)
        end
    end
    for (ids, T, kij) in (([1, 2], 298.15, 0.03),
                          ([2, 3], 423.15, 0.0),
                          ([3, 4], 548.15, 0.0))
        for (P, x1) in ((2.0e6, 0.5), (8.0e6, 0.25),
                        (8.0e6, 0.5), (8.0e6, 0.75))
            row += 1
            p = inputs(ids, [x1, 1.0 - x1], kij)
            q = state(T, P, p)
            expected = PUBLIC_EXPECTED[row, :]
            @test q.converged
            @test isapprox(q.rho_mol_m3, expected[1]; rtol=3.0e-4)
            @test isapprox(q.Z, expected[2]; atol=1.5e-4)
            @test isapprox(q.Ares_J_mol, expected[3]; atol=0.5, rtol=3.0e-4)
            @test isapprox(q.Hres_J_mol, expected[4]; atol=2.0, rtol=5.0e-4)
            @test isapprox(q.Sres_J_mol_K, expected[5]; atol=0.02, rtol=5.0e-4)
        end
    end
    @test row == 20
end

@testset "Thermodynamic identities and component ordering" begin
    p = inputs([1, 2], [0.3, 0.7], 0.03)
    T, P = 298.15, 8.0e6
    q = state(T, P, p)
    fixed = evaluate_pressure(T, q.rho_mol_m3, p.x, p.m, p.s, p.e, p.k)
    @test isapprox(fixed.P_Pa, P; rtol=2.0e-8)
    @test isapprox(q.Z, P / (q.rho_mol_m3 * R * T); rtol=2.0e-8)
    @test isapprox(q.Hres_J_mol,
                   q.Ares_J_mol + T * q.Sres_J_mol_K + R * T * (q.Z - 1.0);
                   atol=1.0e-9)
    @test isapprox(q.Gres_J_mol,
                   q.Hres_J_mol - T * q.Sres_TP_J_mol_K; atol=1.0e-9)
    @test isapprox(sum(p.x .* q.lnphi), q.Gres_J_mol / (R * T); atol=1.0e-10)

    permutation = [2, 1]
    swapped = evaluate_state(T, P, p.x[permutation], p.m[permutation],
                             p.s[permutation], p.e[permutation], p.M[permutation],
                             p.k[permutation, permutation], "stable")
    @test isapprox(swapped.rho_mol_m3, q.rho_mol_m3; rtol=1.0e-10)
    @test isapprox(swapped.lnphi, q.lnphi[permutation]; rtol=1.0e-9, atol=1.0e-10)

    rho = q.rho_mol_m3
    h = rho * 1.0e-5
    aplus = evaluate_pressure(T, rho + h, p.x, p.m, p.s, p.e, p.k).Ares_J_mol
    aminus = evaluate_pressure(T, rho - h, p.x, p.m, p.s, p.e, p.k).Ares_J_mol
    z_from_energy = 1.0 + rho * (aplus - aminus) / (2.0 * h * R * T)
    @test isapprox(z_from_energy, q.Z; rtol=1.0e-7, atol=1.0e-8)

    # Differentiate the extensive residual Helmholtz energy at fixed
    # volume and temperature, changing component mole numbers.
    function extensive(n)
        ntotal = sum(n)
        xx = n ./ ntotal
        rr = rho * ntotal
        a = evaluate_pressure(T, rr, xx, p.m, p.s, p.e, p.k).Ares_J_mol
        return ntotal * a
    end
    dh = 1.0e-5
    for i in 1:2
        np = copy(p.x)
        nm = copy(p.x)
        np[i] += dh
        nm[i] -= dh
        derivative = (extensive(np) - extensive(nm)) / (2.0 * dh * R * T)
        @test isapprox(derivative, q.mu_res_over_RT[i]; atol=2.0e-7, rtol=2.0e-7)
    end
end

@testset "Dilute limit and validation" begin
    p = inputs([2], [1.0])
    q0 = evaluate_pressure(300.0, 0.0, p.x, p.m, p.s, p.e, p.k)
    @test q0.P_Pa == 0.0
    @test q0.Z == 1.0
    @test q0.Ares_J_mol == 0.0
    q = state(300.0, 0.01, p)
    @test isapprox(q.Z, 1.0; atol=1.0e-8)
    @test maximum(abs.(q.lnphi)) < 1.0e-8
    @test abs(q.Hres_J_mol) < 1.0e-4
    @test_throws ArgumentError state(0.0, 1.0e5, p)
    @test_throws ArgumentError state(300.0, -1.0, p)
    @test_throws ArgumentError state(300.0, 1.0e5, p, "unknown")
    @test_throws ArgumentError evaluate_pressure(
        300.0, 1.0, [0.7], p.m, p.s, p.e, p.k)
    @test_throws DimensionMismatch evaluate_pressure(
        300.0, 1.0, p.x, [1.0, 2.0], p.s, p.e, p.k)
    @test_throws ArgumentError evaluate_pressure(
        300.0, 1.0, [0.5, 0.5], [1.0, 1.0], [3.0, 3.0],
        [100.0, 100.0], [0.0 0.1; 0.2 0.0])
end

@testset "Titan liquid, vapor, and bubble equilibrium" begin
    p = inputs([1, 2], [0.2, 0.8], 0.03)
    liquid = state(90.0, 1.5e5, p, "liquid")
    vapor = state(90.0, 1.5e5, p, "vapor")
    @test liquid.rho_mol_m3 > vapor.rho_mol_m3
    b = bubble_point(110.0, p.x, p.m, p.s, p.e, p.M, p.k)
    @test b.converged
    if b.converged
        @test b.P_Pa > 0.0
        @test isapprox(sum(b.y_vapor), 1.0; atol=1.0e-14)
        @test all(v -> 0.0 <= v <= 1.0, b.y_vapor)
        @test b.rho_liquid_mol_m3 > b.rho_vapor_mol_m3
        pl = evaluate_pressure(110.0, b.rho_liquid_mol_m3,
                               p.x, p.m, p.s, p.e, p.k)
        pv = evaluate_pressure(110.0, b.rho_vapor_mol_m3,
                               b.y_vapor, p.m, p.s, p.e, p.k)
        @test isapprox(pl.P_Pa, b.P_Pa; rtol=2.0e-7)
        @test isapprox(pv.P_Pa, b.P_Pa; rtol=2.0e-7)
        l = state(110.0, b.P_Pa, p, "liquid")
        v = evaluate_state(110.0, b.P_Pa, b.y_vapor, p.m, p.s, p.e,
                           p.M, p.k, "vapor")
        residual = log.(p.x) + l.lnphi - log.(b.y_vapor) - v.lnphi
        @test maximum(abs.(residual)) < 2.0e-6
    end
end