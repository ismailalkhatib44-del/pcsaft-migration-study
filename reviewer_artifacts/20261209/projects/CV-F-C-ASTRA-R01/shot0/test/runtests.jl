using Test
using PCSAFT

const masses = [28.0134, 16.0425, 44.0956, 86.1754]
const segments = [1.2414, 1.0000, 2.0020, 3.0576]
const diameters = [3.2992, 3.7039, 3.6184, 3.7983]
const energies = [89.223, 150.030, 208.110, 236.770]

# Supplied public references are used only by tests.
# Columns: density, Z, Ares, Hres, Sres at the same T and density.
const reference = [
    404.64   0.9969    -7.9182     -68.22    -0.1768
    4062.73  0.9929   -50.5755    -608.18    -1.8113
    411.07   0.9813   -46.8815    -163.74    -0.2367
    4815.90  0.8376  -478.8895   -1693.05    -2.7223
    301.06   0.9441  -199.8159    -615.21    -0.5170
    5864.61  0.4847 -2836.5004   -8681.56    -9.5284
    243.31   0.9018  -462.6493   -1444.48    -0.9745
    4475.52  0.4903 -5208.2323  -17111.90   -17.4778
    822.09   0.9814   -47.8709    -216.35    -0.4103
    3561.67  0.9061  -269.2326   -1067.81    -1.8976
    3431.49  0.9405  -177.2957    -837.18    -1.7182
    3333.73  0.9680  -103.8937    -651.16    -1.5698
    596.37   0.9532  -169.1060    -580.44    -0.5830
    3259.66  0.6976 -1287.0971   -4100.81    -4.1349
    2751.76  0.8263  -706.2933   -2441.60    -2.6569
    2483.84  0.9155  -339.8320   -1374.14    -1.7414
    491.64   0.8926  -512.7661   -1676.75    -1.2304
    3525.82  0.4978 -3623.4371  -11748.81   -10.6481
    2820.63  0.6223 -2363.0848   -7785.79    -6.7525
    2363.49  0.7427 -1472.5881   -5068.77    -4.4211
]

@testset "Supplied public homogeneous states" begin
    cases = Any[]
    for (i, T) in enumerate((298.15, 298.15, 423.15, 548.15))
        for P in (1.0e6, 1.0e7)
            push!(cases, (T, P, [1.0], [i], zeros(1, 1)))
        end
    end
    for (ids, T, k) in (
        ([1, 2], 298.15, 0.03),
        ([2, 3], 423.15, 0.0),
        ([3, 4], 548.15, 0.0)
    )
        for (P, x1) in ((2.0e6, 0.5), (8.0e6, 0.25),
                        (8.0e6, 0.5), (8.0e6, 0.75))
            push!(cases, (T, P, [x1, 1.0 - x1], ids, [0.0 k; k 0.0]))
        end
    end
    for (j, case) in enumerate(cases)
        T, P, x, ids, kij = case
        m, sig, eps = segments[ids], diameters[ids], energies[ids]
        s = evaluate_state(T, P, x, m, sig, eps, masses[ids], kij, "stable")
        @test s.converged
        @test isapprox(s.rho_mol_m3, reference[j, 1]; rtol=8.0e-4, atol=0.02)
        @test isapprox(s.Z, reference[j, 2]; rtol=8.0e-4, atol=8.0e-5)
        @test isapprox(s.Ares_J_mol, reference[j, 3]; rtol=3.0e-3, atol=0.1)
        @test isapprox(s.Hres_J_mol, reference[j, 4]; rtol=3.0e-3, atol=0.2)
        @test isapprox(s.Sres_J_mol_K, reference[j, 5]; rtol=4.0e-3, atol=0.005)
        pr = evaluate_pressure(T, s.rho_mol_m3, x, m, sig, eps, kij)
        @test pr.converged
        @test isapprox(pr.P_Pa, P; rtol=2.0e-8)
        @test isapprox(sum(x .* s.lnphi), s.Gres_J_mol / (PCSAFT.R * T);
                       rtol=2.0e-10, atol=2.0e-12)
        @test isapprox(s.Hres_J_mol - T * s.Sres_TP_J_mol_K,
                       s.Gres_J_mol; rtol=2.0e-10, atol=2.0e-8)
    end
end

@testset "Limits, derivatives, and validation" begin
    m, sig, eps = segments[2:3], diameters[2:3], energies[2:3]
    x = [0.4, 0.6]
    kij = [0.0 0.01; 0.01 0.0]
    zero_state = evaluate_pressure(350.0, 0.0, x, m, sig, eps, kij)
    @test zero_state.converged
    @test zero_state.Z == 1.0
    @test zero_state.P_Pa == 0.0
    @test zero_state.Ares_J_mol == 0.0

    T, rho = 350.0, 1800.0
    center = evaluate_pressure(T, rho, x, m, sig, eps, kij)
    dr = rho * 1.0e-4
    ap = evaluate_pressure(T, rho + dr, x, m, sig, eps, kij).Ares_J_mol
    am = evaluate_pressure(T, rho - dr, x, m, sig, eps, kij).Ares_J_mol
    z_from_a = 1.0 + rho * (ap - am) / (2.0 * dr * PCSAFT.R * T)
    @test isapprox(center.Z, z_from_a; rtol=2.0e-7, atol=1.0e-9)

    s = evaluate_state(T, center.P_Pa, x, m, sig, eps, masses[2:3], kij, "vapor")
    @test s.converged
    dt = 0.005
    rp = evaluate_pressure(T + dt, s.rho_mol_m3, x, m, sig, eps, kij)
    rm = evaluate_pressure(T - dt, s.rho_mol_m3, x, m, sig, eps, kij)
    aT = (rp.Ares_J_mol / (PCSAFT.R * (T + dt)) -
          rm.Ares_J_mol / (PCSAFT.R * (T - dt))) / (2.0 * dt)
    @test isapprox(s.Ures_J_mol, -PCSAFT.R * T^2 * aT; rtol=2.0e-7)

    reversed = evaluate_state(T, center.P_Pa, reverse(x), reverse(m),
                              reverse(sig), reverse(eps), reverse(masses[2:3]),
                              kij[end:-1:1, end:-1:1], "vapor")
    @test reversed.converged
    @test isapprox(s.rho_mol_m3, reversed.rho_mol_m3; rtol=1.0e-10)
    @test isapprox(s.lnphi, reverse(reversed.lnphi); rtol=1.0e-9, atol=1.0e-11)

    @test_throws ArgumentError evaluate_pressure(-1.0, rho, x, m, sig, eps, kij)
    @test_throws ArgumentError evaluate_pressure(T, -1.0, x, m, sig, eps, kij)
    @test_throws ArgumentError evaluate_pressure(T, rho, [0.4, 0.4], m, sig, eps, kij)
    @test_throws ArgumentError evaluate_pressure(T, rho, x, m, sig, eps,
                                                 [0.0 0.1; 0.0 0.0])
    @test_throws ArgumentError evaluate_state(T, 0.0, x, m, sig, eps,
                                              masses[2:3], kij, "stable")
end

@testset "Binary bubble equilibrium" begin
    ids = [3, 4]
    T, x = 330.0, [0.5, 0.5]
    m, sig, eps, mass = segments[ids], diameters[ids], energies[ids], masses[ids]
    kij = zeros(2, 2)
    b = bubble_point(T, x, m, sig, eps, mass, kij)
    @test b.converged
    if b.converged
        @test b.P_Pa > 0.0
        @test isapprox(sum(b.y_vapor), 1.0; atol=1.0e-14)
        @test b.rho_liquid_mol_m3 > b.rho_vapor_mol_m3
        l = evaluate_state(T, b.P_Pa, x, m, sig, eps, mass, kij, "liquid")
        v = evaluate_state(T, b.P_Pa, b.y_vapor, m, sig, eps, mass, kij, "vapor")
        @test l.converged && v.converged
        @test isapprox(l.rho_mol_m3, b.rho_liquid_mol_m3; rtol=3.0e-6)
        @test isapprox(v.rho_mol_m3, b.rho_vapor_mol_m3; rtol=3.0e-6)
        @test maximum(abs.(log.(x) .+ l.lnphi .-
                           log.(b.y_vapor) .- v.lnphi)) < 2.0e-6
    end
end