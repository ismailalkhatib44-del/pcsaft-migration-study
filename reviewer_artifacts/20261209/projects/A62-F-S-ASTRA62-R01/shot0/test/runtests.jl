using Test
using ChainSAFT

const MASS = [28.0134, 16.0425, 44.0956, 86.1754]
const SEG = [1.2414, 1.0000, 2.0020, 3.0576]
const SIG = [3.2992, 3.7039, 3.6184, 3.7983]
const ENE = [89.223, 150.030, 208.110, 236.770]

# Input columns are component indices, temperature in K, pressure in
# bar, first mole fraction, and kij. Index zero denotes a pure fluid.
# Expected columns are rho, Z, Ares, Hres, and Sres from the supplied
# EgiChem public table. These fixtures are independent of the solver.
const PUBLIC_ROWS = [
    (1,0,298.15,10.0, 1.00,0.00,404.64, 0.9969,   -7.9182,   -68.22, -0.1768),
    (1,0,298.15,100.0,1.00,0.00,4062.73,0.9929,  -50.5755,  -608.18, -1.8113),
    (2,0,298.15,10.0, 1.00,0.00,411.07, 0.9813,  -46.8815,  -163.74, -0.2367),
    (2,0,298.15,100.0,1.00,0.00,4815.90,0.8376, -478.8895, -1693.05, -2.7223),
    (3,0,423.15,10.0, 1.00,0.00,301.06, 0.9441, -199.8159,  -615.21, -0.5170),
    (3,0,423.15,100.0,1.00,0.00,5864.61,0.4847,-2836.5004, -8681.56, -9.5284),
    (4,0,548.15,10.0, 1.00,0.00,243.31, 0.9018, -462.6493, -1444.48, -0.9745),
    (4,0,548.15,100.0,1.00,0.00,4475.52,0.4903,-5208.2323,-17111.90,-17.4778),
    (1,2,298.15,20.0, 0.50,0.03,822.09, 0.9814,  -47.8709,  -216.35, -0.4103),
    (1,2,298.15,80.0, 0.25,0.03,3561.67,0.9061, -269.2326, -1067.81, -1.8976),
    (1,2,298.15,80.0, 0.50,0.03,3431.49,0.9405, -177.2957,  -837.18, -1.7182),
    (1,2,298.15,80.0, 0.75,0.03,3333.73,0.9680, -103.8937,  -651.16, -1.5698),
    (2,3,423.15,20.0, 0.50,0.00,596.37, 0.9532, -169.1060,  -580.44, -0.5830),
    (2,3,423.15,80.0, 0.25,0.00,3259.66,0.6976,-1287.0971, -4100.81, -4.1349),
    (2,3,423.15,80.0, 0.50,0.00,2751.76,0.8263, -706.2933, -2441.60, -2.6569),
    (2,3,423.15,80.0, 0.75,0.00,2483.84,0.9155, -339.8320, -1374.14, -1.7414),
    (3,4,548.15,20.0, 0.50,0.00,491.64, 0.8926, -512.7661, -1676.75, -1.2304),
    (3,4,548.15,80.0, 0.25,0.00,3525.82,0.4978,-3623.4371,-11748.81,-10.6481),
    (3,4,548.15,80.0, 0.50,0.00,2820.63,0.6223,-2363.0848, -7785.79, -6.7525),
    (3,4,548.15,80.0, 0.75,0.00,2363.49,0.7427,-1472.5881, -5068.77, -4.4211)
]

@testset "Public states and thermodynamic identities" begin
    for row in PUBLIC_ROWS
        i, j, T, bar, x1, k, rho, z, a, h, s = row
        ids = j == 0 ? [i] : [i,j]
        x = j == 0 ? [1.0] : [x1,1.0-x1]
        K = j == 0 ? zeros(1,1) : [0.0 k; k 0.0]
        m, sig, en, mass = SEG[ids], SIG[ids], ENE[ids], MASS[ids]
        p = bar*1.0e5
        st = evaluate_state(T, p, x, m, sig, en, mass, K, "stable")
        @test st.converged
        @test isapprox(st.rho_mol_m3, rho; rtol=3e-4, atol=0.02)
        @test isapprox(st.Z, z; rtol=3e-4, atol=8e-5)
        @test isapprox(st.Ares_J_mol, a; rtol=5e-4, atol=0.02)
        @test isapprox(st.Hres_J_mol, h; rtol=5e-4, atol=0.05)
        @test isapprox(st.Sres_J_mol_K, s; rtol=5e-4, atol=0.001)
        fixed = evaluate_pressure(T, st.rho_mol_m3, x, m, sig, en, K)
        @test fixed.converged
        @test isapprox(fixed.P_Pa, p; rtol=1e-9)
        @test isapprox(fixed.Ares_J_mol, st.Ares_J_mol; rtol=1e-11)
        @test isapprox(sum(x .* st.lnphi)*ChainSAFT.R*T,
                       st.Gres_J_mol; rtol=1e-10, atol=1e-9)
        @test isapprox(st.Hres_J_mol - T*st.Sres_TP_J_mol_K,
                       st.Gres_J_mol; rtol=1e-10, atol=1e-9)
    end
end

@testset "Limits, derivatives, and input checks" begin
    x = [0.4,0.6]
    ids = [1,2]
    m, sig, en = SEG[ids], SIG[ids], ENE[ids]
    K = [0.0 0.03; 0.03 0.0]
    T, rho = 270.0, 2400.0
    f(r) = evaluate_pressure(T, r, x, m, sig, en, K)
    @test f(0.0).Z == 1.0
    @test f(0.0).Ares_J_mol == 0.0
    dr = 0.01
    dad = (f(rho+dr).Ares_J_mol - f(rho-dr).Ares_J_mol)/(2.0*dr)
    @test isapprox(f(rho).Z - 1.0, rho*dad/(ChainSAFT.R*T);
                   rtol=1e-7, atol=1e-10)
    rev = evaluate_pressure(T, rho, reverse(x), reverse(m),
                            reverse(sig), reverse(en), K)
    @test isapprox(f(rho).P_Pa, rev.P_Pa; rtol=1e-12)
    @test_throws ArgumentError f(-1.0)
    @test_throws ArgumentError evaluate_pressure(0.0, rho, x, m, sig, en, K)
    @test_throws ArgumentError evaluate_pressure(T, rho, [0.4,0.3], m, sig, en, K)
    @test_throws ArgumentError evaluate_pressure(T, rho, x, m, sig, en,
                                                  [0.0 0.1; 0.0 0.0])
    @test_throws DimensionMismatch evaluate_pressure(T, rho, x, m, sig, en, zeros(1,1))
    @test_throws ArgumentError evaluate_state(T, -1.0, x, m, sig, en,
                                              MASS[ids], K, "stable")
end

@testset "Binary phase equilibrium" begin
    ids = [3,4]
    m, sig, en, mass = SEG[ids], SIG[ids], ENE[ids], MASS[ids]
    T = 320.0
    K = zeros(2,2)
    x = [0.4,0.6]
    b = bubble_point(T, x, m, sig, en, mass, K)
    @test b.converged
    if b.converged
        @test b.P_Pa > 0.0
        @test b.rho_liquid_mol_m3 > b.rho_vapor_mol_m3
        @test isapprox(sum(b.y_vapor), 1.0; atol=1e-13)
        @test b.y_vapor[1] > x[1]
        l = evaluate_state(T, b.P_Pa, x, m, sig, en, mass, K, "liquid")
        v = evaluate_state(T, b.P_Pa, b.y_vapor, m, sig, en, mass, K, "vapor")
        @test l.converged && v.converged
        @test isapprox(l.rho_mol_m3, b.rho_liquid_mol_m3; rtol=1e-8)
        @test isapprox(v.rho_mol_m3, b.rho_vapor_mol_m3; rtol=1e-8)
        @test maximum(abs.(log.(x) .+ l.lnphi .-
                           log.(b.y_vapor) .- v.lnphi)) < 1e-7
    end
end