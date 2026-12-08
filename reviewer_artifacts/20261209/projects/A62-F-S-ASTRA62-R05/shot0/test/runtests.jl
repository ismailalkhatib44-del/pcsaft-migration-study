using Test
using ChainEOS

const methane = ([1.0], [3.7039], [150.030], [16.0425], zeros(1,1))
const nitrogen = ([1.2414], [3.2992], [89.223], [28.0134], zeros(1,1))
const propane = ([2.0020], [3.6184], [208.110], [44.0956], zeros(1,1))
const hexane = ([3.0576], [3.7983], [236.770], [86.1754], zeros(1,1))

function binary(a, b, k)
    return (vcat(a[1], b[1]), vcat(a[2], b[2]),
            vcat(a[3], b[3]), vcat(a[4], b[4]), [0.0 k; k 0.0])
end

const nm = binary(nitrogen, methane, 0.030)
const mp = binary(methane, propane, 0.0)
const ph = binary(propane, hexane, 0.0)

@testset "Public homogeneous states" begin
    rows = [
        (nitrogen, 298.15, 1e6, 1.0, 404.64, 0.9969, -7.9182, -68.22, -0.1768),
        (nitrogen, 298.15, 1e7, 1.0, 4062.73, 0.9929, -50.5755, -608.18, -1.8113),
        (methane, 298.15, 1e6, 1.0, 411.07, 0.9813, -46.8815, -163.74, -0.2367),
        (methane, 298.15, 1e7, 1.0, 4815.90, 0.8376, -478.8895, -1693.05, -2.7223),
        (propane, 423.15, 1e6, 1.0, 301.06, 0.9441, -199.8159, -615.21, -0.5170),
        (propane, 423.15, 1e7, 1.0, 5864.61, 0.4847, -2836.5004, -8681.56, -9.5284),
        (hexane, 548.15, 1e6, 1.0, 243.31, 0.9018, -462.6493, -1444.48, -0.9745),
        (hexane, 548.15, 1e7, 1.0, 4475.52, 0.4903, -5208.2323, -17111.90, -17.4778),
        (nm, 298.15, 2e6, 0.50, 822.09, 0.9814, -47.8709, -216.35, -0.4103),
        (nm, 298.15, 8e6, 0.25, 3561.67, 0.9061, -269.2326, -1067.81, -1.8976),
        (nm, 298.15, 8e6, 0.50, 3431.49, 0.9405, -177.2957, -837.18, -1.7182),
        (nm, 298.15, 8e6, 0.75, 3333.73, 0.9680, -103.8937, -651.16, -1.5698),
        (mp, 423.15, 2e6, 0.50, 596.37, 0.9532, -169.1060, -580.44, -0.5830),
        (mp, 423.15, 8e6, 0.25, 3259.66, 0.6976, -1287.0971, -4100.81, -4.1349),
        (mp, 423.15, 8e6, 0.50, 2751.76, 0.8263, -706.2933, -2441.60, -2.6569),
        (mp, 423.15, 8e6, 0.75, 2483.84, 0.9155, -339.8320, -1374.14, -1.7414),
        (ph, 548.15, 2e6, 0.50, 491.64, 0.8926, -512.7661, -1676.75, -1.2304),
        (ph, 548.15, 8e6, 0.25, 3525.82, 0.4978, -3623.4371, -11748.81, -10.6481),
        (ph, 548.15, 8e6, 0.50, 2820.63, 0.6223, -2363.0848, -7785.79, -6.7525),
        (ph, 548.15, 8e6, 0.75, 2363.49, 0.7427, -1472.5881, -5068.77, -4.4211)
    ]
    for (params, T, P, x1, rho, z, a, h, entropy) in rows
        m, sig, epsK, mass, k = params
        x = length(m) == 1 ? [1.0] : [x1, 1.0 - x1]
        st = evaluate_state(T, P, x, m, sig, epsK, mass, k, "stable")
        @test st.converged
        @test isapprox(st.rho_mol_m3, rho; rtol=1e-3, atol=0.02)
        @test isapprox(st.Z, z; rtol=1e-3, atol=1e-4)
        @test isapprox(st.Ares_J_mol, a; rtol=2e-3, atol=0.01)
        @test isapprox(st.Hres_J_mol, h; rtol=2e-3, atol=0.03)
        @test isapprox(st.Sres_J_mol_K, entropy; rtol=2e-3, atol=2e-4)
        fixed = evaluate_pressure(T, st.rho_mol_m3, x, m, sig, epsK, k)
        @test fixed.converged
        @test isapprox(fixed.P_Pa, P; rtol=2e-10)
        @test isapprox(fixed.Ares_J_mol, st.Ares_J_mol; rtol=1e-10)
        @test isapprox(sum(x .* st.lnphi),
                       st.Ares_J_mol / (ChainEOS.R * T) + st.Z - 1 - log(st.Z);
                       atol=2e-12)
    end
end

@testset "Helmholtz identities and component order" begin
    m, sig, epsK, mass, k = nm
    x = [0.37, 0.63]
    T = 225.0
    rho = 4200.0
    fun(r) = evaluate_pressure(T, r, x, m, sig, epsK, k)
    point = fun(rho)
    dr = rho * 1e-5
    derivative = (fun(rho + dr).Ares_J_mol - fun(rho - dr).Ares_J_mol) / (2dr)
    @test isapprox(point.Z - 1.0, rho * derivative / (ChainEOS.R * T);
                   rtol=1e-7, atol=1e-9)
    a = evaluate_state(T, point.P_Pa, x, m, sig, epsK, mass, k, "stable")
    b = evaluate_state(T, point.P_Pa, reverse(x), reverse(m), reverse(sig),
                       reverse(epsK), reverse(mass), k, "stable")
    @test isapprox(a.rho_mol_m3, b.rho_mol_m3; rtol=1e-10)
    @test isapprox(a.lnphi, reverse(b.lnphi); rtol=1e-9)
    @test isapprox(a.Hres_J_mol - T * a.Sres_J_mol_K,
                   a.Ares_J_mol + ChainEOS.R * T * (a.Z - 1.0);
                   rtol=1e-12)
    zero_state = fun(0.0)
    @test zero_state.Z == 1.0
    @test zero_state.Ares_J_mol == 0.0
end

@testset "Coexistence" begin
    m, sig, epsK, mass, k = ph
    for x in ([0.4, 0.6], [1.0, 0.0])
        T = 330.0
        bp = bubble_point(T, x, m, sig, epsK, mass, k)
        @test bp.converged
        if bp.converged
            @test bp.P_Pa > 0.0
            @test isapprox(sum(bp.y_vapor), 1.0; atol=1e-13)
            @test bp.rho_liquid_mol_m3 > bp.rho_vapor_mol_m3
            l = evaluate_state(T, bp.P_Pa, x, m, sig, epsK, mass, k, "liquid")
            v = evaluate_state(T, bp.P_Pa, bp.y_vapor, m, sig, epsK, mass, k, "vapor")
            @test isapprox(l.rho_mol_m3, bp.rho_liquid_mol_m3; rtol=1e-7)
            @test isapprox(v.rho_mol_m3, bp.rho_vapor_mol_m3; rtol=1e-7)
            @test isapprox(x .* exp.(l.lnphi), bp.y_vapor .* exp.(v.lnphi);
                           rtol=1e-6, atol=1e-10)
        end
    end
end

@testset "Input validation" begin
    m, sig, epsK, mass, k = nm
    @test_throws ArgumentError evaluate_pressure(0.0, 100.0, [0.5,0.5], m, sig, epsK, k)
    @test_throws ArgumentError evaluate_pressure(300.0, -1.0, [0.5,0.5], m, sig, epsK, k)
    @test_throws ArgumentError evaluate_pressure(300.0, 100.0, [-0.1,1.1], m, sig, epsK, k)
    @test_throws ArgumentError evaluate_pressure(300.0, 100.0, [0.3,0.3], m, sig, epsK, k)
    @test_throws DimensionMismatch evaluate_pressure(300.0, 100.0, [0.5,0.5], m, sig, epsK, zeros(1,1))
    @test_throws ArgumentError evaluate_pressure(300.0, 100.0, [0.5,0.5], m, sig, epsK, [0.0 0.2; 0.1 0.0])
    @test_throws ArgumentError evaluate_state(300.0, -1.0, [0.5,0.5], m, sig, epsK, mass, k, "stable")
    @test_throws ArgumentError evaluate_state(300.0, 1e5, [0.5,0.5], m, sig, epsK, mass, k, "unknown")
end