using Test
using PCSAFT

const M = [1.2414, 1.0000, 2.0020, 3.0576]
const SIGMA = [3.2992, 3.7039, 3.6184, 3.7983]
const EPSILON = [89.223, 150.030, 208.110, 236.770]
const MASS = [28.0134, 16.0425, 44.0956, 86.1754]

# Validation data only. These rows are never consulted by the implementation.
# Columns: molar density, Z, Ares, Hres, Sres at fixed T and density.
const PUBLIC = [
    404.64  0.9969    -7.9182     -68.22    -0.1768
    4062.73 0.9929   -50.5755    -608.18    -1.8113
    411.07  0.9813   -46.8815    -163.74    -0.2367
    4815.90 0.8376  -478.8895   -1693.05    -2.7223
    301.06  0.9441  -199.8159    -615.21    -0.5170
    5864.61 0.4847 -2836.5004   -8681.56    -9.5284
    243.31  0.9018  -462.6493   -1444.48    -0.9745
    4475.52 0.4903 -5208.2323  -17111.90   -17.4778
    822.09  0.9814   -47.8709    -216.35    -0.4103
    3561.67 0.9061  -269.2326   -1067.81    -1.8976
    3431.49 0.9405  -177.2957    -837.18    -1.7182
    3333.73 0.9680  -103.8937    -651.16    -1.5698
    596.37  0.9532  -169.1060    -580.44    -0.5830
    3259.66 0.6976 -1287.0971   -4100.81    -4.1349
    2751.76 0.8263  -706.2933   -2441.60    -2.6569
    2483.84 0.9155  -339.8320   -1374.14    -1.7414
    491.64  0.8926  -512.7661   -1676.75    -1.2304
    3525.82 0.4978 -3623.4371  -11748.81   -10.6481
    2820.63 0.6223 -2363.0848   -7785.79    -6.7525
    2363.49 0.7427 -1472.5881   -5068.77    -4.4211
]

@testset "Supplied public homogeneous states" begin
    for row in 1:20
        if row <= 8
            component = (row+1) ÷ 2
            indices = [component]
            T = [298.15, 298.15, 423.15, 548.15][component]
            P = isodd(row) ? 1e6 : 1e7
            x = [1.0]
            kij = zeros(1, 1)
        else
            group = (row-9) ÷ 4+1
            position = (row-9) % 4+1
            indices = [[1, 2], [2, 3], [3, 4]][group]
            T = [298.15, 423.15, 548.15][group]
            P = position == 1 ? 2e6 : 8e6
            x1 = [0.5, 0.25, 0.5, 0.75][position]
            x = [x1, 1-x1]
            interaction = group == 1 ? 0.03 : 0.0
            kij = [0.0 interaction; interaction 0.0]
        end

        state = evaluate_state(
            T, P, x, M[indices], SIGMA[indices], EPSILON[indices],
            MASS[indices], kij, "stable"
        )
        @test state.converged
        @test isapprox(state.rho_mol_m3, PUBLIC[row, 1]; rtol=8e-4, atol=0.03)
        @test isapprox(state.Z, PUBLIC[row, 2]; rtol=8e-4, atol=6e-5)
        @test isapprox(state.Ares_J_mol, PUBLIC[row, 3]; rtol=3e-3, atol=0.03)
        @test isapprox(state.Hres_J_mol, PUBLIC[row, 4]; rtol=3e-3, atol=0.15)
        @test isapprox(state.Sres_J_mol_K, PUBLIC[row, 5]; rtol=5e-3, atol=0.003)

        fixed = evaluate_pressure(
            T, state.rho_mol_m3, x, M[indices], SIGMA[indices],
            EPSILON[indices], kij
        )
        @test fixed.converged
        @test isapprox(fixed.P_Pa, P; rtol=2e-8, atol=2e-5)
        @test isapprox(fixed.Ares_J_mol, state.Ares_J_mol; atol=1e-8)
        @test isapprox(sum(x .* state.lnphi),
                       state.Gres_J_mol/(PCSAFT.R*T); atol=2e-10)
        @test isapprox(state.Hres_J_mol-T*state.Sres_TP_J_mol_K,
                       state.Gres_J_mol; atol=2e-8)
        @test isapprox(state.Ures_J_mol-T*state.Sres_J_mol_K,
                       state.Ares_J_mol; atol=2e-8)
    end
end

@testset "Limits and invalid inputs" begin
    p = evaluate_pressure(300.0, 0.0, [1.0], M[2:2],
                          SIGMA[2:2], EPSILON[2:2], zeros(1, 1))
    @test p.converged
    @test p.P_Pa == 0
    @test p.Z == 1
    @test p.Ares_J_mol == 0

    dilute = evaluate_state(300.0, 0.01, [1.0], M[2:2],
                            SIGMA[2:2], EPSILON[2:2], MASS[2:2],
                            zeros(1, 1), "vapor")
    @test dilute.converged
    @test abs(dilute.Z-1) < 1e-8
    @test abs(dilute.lnphi[1]) < 1e-8

    @test_throws ArgumentError evaluate_pressure(
        -1, 1, [1.0], [1.0], [3.7], [150.0], zeros(1, 1))
    @test_throws ArgumentError evaluate_pressure(
        300, -1, [1.0], [1.0], [3.7], [150.0], zeros(1, 1))
    @test_throws ArgumentError evaluate_pressure(
        300, 1, [0.3, 0.3], M[1:2], SIGMA[1:2], EPSILON[1:2], zeros(2, 2))
    @test_throws ArgumentError evaluate_pressure(
        300, 1, [0.5, 0.5], M[1:2], SIGMA[1:2], EPSILON[1:2],
        [0.0 0.1; 0.0 0.0])
    @test_throws ArgumentError evaluate_state(
        300, 0, [1.0], [1.0], [3.7], [150.0], [16.0], zeros(1, 1), "stable")
end

@testset "Derivative identities and ordering invariance" begin
    T, P = 298.15, 8e6
    x = [0.35, 0.65]
    kij = [0.0 0.03; 0.03 0.0]
    m, s, e, mass = M[1:2], SIGMA[1:2], EPSILON[1:2], MASS[1:2]
    state = evaluate_state(T, P, x, m, s, e, mass, kij, "stable")
    @test state.converged
    rho = state.rho_mol_m3

    dt = 0.01
    ap = evaluate_pressure(T+dt, rho, x, m, s, e, kij).Ares_J_mol/
         (PCSAFT.R*(T+dt))
    am = evaluate_pressure(T-dt, rho, x, m, s, e, kij).Ares_J_mol/
         (PCSAFT.R*(T-dt))
    aT = (ap-am)/(2*dt)
    h = PCSAFT.R*T*(-T*aT+state.Z-1)
    @test isapprox(h, state.Hres_J_mol; rtol=2e-7, atol=2e-5)

    dr = rho*1e-5
    ap = evaluate_pressure(T, rho+dr, x, m, s, e, kij).Ares_J_mol/(PCSAFT.R*T)
    am = evaluate_pressure(T, rho-dr, x, m, s, e, kij).Ares_J_mol/(PCSAFT.R*T)
    @test isapprox(1+rho*(ap-am)/(2*dr), state.Z; rtol=1e-8, atol=1e-9)

    # Derivative of total residual Helmholtz energy at fixed volume.
    volume = 1/rho
    function extensive(n)
        total = sum(n)
        z = n ./ total
        energy = evaluate_pressure(T, total/volume, z, m, s, e, kij).Ares_J_mol
        return total*energy/(PCSAFT.R*T)
    end
    for i in 1:2
        dn = 1e-5
        np, nm = copy(x), copy(x)
        np[i] += dn
        nm[i] -= dn
        chemical = (extensive(np)-extensive(nm))/(2*dn)
        @test isapprox(chemical, state.lnphi[i]+log(state.Z); atol=2e-8)
    end

    order = [2, 1]
    reversed = evaluate_state(T, P, x[order], m[order], s[order], e[order],
                              mass[order], kij[order, order], "stable")
    @test reversed.converged
    @test isapprox(reversed.rho_mol_m3, rho; rtol=2e-12)
    @test isapprox(reversed.lnphi, state.lnphi[order]; atol=2e-11)

    pure = evaluate_state(300.0, 1e6, [1.0], [1.0], [3.7039],
                          [150.03], [16.0425], zeros(1, 1), "stable")
    duplicate = evaluate_state(300.0, 1e6, [0.3, 0.7], [1.0, 1.0],
                               [3.7039, 3.7039], [150.03, 150.03],
                               [16.0425, 16.0425], zeros(2, 2), "stable")
    @test isapprox(duplicate.rho_mol_m3, pure.rho_mol_m3; rtol=1e-11)
    @test maximum(abs.(duplicate.lnphi .- pure.lnphi[1])) < 1e-10
end

@testset "Phase roots and binary bubble equilibrium" begin
    indices = [3, 4]
    m, s, e, mass = M[indices], SIGMA[indices], EPSILON[indices], MASS[indices]
    kij = zeros(2, 2)
    T = 300.0

    vapor = evaluate_state(T, 1e5, [1.0], m[1:1], s[1:1], e[1:1],
                           mass[1:1], zeros(1, 1), "vapor")
    liquid = evaluate_state(T, 1e5, [1.0], m[1:1], s[1:1], e[1:1],
                            mass[1:1], zeros(1, 1), "liquid")
    @test vapor.converged && liquid.converged
    @test liquid.rho_mol_m3 > vapor.rho_mol_m3

    x = [0.5, 0.5]
    bubble = bubble_point(T, x, m, s, e, mass, kij)
    @test bubble.converged
    if bubble.converged
        @test bubble.P_Pa > 0
        @test all(t -> t > 0, bubble.y_vapor)
        @test isapprox(sum(bubble.y_vapor), 1.0; atol=2e-15)
        @test bubble.rho_liquid_mol_m3 > bubble.rho_vapor_mol_m3

        pl = evaluate_pressure(T, bubble.rho_liquid_mol_m3, x, m, s, e, kij)
        pv = evaluate_pressure(T, bubble.rho_vapor_mol_m3,
                               bubble.y_vapor, m, s, e, kij)
        @test isapprox(pl.P_Pa, pv.P_Pa; rtol=3e-7, atol=3e-5)

        ls = evaluate_state(T, bubble.P_Pa, x, m, s, e, mass, kij, "liquid")
        vs = evaluate_state(T, bubble.P_Pa, bubble.y_vapor,
                            m, s, e, mass, kij, "vapor")
        @test ls.converged && vs.converged
        equality = log.(x)+ls.lnphi-log.(bubble.y_vapor)-vs.lnphi
        @test maximum(abs.(equality)) < 2e-6
    end

    endpoint = bubble_point(T, [1.0, 0.0], m, s, e, mass, kij)
    @test endpoint.converged
    @test endpoint.y_vapor == [1.0, 0.0]
end