using Test
using TitanPCSAFT

const MM = [1.2414, 1.0]
const SS = [3.2992, 3.7039]
const EE = [89.223, 150.030]
const MW = [28.0134, 16.0425]
const KK = [0.0 0.03; 0.03 0.0]

@testset "Input validation and dilute limit" begin
    @test_throws ArgumentError evaluate_pressure(0.0, 10.0, [1.0], [1.0], [3.7], [150.0], zeros(1, 1))
    @test_throws ArgumentError evaluate_pressure(300.0, -1.0, [1.0], [1.0], [3.7], [150.0], zeros(1, 1))
    @test_throws ArgumentError evaluate_pressure(300.0, 10.0, [0.3, 0.3], MM, SS, EE, KK)
    @test_throws ArgumentError evaluate_pressure(300.0, 10.0, [0.5, 0.5], MM, SS, EE, [0.0 0.1; 0.2 0.0])
    @test_throws ArgumentError evaluate_state(300.0, 0.0, [1.0], [1.0], [3.7], [150.0], [16.0], zeros(1, 1), "stable")

    vacuum = evaluate_pressure(300.0, 0.0, [0.5, 0.5], MM, SS, EE, KK)
    @test vacuum.converged
    @test vacuum.P_Pa == 0.0
    @test vacuum.Z == 1.0
    @test vacuum.Ares_J_mol == 0.0

    dilute = evaluate_pressure(300.0, 1e-6, [0.5, 0.5], MM, SS, EE, KK)
    @test isapprox(dilute.Z, 1.0; atol=1e-8)
end

@testset "Supplied public density and caloric references" begin
    methane = evaluate_state(
        298.15, 1e6, [1.0], [1.0], [3.7039], [150.030],
        [16.0425], zeros(1, 1), "stable"
    )
    @test methane.converged
    @test isapprox(methane.rho_mol_m3, 411.07; rtol=5e-4)
    @test isapprox(methane.Ares_J_mol, -46.8815; rtol=2e-3)
    @test isapprox(methane.Hres_J_mol, -163.74; rtol=2e-3)
    @test isapprox(methane.Sres_J_mol_K, -0.2367; rtol=2e-3, atol=1e-4)

    mixture = evaluate_state(298.15, 8e6, [0.5, 0.5], MM, SS, EE, MW, KK, "stable")
    @test mixture.converged
    @test isapprox(mixture.rho_mol_m3, 3431.49; rtol=5e-4)
    @test isapprox(mixture.Ares_J_mol, -177.2957; rtol=2e-3)
    @test isapprox(mixture.Hres_J_mol, -837.18; rtol=2e-3)
    @test isapprox(mixture.Sres_J_mol_K, -1.7182; rtol=2e-3, atol=1e-4)
end

@testset "Independent thermodynamic identities" begin
    T = 298.15
    P = 8e6
    x = [0.25, 0.75]
    s = evaluate_state(T, P, x, MM, SS, EE, MW, KK, "stable")
    @test s.converged
    n = s.rho_mol_m3
    fixed = evaluate_pressure(T, n, x, MM, SS, EE, KK)
    @test isapprox(fixed.P_Pa, P; rtol=1e-7)
    @test isapprox(s.Z, P / (n * R * T); rtol=1e-12)

    dn = n * 1e-5
    ap = evaluate_pressure(T, n + dn, x, MM, SS, EE, KK).Ares_J_mol
    am = evaluate_pressure(T, n - dn, x, MM, SS, EE, KK).Ares_J_mol
    pressure_from_helmholtz = n * R * T + n^2 * (ap - am) / (2 * dn)
    @test isapprox(pressure_from_helmholtz, P; rtol=2e-7)

    dT = T * 1e-5
    atp = evaluate_pressure(T + dT, n, x, MM, SS, EE, KK).Ares_J_mol
    atm = evaluate_pressure(T - dT, n, x, MM, SS, EE, KK).Ares_J_mol
    h_from_helmholtz = s.Ares_J_mol - T * (atp - atm) / (2 * dT) + R * T * (s.Z - 1)
    @test isapprox(s.Hres_J_mol, h_from_helmholtz; rtol=2e-7)
    entropy_from_helmholtz = -(atp - atm) / (2 * dT)
    @test isapprox(s.Sres_J_mol_K, entropy_from_helmholtz; rtol=2e-7, atol=1e-8)

    g = s.Ares_J_mol + R * T * (s.Z - 1 - log(s.Z))
    @test isapprox(g, s.Hres_J_mol - T * s.Sres_TP_J_mol_K; atol=1e-8)
    @test isapprox(s.Sres_TP_J_mol_K, s.Sres_J_mol_K + R * log(s.Z); atol=1e-12)
    @test isapprox(s.Hres_J_mol - T * s.Sres_J_mol_K,
                   s.Ares_J_mol + R * T * (s.Z - 1); atol=1e-8)
    @test isapprox(g / (R * T), sum(x .* s.lnphi); atol=1e-9)

    # Differentiate total residual Helmholtz energy with respect to amounts
    # at fixed T,V. Start with one mole in a volume 1/n.
    amount_step = 1e-5
    for i in 1:2
        np = copy(x)
        nm = copy(x)
        np[i] += amount_step
        nm[i] -= amount_step
        ntp = sum(np)
        ntm = sum(nm)
        fp = ntp * evaluate_pressure(T, n * ntp, np ./ ntp, MM, SS, EE, KK).Ares_J_mol
        fm = ntm * evaluate_pressure(T, n * ntm, nm ./ ntm, MM, SS, EE, KK).Ares_J_mol
        numerical_mu = (fp - fm) / (2 * amount_step * R * T)
        @test isapprox(numerical_mu, s.mu_res_over_RT[i]; rtol=2e-7, atol=1e-8)
    end
end

@testset "Permutation and zero-composition invariance" begin
    x = [0.25, 0.75]
    first = evaluate_state(298.15, 8e6, x, MM, SS, EE, MW, KK, "stable")
    order = [2, 1]
    second = evaluate_state(
        298.15, 8e6, x[order], MM[order], SS[order], EE[order], MW[order],
        KK[order, order], "stable"
    )
    @test first.converged && second.converged
    @test isapprox(first.rho_mol_m3, second.rho_mol_m3; rtol=1e-10)
    @test isapprox(first.lnphi, second.lnphi[order]; atol=1e-10)

    pure = evaluate_pressure(298.15, 1000.0, [1.0], [1.0], [3.7039], [150.030], zeros(1, 1))
    endpoint = evaluate_pressure(298.15, 1000.0, [0.0, 1.0], MM, SS, EE, KK)
    @test isapprox(pure.P_Pa, endpoint.P_Pa; rtol=1e-12)
    @test isapprox(pure.Ares_J_mol, endpoint.Ares_J_mol; atol=1e-10)
end

@testset "Distinct phase roots and binary bubble closure" begin
    x = [0.2, 0.8]
    vapor = evaluate_state(90.0, 1.5e5, x, MM, SS, EE, MW, KK, "vapor")
    liquid = evaluate_state(90.0, 1.5e5, x, MM, SS, EE, MW, KK, "liquid")
    @test vapor.converged && liquid.converged
    @test liquid.rho_mol_m3 > vapor.rho_mol_m3
    stable = evaluate_state(90.0, 1.5e5, x, MM, SS, EE, MW, KK, "stable")
    @test stable.converged
    @test sum(x .* stable.lnphi) <= min(sum(x .* vapor.lnphi), sum(x .* liquid.lnphi)) + 1e-8

    b = bubble_point(110.0, x, MM, SS, EE, MW, KK)
    @test b.converged
    if b.converged
        @test all(b.y_vapor .> 0)
        @test isapprox(sum(b.y_vapor), 1.0; atol=1e-12)
        @test b.rho_liquid_mol_m3 > b.rho_vapor_mol_m3
        pl = evaluate_pressure(110.0, b.rho_liquid_mol_m3, x, MM, SS, EE, KK)
        pv = evaluate_pressure(110.0, b.rho_vapor_mol_m3, b.y_vapor, MM, SS, EE, KK)
        @test isapprox(pl.P_Pa, b.P_Pa; rtol=2e-7)
        @test isapprox(pv.P_Pa, b.P_Pa; rtol=2e-7)
        @test maximum(abs, log.(x) .+ b.lnphi_liquid .- log.(b.y_vapor) .- b.lnphi_vapor) < 2e-8
    end
end