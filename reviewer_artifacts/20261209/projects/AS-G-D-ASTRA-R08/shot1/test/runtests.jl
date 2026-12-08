using Test
using PCSAFT

const RG = 8.31446261815324

@testset "Derivative arithmetic" begin
    q = PCSAFT.D2(0.2, 1.0, 0.0)
    z = log1p(q) + exp(q) + inv(1.0 + q) + q^3
    @test isapprox(z.v, log1p(0.2) + exp(0.2) + 1 / 1.2 + 0.2^3;
                   rtol=2e-14)
    @test isapprox(z.d, 1 / 1.2 + exp(0.2) - 1 / 1.2^2 + 3 * 0.2^2;
                   rtol=2e-14)
    @test isapprox(z.dd, -1 / 1.2^2 + exp(0.2) + 2 / 1.2^3 + 6 * 0.2;
                   rtol=2e-14)
end

m = [1.0, 2.0020]
sigma = [3.7039, 3.6184]
energy = [150.030, 208.110]
mass = [16.0425, 44.0956]
kij = [0.0 0.017; 0.017 0.0]
x = [0.4, 0.6]
T = 300.0

@testset "Limits and input validation" begin
    zero_state = evaluate_pressure(T, 0.0, x, m, sigma, energy, kij)
    @test zero_state.converged
    @test zero_state.P_Pa == 0.0
    @test zero_state.Z == 1.0
    @test zero_state.Ares_J_mol == 0.0

    dilute = evaluate_pressure(T, 1e-8, x, m, sigma, energy, kij)
    @test isapprox(dilute.Z, 1.0; atol=1e-8)
    @test abs(dilute.Ares_J_mol) < 1e-3

    @test_throws ArgumentError evaluate_pressure(
        0.0, 100.0, x, m, sigma, energy, kij)
    @test_throws ArgumentError evaluate_pressure(
        T, -1.0, x, m, sigma, energy, kij)
    @test_throws ArgumentError evaluate_pressure(
        T, 100.0, [0.4, 0.4], m, sigma, energy, kij)
    @test_throws ArgumentError evaluate_pressure(
        T, 100.0, [-0.1, 1.1], m, sigma, energy, kij)
    @test_throws ArgumentError evaluate_pressure(
        T, 100.0, x, [1.0], sigma, energy, kij)
    @test_throws ArgumentError evaluate_pressure(
        T, 100.0, x, m, sigma, energy, [0.0 0.1; 0.2 0.0])
    @test_throws ArgumentError evaluate_state(
        T, 0.0, x, m, sigma, energy, mass, kij, "stable")
    @test_throws ArgumentError evaluate_state(
        T, 1e5, x, m, sigma, energy, mass, kij, "unknown")
end

@testset "Thermodynamic identities and density round trip" begin
    rho = 100.0
    p = evaluate_pressure(T, rho, x, m, sigma, energy, kij)
    @test p.P_Pa > 0.0
    @test p.mechanically_stable

    s = evaluate_state(T, p.P_Pa, x, m, sigma, energy, mass, kij, "vapor")
    @test s.converged
    @test isapprox(s.rho_mol_m3, rho; rtol=2e-8)
    @test isapprox(s.P_Pa, p.P_Pa; rtol=2e-9)
    @test isapprox(s.Z, p.Z; rtol=2e-9)

    dr = rho * 1e-4
    ap = evaluate_pressure(T, rho + dr, x, m, sigma, energy, kij).Ares_J_mol
    am = evaluate_pressure(T, rho - dr, x, m, sigma, energy, kij).Ares_J_mol
    ZfromA = 1.0 + rho * (ap - am) / (2 * dr * RG * T)
    @test isapprox(p.Z, ZfromA; rtol=1e-7, atol=1e-9)

    dt = T * 1e-4
    Atp = evaluate_pressure(T + dt, rho, x, m, sigma, energy, kij).Ares_J_mol
    Atm = evaluate_pressure(T - dt, rho, x, m, sigma, energy, kij).Ares_J_mol
    atp = Atp / (RG * (T + dt))
    atm = Atm / (RG * (T - dt))
    aT = (atp - atm) / (2 * dt)
    HfromA = RG * T * (-T * aT + p.Z - 1.0)
    @test isapprox(s.Hres_J_mol, HfromA; rtol=2e-6, atol=1e-6)

    # Required entropy uses the same-T,density ideal-gas reference:
    # Sres = -(d Ares/dT) at fixed density and composition.
    SfromA = -(Atp - Atm) / (2 * dt)
    @test isapprox(s.Sres_J_mol_K, SfromA; rtol=2e-6, atol=1e-8)
    @test isapprox(s.Hres_J_mol - T * s.Sres_J_mol_K,
                   s.Ares_J_mol + RG * T * (s.Z - 1.0);
                   rtol=2e-12, atol=2e-9)

    # A.47 converts entropy to the TP reference used by residual Gibbs.
    @test isapprox(s.Sres_TP_J_mol_K - s.Sres_J_mol_K,
                   RG * log(s.Z); rtol=2e-12, atol=2e-12)
    g1 = s.Hres_J_mol - T * s.Sres_TP_J_mol_K
    g2 = s.Ares_J_mol + RG * T * (s.Z - 1.0 - log(s.Z))
    @test isapprox(g1, g2; rtol=2e-12, atol=2e-9)
    @test isapprox(g2, s.Gres_J_mol; rtol=2e-12, atol=2e-9)
    @test isapprox(g2 / (RG * T), sum(x .* s.lnphi);
                   rtol=2e-11, atol=2e-12)
    @test isapprox(s.rho_mass_kg_m3, rho * sum(x .* mass) / 1000;
                   rtol=2e-8)
end

@testset "Composition derivatives at fixed molecular density" begin
    inp = PCSAFT._inputs(T, x, m, sigma, energy, kij)
    c = PCSAFT._prepared(inp)
    rho_number = 120.0 / PCSAFT.NUMBER_TO_MOLAR
    eta = rho_number * c.c[4]
    f = PCSAFT._lnphi(c, eta)
    derivatives = zeros(2)
    for j in 1:2
        h = 1e-5
        xp = copy(x)
        xm = copy(x)
        xp[j] += h
        xm[j] -= h
        cp = PCSAFT._prepare(T, xp, m, sigma, energy, kij)
        cm = PCSAFT._prepare(T, xm, m, sigma, energy, kij)
        ap = PCSAFT._helmholtz(cp, rho_number * cp.c[4])
        am = PCSAFT._helmholtz(cm, rho_number * cm.c[4])
        derivatives[j] = (ap - am) / (2 * h)
    end
    expected = derivatives .+
        (f.point.a + f.point.Z - 1 - log(f.point.Z) -
         sum(x .* derivatives))
    @test isapprox(f.lnphi, expected; rtol=2e-6, atol=2e-9)
end

@testset "Permutation and pure-component limits" begin
    rho = 250.0
    p1 = evaluate_pressure(T, rho, x, m, sigma, energy, kij)
    perm = [2, 1]
    p2 = evaluate_pressure(T, rho, x[perm], m[perm], sigma[perm],
                          energy[perm], kij[perm, perm])
    @test isapprox(p1.P_Pa, p2.P_Pa; rtol=2e-13)
    @test isapprox(p1.Ares_J_mol, p2.Ares_J_mol; rtol=2e-13)

    s1 = evaluate_state(T, 1e6, x, m, sigma, energy, mass, kij, "vapor")
    s2 = evaluate_state(T, 1e6, x[perm], m[perm], sigma[perm],
                        energy[perm], mass[perm], kij[perm, perm], "vapor")
    @test isapprox(s1.rho_mol_m3, s2.rho_mol_m3; rtol=2e-10)
    @test isapprox(s1.lnphi[perm], s2.lnphi; rtol=2e-9, atol=2e-11)

    pure = evaluate_pressure(T, rho, [1.0], m[1:1], sigma[1:1],
                             energy[1:1], zeros(1, 1))
    endpoint = evaluate_pressure(T, rho, [1.0, 0.0], m, sigma, energy, kij)
    @test isapprox(pure.P_Pa, endpoint.P_Pa; rtol=2e-13)
    @test isapprox(pure.Ares_J_mol, endpoint.Ares_J_mol; rtol=2e-13)

    # Identical components must reduce to the corresponding pure fluid.
    identical = evaluate_pressure(T, rho, [0.27, 0.73],
        [m[1], m[1]], [sigma[1], sigma[1]], [energy[1], energy[1]], zeros(2, 2))
    @test isapprox(pure.P_Pa, identical.P_Pa; rtol=2e-13)
    @test isapprox(pure.Ares_J_mol, identical.Ares_J_mol; rtol=2e-13)
end

@testset "Pure-fluid saturation" begin
    b = bubble_point(150.0, [1.0], [1.0], [3.7039], [150.03],
                     [16.0425], zeros(1, 1))
    @test b.converged
    if b.converged
        @test b.P_Pa > 0.0
        @test b.rho_liquid_mol_m3 > b.rho_vapor_mol_m3
        sl = evaluate_state(150.0, b.P_Pa, [1.0], [1.0], [3.7039],
                            [150.03], [16.0425], zeros(1, 1), "liquid")
        sv = evaluate_state(150.0, b.P_Pa, [1.0], [1.0], [3.7039],
                            [150.03], [16.0425], zeros(1, 1), "vapor")
        @test abs(sl.lnphi[1] - sv.lnphi[1]) < 2e-7
    end
end

@testset "Binary bubble equilibrium" begin
    bm = [2.0020, 3.0576]
    bs = [3.6184, 3.7983]
    be = [208.110, 236.770]
    bw = [44.0956, 86.1754]
    bx = [0.5, 0.5]
    bk = zeros(2, 2)
    b = bubble_point(300.0, bx, bm, bs, be, bw, bk)
    @test b.converged
    if b.converged
        @test isapprox(sum(b.y_vapor), 1.0; atol=2e-15)
        @test all(v -> v > 0.0, b.y_vapor)
        @test b.P_Pa > 0.0
        sl = evaluate_state(300.0, b.P_Pa, bx, bm, bs, be, bw, bk, "liquid")
        sv = evaluate_state(300.0, b.P_Pa, b.y_vapor, bm, bs, be, bw, bk, "vapor")
        residual = log.(bx) .+ sl.lnphi .- log.(b.y_vapor) .- sv.lnphi
        @test maximum(abs, residual) < 1e-6
        @test isapprox(sl.rho_mol_m3, b.rho_liquid_mol_m3; rtol=2e-6)
        @test isapprox(sv.rho_mol_m3, b.rho_vapor_mol_m3; rtol=2e-6)
    end
end