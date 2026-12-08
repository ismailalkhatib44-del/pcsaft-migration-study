using Test
using LinearAlgebra
using TitanPCSAFT

const MS = [1.2414, 1.0, 2.0020, 3.0576]
const SIG = [3.2992, 3.7039, 3.6184, 3.7983]
const EPSK = [89.223, 150.030, 208.110, 236.770]
const MASS = [28.0134, 16.0425, 44.0956, 86.1754]

@testset "Frozen public states" begin
    lines = readlines(joinpath(@__DIR__, "public_states.csv"))
    for line in lines[2:end]
        fields = parse.(Float64, split(line, ','))
        T, P, x1 = fields[1:3]
        i, j = Int(fields[4]), Int(fields[5])
        ids = j == 0 ? [i] : [i, j]
        x = j == 0 ? [1.0] : [x1, 1-x1]
        k = zeros(length(ids), length(ids))
        if j != 0
            k[1,2] = k[2,1] = fields[6]
        end
        s = evaluate_state(T, P, x, MS[ids], SIG[ids], EPSK[ids],
                           MASS[ids], k, "stable")
        @test s.converged
        # Public values are rounded displays, not full-precision oracles.
        @test isapprox(s.rho_mol_m3, fields[7]; rtol=4e-4, atol=0.02)
        @test isapprox(s.Z, fields[8]; atol=2e-4)
        @test isapprox(s.Ares_J_mol, fields[9]; rtol=8e-4, atol=0.03)
        @test isapprox(s.Hres_J_mol, fields[10]; rtol=2e-3, atol=0.1)
        @test isapprox(s.Sres_J_mol_K, fields[11]; rtol=3e-3, atol=0.005)
        q = evaluate_pressure(T, s.rho_mol_m3, x, MS[ids],
                              SIG[ids], EPSK[ids], k)
        @test q.converged
        @test isapprox(q.P_Pa, P; rtol=2e-8)
        @test isapprox(s.Z, P/(s.rho_mol_m3*R*T); rtol=2e-8)
        @test isapprox(s.Hres_J_mol,
                       s.Ares_J_mol+T*s.Sres_J_mol_K+R*T*(s.Z-1);
                       atol=1e-8)
    end
end

@testset "Thermodynamic identities and permutation" begin
    x = [0.37, 0.63]
    m, sig, ek, mass = MS[1:2], SIG[1:2], EPSK[1:2], MASS[1:2]
    k = [0.0 0.03; 0.03 0.0]
    T, r = 240.0, 3200.0
    q = evaluate_pressure(T, r, x, m, sig, ek, k)
    s = evaluate_state(T, q.P_Pa, x, m, sig, ek, mass, k, "stable")
    @test s.converged
    @test isapprox(s.rho_mol_m3, r; rtol=1e-8)

    h = 1e-4*r
    ap = evaluate_pressure(T, r+h, x, m, sig, ek, k).Ares_J_mol
    am = evaluate_pressure(T, r-h, x, m, sig, ek, k).Ares_J_mol
    @test isapprox(q.Z, 1+r*(ap-am)/(2*h*R*T); rtol=2e-7)

    ht = 1e-4*T
    atp = evaluate_pressure(T+ht, r, x, m, sig, ek, k).Ares_J_mol
    atm = evaluate_pressure(T-ht, r, x, m, sig, ek, k).Ares_J_mol
    @test isapprox(s.Sres_J_mol_K, -(atp-atm)/(2*ht); rtol=2e-6)

    # d(N*a)/dn_i at fixed volume, with total amount initially one mole.
    hn = 2e-5
    for i in 1:2
        amounts_p, amounts_m = copy(x), copy(x)
        amounts_p[i] += hn
        amounts_m[i] -= hn
        np, nm = sum(amounts_p), sum(amounts_m)
        fp = np*evaluate_pressure(T, r*np, amounts_p/np,
                                  m, sig, ek, k).Ares_J_mol/(R*T)
        fm = nm*evaluate_pressure(T, r*nm, amounts_m/nm,
                                  m, sig, ek, k).Ares_J_mol/(R*T)
        @test isapprox(s.mu_res_RT[i], (fp-fm)/(2*hn); rtol=2e-6)
    end

    permutation = [2, 1]
    t = evaluate_state(T, q.P_Pa, x[permutation], m[permutation],
                       sig[permutation], ek[permutation], mass[permutation],
                       k[permutation, permutation], "stable")
    @test isapprox(t.rho_mol_m3, s.rho_mol_m3; rtol=1e-10)
    @test isapprox(t.lnphi, s.lnphi[permutation]; rtol=1e-10)

    z = evaluate_pressure(T, 0.0, x, m, sig, ek, k)
    @test z.converged
    @test z.P_Pa == 0.0
    @test z.Z == 1.0
    @test z.Ares_J_mol == 0.0
    dilute = evaluate_pressure(T, 1e-7, x, m, sig, ek, k)
    @test isapprox(dilute.Z, 1.0; atol=1e-9)
end

@testset "Titan phase branches and bubble closure" begin
    x = [0.2, 0.8]
    m, sig, ek, mass = MS[1:2], SIG[1:2], EPSK[1:2], MASS[1:2]
    k = [0.0 0.03; 0.03 0.0]
    l = evaluate_state(90.0, 150000.0, x, m, sig, ek, mass, k, "liquid")
    v = evaluate_state(90.0, 150000.0, x, m, sig, ek, mass, k, "vapor")
    @test l.converged && v.converged
    @test l.rho_mol_m3 > v.rho_mol_m3
    b = bubble_point(110.0, x, m, sig, ek, mass, k)
    @test b.converged
    if b.converged
        @test isapprox(sum(b.y_vapor), 1.0; atol=1e-14)
        @test b.rho_liquid_mol_m3 > b.rho_vapor_mol_m3
        pl = evaluate_pressure(110.0, b.rho_liquid_mol_m3, x, m, sig, ek, k)
        pv = evaluate_pressure(110.0, b.rho_vapor_mol_m3,
                               b.y_vapor, m, sig, ek, k)
        @test isapprox(pl.P_Pa, pv.P_Pa; rtol=1e-7)
        @test maximum(abs, log.(x)+b.lnphi_liquid-
                           log.(b.y_vapor)-b.lnphi_vapor) < 1e-7
    end
end

@testset "Input errors" begin
    @test_throws ArgumentError evaluate_pressure(0.0, 1.0, [1.0],
        [1.0], [3.7], [150.0], zeros(1,1))
    @test_throws ArgumentError evaluate_pressure(300.0, -1.0, [1.0],
        [1.0], [3.7], [150.0], zeros(1,1))
    @test_throws ArgumentError evaluate_pressure(300.0, 1.0, [0.7],
        [1.0], [3.7], [150.0], zeros(1,1))
    @test_throws DimensionMismatch evaluate_pressure(300.0, 1.0, [1.0],
        [1.0, 2.0], [3.7], [150.0], zeros(1,1))
    @test_throws ArgumentError evaluate_state(300.0, -1.0, [1.0],
        [1.0], [3.7], [150.0], [16.0], zeros(1,1), "stable")
    @test_throws ArgumentError evaluate_state(300.0, 1e5, [1.0],
        [1.0], [3.7], [150.0], [16.0], zeros(1,1), "unknown")
    @test_throws ArgumentError evaluate_pressure(300.0, 1.0, [0.5,0.5],
        [1.0,2.0], [3.7,3.8], [150.0,200.0], [0.0 0.1; 0.0 0.0])
end