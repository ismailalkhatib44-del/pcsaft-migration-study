using Test
using TitanPCSAFT

const PARAM = (
    (28.0134, 1.2414, 3.2992, 89.223),
    (16.0425, 1.0000, 3.7039, 150.030),
    (44.0956, 2.0020, 3.6184, 208.110),
    (86.1754, 3.0576, 3.7983, 236.770),
)

function inputs(indices, x; interaction=0.0)
    mass = [PARAM[i][1] for i in indices]
    m = [PARAM[i][2] for i in indices]
    sigma = [PARAM[i][3] for i in indices]
    epsilon = [PARAM[i][4] for i in indices]
    kij = zeros(length(indices), length(indices))
    if length(indices) == 2
        kij[1, 2] = kij[2, 1] = interaction
    end
    return (x=x, m=m, sigma=sigma, epsilon=epsilon, mass=mass, kij=kij)
end

function state(T, P, v, phase="stable")
    evaluate_state(T, P, v.x, v.m, v.sigma, v.epsilon, v.mass, v.kij, phase)
end

function pressure(T, rho, v)
    evaluate_pressure(T, rho, v.x, v.m, v.sigma, v.epsilon, v.kij)
end

# Validation data only: none of these identifiers or values occur in the EOS.
const EXPECTED = [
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

@testset "Twenty supplied public states" begin
    cases = []
    for i in 1:4
        T = (298.15, 298.15, 423.15, 548.15)[i]
        for P in (1e6, 1e7)
            push!(cases, (T, P, inputs([i], [1.0])))
        end
    end
    for (pair, T, k) in (([1, 2], 298.15, 0.03),
                         ([2, 3], 423.15, 0.0),
                         ([3, 4], 548.15, 0.0))
        for (P, x1) in ((2e6, 0.5), (8e6, 0.25), (8e6, 0.5), (8e6, 0.75))
            push!(cases, (T, P, inputs(pair, [x1, 1 - x1]; interaction=k)))
        end
    end
    @test length(cases) == 20
    for (j, (T, P, v)) in enumerate(cases)
        r = state(T, P, v)
        ref = EXPECTED[j, :]
        @test r.converged
        @test isapprox(r.rho_mol_m3, ref[1]; rtol=2e-3, atol=0.03)
        @test isapprox(r.Z, ref[2]; rtol=2e-3, atol=6e-5)
        @test isapprox(r.Ares_J_mol, ref[3]; rtol=3e-3, atol=0.03)
        @test isapprox(r.Hres_J_mol, ref[4]; rtol=3e-3, atol=0.1)
        @test isapprox(r.Sres_J_mol_K, ref[5]; rtol=5e-3, atol=0.006)
        back = pressure(T, r.rho_mol_m3, v)
        @test isapprox(back.P_Pa, P; rtol=3e-8)
        @test isapprox(P, r.rho_mol_m3 * R * T * r.Z; rtol=3e-8)
    end
end

@testset "Thermodynamic identities and independent derivatives" begin
    v = inputs([1, 2], [0.27, 0.73]; interaction=0.03)
    T, P = 298.15, 8e6
    r = state(T, P, v)
    rho = r.rho_mol_m3
    h = 2e-5
    ap = pressure(T, rho * (1 + h), v).Ares_J_mol / (R * T)
    am = pressure(T, rho * (1 - h), v).Ares_J_mol / (R * T)
    @test isapprox(1 + (ap - am) / (2h), r.Z; atol=2e-8, rtol=2e-7)

    atp = pressure(T * (1 + h), rho, v).Ares_J_mol / (R * T * (1 + h))
    atm = pressure(T * (1 - h), rho, v).Ares_J_mol / (R * T * (1 - h))
    dadt = (atp - atm) / (2h * T)
    href = R * T * (-T * dadt + r.Z - 1)
    @test isapprox(href, r.Hres_J_mol; rtol=2e-7)
    @test isapprox(r.Hres_J_mol - T * r.Sres_J_mol_K,
                   r.Ares_J_mol + R * T * (r.Z - 1); atol=1e-8)
    @test isapprox(r.Hres_J_mol - T * r.Sres_TP_J_mol_K,
                   r.Gres_J_mol; atol=1e-8)
    @test isapprox(sum(v.x .* r.lnphi), r.Gres_J_mol / (R * T); atol=1e-11)

    # Finite difference of total residual Helmholtz energy with respect to
    # component mole number, at fixed temperature and physical volume.
    n = copy(v.x)
    volume = 1 / rho
    mu = zeros(2)
    dn = 1e-5
    for i in 1:2
        np, nm = copy(n), copy(n)
        np[i] += dn
        nm[i] -= dn
        vp = merge(v, (x=np / sum(np),))
        vm = merge(v, (x=nm / sum(nm),))
        fp = sum(np) * pressure(T, sum(np) / volume, vp).Ares_J_mol
        fm = sum(nm) * pressure(T, sum(nm) / volume, vm).Ares_J_mol
        mu[i] = (fp - fm) / (2dn * R * T)
    end
    @test isapprox(mu .- log(r.Z), r.lnphi; rtol=2e-6, atol=1e-8)

    vr = (x=reverse(v.x), m=reverse(v.m), sigma=reverse(v.sigma),
          epsilon=reverse(v.epsilon), mass=reverse(v.mass),
          kij=v.kij[end:-1:1, end:-1:1])
    rr = state(T, P, vr)
    @test isapprox(rr.rho_mol_m3, rho; rtol=1e-11)
    @test isapprox(reverse(rr.lnphi), r.lnphi; atol=1e-10)
end

@testset "Limits, branches and validation" begin
    v = inputs([2], [1.0])
    z = pressure(300.0, 0.0, v)
    @test z.P_Pa == 0.0
    @test z.Z == 1.0
    @test z.Ares_J_mol == 0.0
    low = state(300.0, 1.0, v)
    @test abs(low.Z - 1) < 1e-6
    @test abs(low.lnphi[1]) < 1e-6

    mix = inputs([1, 2], [0.2, 0.8]; interaction=0.03)
    vapor = state(90.0, 1.5e5, mix, "vapor")
    liquid = state(90.0, 1.5e5, mix, "liquid")
    @test vapor.rho_mol_m3 < liquid.rho_mol_m3
    @test vapor.density_root_count >= 2
    @test liquid.density_root_count >= 2

    @test_throws ArgumentError state(-1.0, 1e5, v)
    @test_throws ArgumentError state(300.0, 0.0, v)
    @test_throws ArgumentError state(300.0, 1e5, v, "unknown")
    @test_throws ArgumentError pressure(300.0, -1.0, v)
    @test_throws ArgumentError evaluate_pressure(
        300.0, 100.0, [0.4], v.m, v.sigma, v.epsilon, v.kij)
    @test_throws ArgumentError evaluate_pressure(
        300.0, 100.0, [0.2, 0.8], mix.m, mix.sigma, mix.epsilon,
        [0.0 0.02; 0.03 0.0])
end

@testset "Binary bubble fugacity and pressure closure" begin
    v = inputs([1, 2], [0.2, 0.8]; interaction=0.03)
    b = bubble_point(110.0, v.x, v.m, v.sigma, v.epsilon, v.mass, v.kij)
    @test b.converged
    if b.converged
        @test isapprox(sum(b.y_vapor), 1.0; atol=2e-15)
        @test b.rho_liquid_mol_m3 > b.rho_vapor_mol_m3
        @test all(t -> 0 <= t <= 1, b.y_vapor)
        pl = pressure(110.0, b.rho_liquid_mol_m3, v)
        pv = pressure(110.0, b.rho_vapor_mol_m3, merge(v, (x=b.y_vapor,)))
        @test isapprox(pl.P_Pa, b.P_Pa; rtol=3e-7)
        @test isapprox(pv.P_Pa, b.P_Pa; rtol=3e-7)
        @test maximum(abs.(log.(v.x) .+ b.lnphi_liquid .-
                           log.(b.y_vapor) .- b.lnphi_vapor)) < 5e-8
    end
end