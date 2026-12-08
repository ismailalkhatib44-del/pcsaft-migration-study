using Test
using TitanPCSAFT

const COMPONENTS = Dict(
    "N2" => (mass=28.0134, m=1.2414, sigma=3.2992, epsilon=89.223),
    "CH4" => (mass=16.0425, m=1.0000, sigma=3.7039, epsilon=150.030),
    "propane" => (mass=44.0956, m=2.0020, sigma=3.6184, epsilon=208.110),
    "n-hexane" => (mass=86.1754, m=3.0576, sigma=3.7983, epsilon=236.770)
)

# id, T/C, P/bar, x1, component 1, component 2, kij,
# rho/(mol m^-3), Z, Ares/(J mol^-1), Hres/(J mol^-1), Sres/(J mol^-1 K^-1)
const CASES = [
    ("PUB-01",  25.0,  10.0, 1.00, "N2",       "",          0.000,  404.64, 0.9969,    -7.9182,   -68.22,   -0.1768),
    ("PUB-02",  25.0, 100.0, 1.00, "N2",       "",          0.000, 4062.73, 0.9929,   -50.5755,  -608.18,   -1.8113),
    ("PUB-03",  25.0,  10.0, 1.00, "CH4",      "",          0.000,  411.07, 0.9813,   -46.8815,  -163.74,   -0.2367),
    ("PUB-04",  25.0, 100.0, 1.00, "CH4",      "",          0.000, 4815.90, 0.8376,  -478.8895, -1693.05,   -2.7223),
    ("PUB-05", 150.0,  10.0, 1.00, "propane",  "",          0.000,  301.06, 0.9441,  -199.8159,  -615.21,   -0.5170),
    ("PUB-06", 150.0, 100.0, 1.00, "propane",  "",          0.000, 5864.61, 0.4847, -2836.5004, -8681.56,   -9.5284),
    ("PUB-07", 275.0,  10.0, 1.00, "n-hexane", "",          0.000,  243.31, 0.9018,  -462.6493, -1444.48,   -0.9745),
    ("PUB-08", 275.0, 100.0, 1.00, "n-hexane", "",          0.000, 4475.52, 0.4903, -5208.2323,-17111.90,  -17.4778),
    ("PUB-09",  25.0,  20.0, 0.50, "N2",       "CH4",       0.030,  822.09, 0.9814,   -47.8709,  -216.35,   -0.4103),
    ("PUB-10",  25.0,  80.0, 0.25, "N2",       "CH4",       0.030, 3561.67, 0.9061,  -269.2326, -1067.81,   -1.8976),
    ("PUB-11",  25.0,  80.0, 0.50, "N2",       "CH4",       0.030, 3431.49, 0.9405,  -177.2957,  -837.18,   -1.7182),
    ("PUB-12",  25.0,  80.0, 0.75, "N2",       "CH4",       0.030, 3333.73, 0.9680,  -103.8937,  -651.16,   -1.5698),
    ("PUB-13", 150.0,  20.0, 0.50, "CH4",      "propane",   0.000,  596.37, 0.9532,  -169.1060,  -580.44,   -0.5830),
    ("PUB-14", 150.0,  80.0, 0.25, "CH4",      "propane",   0.000, 3259.66, 0.6976, -1287.0971, -4100.81,   -4.1349),
    ("PUB-15", 150.0,  80.0, 0.50, "CH4",      "propane",   0.000, 2751.76, 0.8263,  -706.2933, -2441.60,   -2.6569),
    ("PUB-16", 150.0,  80.0, 0.75, "CH4",      "propane",   0.000, 2483.84, 0.9155,  -339.8320, -1374.14,   -1.7414),
    ("PUB-17", 275.0,  20.0, 0.50, "propane",  "n-hexane",  0.000,  491.64, 0.8926,  -512.7661, -1676.75,   -1.2304),
    ("PUB-18", 275.0,  80.0, 0.25, "propane",  "n-hexane",  0.000, 3525.82, 0.4978, -3623.4371,-11748.81,  -10.6481),
    ("PUB-19", 275.0,  80.0, 0.50, "propane",  "n-hexane",  0.000, 2820.63, 0.6223, -2363.0848, -7785.79,   -6.7525),
    ("PUB-20", 275.0,  80.0, 0.75, "propane",  "n-hexane",  0.000, 2363.49, 0.7427, -1472.5881, -5068.77,   -4.4211)
]

function model_inputs(component1, component2, x1, binary_kij)
    c1 = COMPONENTS[component1]
    if isempty(component2)
        return (
            x=[1.0],
            m=[c1.m],
            sigma=[c1.sigma],
            epsilon=[c1.epsilon],
            mass=[c1.mass],
            kij=zeros(1, 1)
        )
    end

    c2 = COMPONENTS[component2]
    return (
        x=[x1, 1.0 - x1],
        m=[c1.m, c2.m],
        sigma=[c1.sigma, c2.sigma],
        epsilon=[c1.epsilon, c2.epsilon],
        mass=[c1.mass, c2.mass],
        kij=[0.0 binary_kij; binary_kij 0.0]
    )
end

@testset "Frozen public PC-SAFT states" begin
    for case in CASES
        id, tc, pbar, x1, component1, component2, binary_kij,
        expected_rho, expected_z, expected_a, expected_h, expected_s = case

        input = model_inputs(component1, component2, x1, binary_kij)
        state = evaluate_state(
            tc + 273.15,
            pbar * 1.0e5,
            input.x,
            input.m,
            input.sigma,
            input.epsilon,
            input.mass,
            input.kij,
            "stable"
        )

        @test state.converged
        @test isapprox(state.rho_mol_m3, expected_rho; rtol=5.0e-3)
        @test isapprox(state.Z, expected_z; rtol=5.0e-3, atol=2.0e-4)
        @test isapprox(state.Ares_J_mol, expected_a; rtol=8.0e-3, atol=0.05)
        @test isapprox(state.Hres_J_mol, expected_h; rtol=8.0e-3, atol=0.2)
        @test isapprox(state.Sres_J_mol_K, expected_s; rtol=8.0e-3, atol=0.002)

        fixed = evaluate_pressure(
            tc + 273.15,
            state.rho_mol_m3,
            input.x,
            input.m,
            input.sigma,
            input.epsilon,
            input.kij
        )
        @test fixed.converged
        @test isapprox(fixed.P_Pa, pbar * 1.0e5; rtol=2.0e-8)
    end
end

@testset "Input validation" begin
    @test_throws ArgumentError evaluate_pressure(
        -1.0, 100.0, [1.0], [1.0], [3.0], [100.0], zeros(1, 1)
    )
    @test_throws ArgumentError evaluate_pressure(
        300.0, 100.0, [0.8], [1.0], [3.0], [100.0], zeros(1, 1)
    )
    @test_throws DimensionMismatch evaluate_pressure(
        300.0, 100.0, [1.0], [1.0, 1.0], [3.0], [100.0, 100.0], zeros(2, 2)
    )
end