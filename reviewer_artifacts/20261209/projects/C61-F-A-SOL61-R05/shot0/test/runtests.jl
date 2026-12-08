using Test
using FrozenPCSAFT

const COMPONENTS = (
    (m=1.2414, sigma=3.2992, epsilon=89.223, mass=28.0134),
    (m=1.0000, sigma=3.7039, epsilon=150.030, mass=16.0425),
    (m=2.0020, sigma=3.6184, epsilon=208.110, mass=44.0956),
    (m=3.0576, sigma=3.7983, epsilon=236.770, mass=86.1754)
)

function parameters(ids)
    return ([COMPONENTS[i].m for i in ids],
            [COMPONENTS[i].sigma for i in ids],
            [COMPONENTS[i].epsilon for i in ids],
            [COMPONENTS[i].mass for i in ids])
end

function public_state(ids, T, P, x, k)
    m, s, e, M = parameters(ids)
    K = length(ids) == 1 ? zeros(1, 1) : [0.0 k; k 0.0]
    return evaluate_state(T, P, x, m, s, e, M, K, "stable")
end

# Public reference rows are used only in tests, never in implementation.
const PUBLIC = [
    (ids=[1], T=298.15, P=1e6, x=[1.0], k=0.0,
     rho=404.64, Z=0.9969, A=-7.9182, H=-68.22, S=-0.1768),
    (ids=[1], T=298.15, P=1e7, x=[1.0], k=0.0,
     rho=4062.73, Z=0.9929, A=-50.5755, H=-608.18, S=-1.8113),
    (ids=[2], T=298.15, P=1e6, x=[1.0], k=0.0,
     rho=411.07, Z=0.9813, A=-46.8815, H=-163.74, S=-0.2367),
    (ids=[2], T=298.15, P=1e7, x=[1.0], k=0.0,
     rho=4815.90, Z=0.8376, A=-478.8895, H=-1693.05, S=-2.7223),
    (ids=[3], T=423.15, P=1e6, x=[1.0], k=0.0,
     rho=301.06, Z=0.9441, A=-199.8159, H=-615.21, S=-0.5170),
    (ids=[3], T=423.15, P=1e7, x=[1.0], k=0.0,
     rho=5864.61, Z=0.4847, A=-2836.5004, H=-8681.56, S=-9.5284),
    (ids=[4], T=548.15, P=1e6, x=[1.0], k=0.0,
     rho=243.31, Z=0.9018, A=-462.6493, H=-1444.48, S=-0.9745),
    (ids=[4], T=548.15, P=1e7, x=[1.0], k=0.0,
     rho=4475.52, Z=0.4903, A=-5208.2323, H=-17111.90, S=-17.4778),
    (ids=[1,2], T=298.15, P=2e6, x=[0.5,0.5], k=0.03,
     rho=822.09, Z=0.9814, A=-47.8709, H=-216.35, S=-0.4103),
    (ids=[1,2], T=298.15, P=8e6, x=[0.25,0.75], k=0.03,
     rho=3561.67, Z=0.9061, A=-269.2326, H=-1067.81, S=-1.8976),
    (ids=[1,2], T=298.15, P=8e6, x=[0.5,0.5], k=0.03,
     rho=3431.49, Z=0.9405, A=-177.2957, H=-837.18, S=-1.7182),
    (ids=[1,2], T=298.15, P=8e6, x=[0.75,0.25], k=0.03,
     rho=3333.73, Z=0.9680, A=-103.8937, H=-651.16, S=-1.5698),
    (ids=[2,3], T=423.15, P=2e6, x=[0.5,0.5], k=0.0,
     rho=596.37, Z=0.9532, A=-169.1060, H=-580.44, S=-0.5830),
    (ids=[2,3], T=423.15, P=8e6, x=[0.25,0.75], k=0.0,
     rho=3259.66, Z=0.6976, A=-1287.0971, H=-4100.81, S=-4.1349),
    (ids=[2,3], T=423.15, P=8e6, x=[0.5,0.5], k=0.0,
     rho=2751.76, Z=0.8263, A=-706.2933, H=-2441.60, S=-2.6569),
    (ids=[2,3], T=423.15, P=8e6, x=[0.75,0.25], k=0.0,
     rho=2483.84, Z=0.9155, A=-339.8320, H=-1374.14, S=-1.7414),
    (ids=[3,4], T=548.15, P=2e6, x=[0.5,0.5], k=0.0,
     rho=491.64, Z=0.8926, A=-512.7661, H=-1676.75, S=-1.2304),
    (ids=[3,4], T=548.15, P=8e6, x=[0.25,0.75], k=0.0,
     rho=3525.82, Z=0.4978, A=-3623.4371, H=-11748.81, S=-10.6481),
    (ids=[3,4], T=548.15, P=8e6, x=[0.5,0.5], k=0.0,
     rho=2820.63, Z=0.6223, A=-2363.0848, H=-7785.79, S=-6.7525),
    (ids=[3,4], T=548.15, P=8e6, x=[0.75,0.25], k=0.0,
     rho=2363.49, Z=0.7427, A=-1472.5881, H=-5068.77, S=-4.4211)
]

@testset "Public homogeneous states and residual conventions" begin
    for ref in PUBLIC
        st = public_state(ref.ids, ref.T, ref.P, ref.x, ref.k)
        @test st.converged
        @test isapprox(st.rho_mol_m3, ref.rho; rtol=0.001, atol=0.02)
        @test isapprox(st.Z, ref.Z; rtol=0.001, atol=0.00006)
        @test isapprox(st.Ares_J_mol, ref.A; rtol=0.002, atol=0.02)
        @test isapprox(st.Hres_J_mol, ref.H; rtol=0.002, atol=0.1)
        @test isapprox(st.Sres_J_mol_K, ref.S; rtol=0.003, atol=0.002)
        @test isapprox(st.Hres_J_mol,
            st.Ares_J_mol + ref.T * st.Sres_J_mol_K +
            R * ref.T * (st.Z - 1.0); rtol=1e-12, atol=1e-8)
        @test isapprox(st.Sres_TP_J_mol_K,
            st.Sres_J_mol_K + R * log(st.Z); atol=1e-12)
        @test abs(st.pressure_residual) < 2e-8
    end
end

@testset "Public fugacities" begin
    references = [
        (9, 0.99638409300051378, 0.96594491322778897),
        (10, 1.0085434844332986, 0.86816902826881492),
        (11, 0.99261692620723663, 0.87639600879985691),
        (12, 0.98428009751892209, 0.8886797414182882),
        (13, 1.0040696264200901, 0.90671171562744468),
        (14, 1.137034581456116, 0.63532219578890803)
    ]
    for (index, phi1, phi2) in references
        ref = PUBLIC[index]
        st = public_state(ref.ids, ref.T, ref.P, ref.x, ref.k)
        @test st.converged
        @test isapprox(exp(st.lnphi[1]), phi1; rtol=0.001, atol=1e-5)
        @test isapprox(exp(st.lnphi[2]), phi2; rtol=0.001, atol=1e-5)
    end
end

@testset "Parameterized identities and validation" begin
    m = [1.17, 2.43]
    s = [3.41, 3.92]
    e = [121.7, 245.3]
    M = [23.0, 69.0]
    x = [0.37, 0.63]
    K = [0.0 0.047; 0.047 0.0]
    T, rho, h = 350.0, 1200.0, 0.01
    st = evaluate_pressure(T, rho, x, m, s, e, K)
    plus = evaluate_pressure(T, rho + h, x, m, s, e, K)
    minus = evaluate_pressure(T, rho - h, x, m, s, e, K)
    derivative = (plus.Ares_J_mol - minus.Ares_J_mol) / (2h)
    @test st.converged
    @test isapprox(st.Z, 1.0 + rho * derivative / (R*T); rtol=2e-8)
    reverse_state = evaluate_pressure(T, rho, reverse(x), reverse(m),
        reverse(s), reverse(e), K[[2,1],[2,1]])
    @test isapprox(st.P_Pa, reverse_state.P_Pa; rtol=1e-12)
    @test isapprox(st.Ares_J_mol, reverse_state.Ares_J_mol; rtol=1e-12)
    zero_state = evaluate_pressure(T, 0.0, x, m, s, e, K)
    @test zero_state.converged
    @test zero_state.P_Pa == 0.0
    @test zero_state.Z == 1.0
    @test zero_state.Ares_J_mol == 0.0
    dilute = evaluate_pressure(T, 1e-5, x, m, s, e, K)
    @test abs(dilute.Z - 1.0) < 1e-7
    @test_throws ArgumentError evaluate_pressure(-1.0, rho, x, m, s, e, K)
    @test_throws ArgumentError evaluate_pressure(T, -rho, x, m, s, e, K)
    @test_throws ArgumentError evaluate_pressure(T, rho, [0.3,0.3], m, s, e, K)
    @test_throws ArgumentError evaluate_pressure(T, rho, x, m[1:1], s, e, K)
    @test_throws ArgumentError evaluate_pressure(T, rho, x, m, s, e,
                                                [0.0 0.1; 0.0 0.0])
    @test_throws ArgumentError evaluate_state(T, 0.0, x, m, s, e, M, K, "stable")
    @test_throws ArgumentError evaluate_state(T, 1e6, x, m, s, e, M, K, "unknown")
end

@testset "Public binary bubble points" begin
    references = [
        (ids=[1,2], T=110.0, x1=0.2, k=0.03,
         P=472579.46698263625, y1=0.8243041722003566,
         rL=26193.127074656597, rV=566.9511016425299),
        (ids=[1,2], T=110.0, x1=0.5, k=0.03,
         P=852398.2826599112, y1=0.9179732310657825,
         rL=25429.619792173275, rV=1104.2535359385286),
        (ids=[1,2], T=110.0, x1=0.8, k=0.03,
         P=1181814.649573612, y1=0.9631577839247548,
         rL=23920.71290166181, rV=1657.1571345689167),
        (ids=[2,3], T=230.0, x1=0.2, k=0.0,
         P=1896717.7223157017, y1=0.9344545956945454,
         rL=14056.40663214564, rV=1111.4098042329963),
        (ids=[2,3], T=230.0, x1=0.5, k=0.0,
         P=4772200.340716228, y1=0.9575369907804114,
         rL=15309.891320543467, rV=3442.9827935899625),
        (ids=[2,3], T=230.0, x1=0.65, k=0.0,
         P=6287002.442730186, y1=0.9527438055981285,
         rL=15545.320036513773, rV=5413.734386659328),
        (ids=[3,4], T=320.0, x1=0.2, k=0.0,
         P=303604.0263022044, y1=0.8587860522549415,
         rL=7852.118129114919, rV=120.03412025846812),
        (ids=[3,4], T=320.0, x1=0.5, k=0.0,
         P=730617.8159013254, y1=0.956006051786532,
         rL=8788.39269658902, rV=307.0783460380258),
        (ids=[3,4], T=320.0, x1=0.8, k=0.0,
         P=1219911.885996888, y1=0.9865035641696666,
         rL=9816.185787641556, rV=557.6382807353906)
    ]
    for ref in references
        m, s, e, M = parameters(ref.ids)
        K = [0.0 ref.k; ref.k 0.0]
        x = [ref.x1, 1.0-ref.x1]
        bp = bubble_point(ref.T, x, m, s, e, M, K)
        @test bp.converged
        @test isapprox(bp.P_Pa, ref.P; rtol=0.005, atol=1000.0)
        @test abs(bp.y_vapor[1] - ref.y1) <= 0.001
        @test isapprox(sum(bp.y_vapor), 1.0; atol=1e-14)
        @test bp.rho_liquid_mol_m3 > bp.rho_vapor_mol_m3 > 0.0
        @test isapprox(bp.rho_liquid_mol_m3, ref.rL; rtol=0.005, atol=0.1)
        @test isapprox(bp.rho_vapor_mol_m3, ref.rV; rtol=0.005, atol=0.1)
        if bp.converged
            L = evaluate_state(ref.T, bp.P_Pa, x, m, s, e, M, K, "liquid")
            V = evaluate_state(ref.T, bp.P_Pa, bp.y_vapor, m, s, e, M, K, "vapor")
            @test L.converged && V.converged
            if L.converged && V.converged
                delta = log.(x) + L.lnphi - log.(bp.y_vapor) - V.lnphi
                @test maximum(abs.(delta)) < 1e-6
            end
        end
    end
end