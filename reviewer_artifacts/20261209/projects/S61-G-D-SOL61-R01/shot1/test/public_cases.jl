# Frozen public material is used only in tests, never in the EOS.
# Parameters are from the supplied fixture rather than substituted from
# the paper's different nitrogen parameterization.
const PUBLIC_PARAMETERS = Dict(
    :N2 => (m=1.2414, sigma=3.2992, epsilon=89.223, mass=28.0134),
    :CH4 => (m=1.0000, sigma=3.7039, epsilon=150.030, mass=16.0425),
    :propane => (m=2.0020, sigma=3.6184, epsilon=208.110, mass=44.0956),
    :hexane => (m=3.0576, sigma=3.7983, epsilon=236.770, mass=86.1754)
)

# component 1, component 2, K, Pa, x1, mol/m3, Z, Ares, Hres, density-reference Sres
const PUBLIC_ROWS = [
    (:N2, nothing, 298.15, 1.0e6, 1.00, 404.64, 0.9969, -7.9182, -68.22, -0.1768),
    (:N2, nothing, 298.15, 1.0e7, 1.00, 4062.73, 0.9929, -50.5755, -608.18, -1.8113),
    (:CH4, nothing, 298.15, 1.0e6, 1.00, 411.07, 0.9813, -46.8815, -163.74, -0.2367),
    (:CH4, nothing, 298.15, 1.0e7, 1.00, 4815.90, 0.8376, -478.8895, -1693.05, -2.7223),
    (:propane, nothing, 423.15, 1.0e6, 1.00, 301.06, 0.9441, -199.8159, -615.21, -0.5170),
    (:propane, nothing, 423.15, 1.0e7, 1.00, 5864.61, 0.4847, -2836.5004, -8681.56, -9.5284),
    (:hexane, nothing, 548.15, 1.0e6, 1.00, 243.31, 0.9018, -462.6493, -1444.48, -0.9745),
    (:hexane, nothing, 548.15, 1.0e7, 1.00, 4475.52, 0.4903, -5208.2323, -17111.90, -17.4778),
    (:N2, :CH4, 298.15, 2.0e6, 0.50, 822.09, 0.9814, -47.8709, -216.35, -0.4103),
    (:N2, :CH4, 298.15, 8.0e6, 0.25, 3561.67, 0.9061, -269.2326, -1067.81, -1.8976),
    (:N2, :CH4, 298.15, 8.0e6, 0.50, 3431.49, 0.9405, -177.2957, -837.18, -1.7182),
    (:N2, :CH4, 298.15, 8.0e6, 0.75, 3333.73, 0.9680, -103.8937, -651.16, -1.5698),
    (:CH4, :propane, 423.15, 2.0e6, 0.50, 596.37, 0.9532, -169.1060, -580.44, -0.5830),
    (:CH4, :propane, 423.15, 8.0e6, 0.25, 3259.66, 0.6976, -1287.0971, -4100.81, -4.1349),
    (:CH4, :propane, 423.15, 8.0e6, 0.50, 2751.76, 0.8263, -706.2933, -2441.60, -2.6569),
    (:CH4, :propane, 423.15, 8.0e6, 0.75, 2483.84, 0.9155, -339.8320, -1374.14, -1.7414),
    (:propane, :hexane, 548.15, 2.0e6, 0.50, 491.64, 0.8926, -512.7661, -1676.75, -1.2304),
    (:propane, :hexane, 548.15, 8.0e6, 0.25, 3525.82, 0.4978, -3623.4371, -11748.81, -10.6481),
    (:propane, :hexane, 548.15, 8.0e6, 0.50, 2820.63, 0.6223, -2363.0848, -7785.79, -6.7525),
    (:propane, :hexane, 548.15, 8.0e6, 0.75, 2363.49, 0.7427, -1472.5881, -5068.77, -4.4211)
]

function public_inputs(c1, c2, x1)
    names = c2 === nothing ? [c1] : [c1, c2]
    p = [PUBLIC_PARAMETERS[name] for name in names]
    x = c2 === nothing ? [1.0] : [x1, 1.0 - x1]
    m = [q.m for q in p]
    sigma = [q.sigma for q in p]
    epsilon = [q.epsilon for q in p]
    mass = [q.mass for q in p]
    kij = zeros(length(names), length(names))
    if c1 == :N2 && c2 == :CH4
        kij[1, 2] = kij[2, 1] = 0.030
    end
    (x=x, m=m, sigma=sigma, epsilon=epsilon, mass=mass, kij=kij)
end