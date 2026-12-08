# Supplied public data, used exclusively for validation.
# Tuple parameters are (molar_mass_g_mol, m, sigma_A, epsilon_K).
const REFERENCE_COMPONENTS = Dict(
    "N2" => (28.0134, 1.2414, 3.2992, 89.223),
    "CH4" => (16.0425, 1.0000, 3.7039, 150.030),
    "propane" => (44.0956, 2.0020, 3.6184, 208.110),
    "n-hexane" => (86.1754, 3.0576, 3.7983, 236.770)
)

function reference_row(id, T, P, names, x1, kij, rho, Z, A, H, S)
    (id=id, T=T, P=P, names=names, x1=x1, kij=kij,
     rho=rho, Z=Z, A=A, H=H, S=S)
end

const PUBLIC_REFERENCE = [
    reference_row("PUB-01", 298.15, 1e6, ("N2",), 1.0, 0.0,
                  404.64, 0.9969, -7.9182, -68.22, -0.1768),
    reference_row("PUB-02", 298.15, 1e7, ("N2",), 1.0, 0.0,
                  4062.73, 0.9929, -50.5755, -608.18, -1.8113),
    reference_row("PUB-03", 298.15, 1e6, ("CH4",), 1.0, 0.0,
                  411.07, 0.9813, -46.8815, -163.74, -0.2367),
    reference_row("PUB-04", 298.15, 1e7, ("CH4",), 1.0, 0.0,
                  4815.90, 0.8376, -478.8895, -1693.05, -2.7223),
    reference_row("PUB-05", 423.15, 1e6, ("propane",), 1.0, 0.0,
                  301.06, 0.9441, -199.8159, -615.21, -0.5170),
    reference_row("PUB-06", 423.15, 1e7, ("propane",), 1.0, 0.0,
                  5864.61, 0.4847, -2836.5004, -8681.56, -9.5284),
    reference_row("PUB-07", 548.15, 1e6, ("n-hexane",), 1.0, 0.0,
                  243.31, 0.9018, -462.6493, -1444.48, -0.9745),
    reference_row("PUB-08", 548.15, 1e7, ("n-hexane",), 1.0, 0.0,
                  4475.52, 0.4903, -5208.2323, -17111.90, -17.4778),
    reference_row("PUB-09", 298.15, 2e6, ("N2", "CH4"), 0.50, 0.030,
                  822.09, 0.9814, -47.8709, -216.35, -0.4103),
    reference_row("PUB-10", 298.15, 8e6, ("N2", "CH4"), 0.25, 0.030,
                  3561.67, 0.9061, -269.2326, -1067.81, -1.8976),
    reference_row("PUB-11", 298.15, 8e6, ("N2", "CH4"), 0.50, 0.030,
                  3431.49, 0.9405, -177.2957, -837.18, -1.7182),
    reference_row("PUB-12", 298.15, 8e6, ("N2", "CH4"), 0.75, 0.030,
                  3333.73, 0.9680, -103.8937, -651.16, -1.5698),
    reference_row("PUB-13", 423.15, 2e6, ("CH4", "propane"), 0.50, 0.0,
                  596.37, 0.9532, -169.1060, -580.44, -0.5830),
    reference_row("PUB-14", 423.15, 8e6, ("CH4", "propane"), 0.25, 0.0,
                  3259.66, 0.6976, -1287.0971, -4100.81, -4.1349),
    reference_row("PUB-15", 423.15, 8e6, ("CH4", "propane"), 0.50, 0.0,
                  2751.76, 0.8263, -706.2933, -2441.60, -2.6569),
    reference_row("PUB-16", 423.15, 8e6, ("CH4", "propane"), 0.75, 0.0,
                  2483.84, 0.9155, -339.8320, -1374.14, -1.7414),
    reference_row("PUB-17", 548.15, 2e6, ("propane", "n-hexane"), 0.50, 0.0,
                  491.64, 0.8926, -512.7661, -1676.75, -1.2304),
    reference_row("PUB-18", 548.15, 8e6, ("propane", "n-hexane"), 0.25, 0.0,
                  3525.82, 0.4978, -3623.4371, -11748.81, -10.6481),
    reference_row("PUB-19", 548.15, 8e6, ("propane", "n-hexane"), 0.50, 0.0,
                  2820.63, 0.6223, -2363.0848, -7785.79, -6.7525),
    reference_row("PUB-20", 548.15, 8e6, ("propane", "n-hexane"), 0.75, 0.0,
                  2363.49, 0.7427, -1472.5881, -5068.77, -4.4211)
]

function reference_inputs(row)
    parameters = [REFERENCE_COMPONENTS[name] for name in row.names]
    n = length(parameters)
    mass = [v[1] for v in parameters]
    m = [v[2] for v in parameters]
    sigma = [v[3] for v in parameters]
    epsilon = [v[4] for v in parameters]
    x = n == 1 ? [1.0] : [row.x1, 1.0 - row.x1]
    kij = n == 1 ? zeros(1, 1) : [0.0 row.kij; row.kij 0.0]
    (x=x, m=m, sigma=sigma, epsilon=epsilon, mass=mass, kij=kij)
end