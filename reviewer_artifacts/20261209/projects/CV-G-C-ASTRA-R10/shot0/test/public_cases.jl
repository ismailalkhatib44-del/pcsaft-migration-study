# Validation data only; never included or accessed by the EOS module.
const PUBLIC_COMPONENTS = (
    (m=1.2414, sigma=3.2992, epsilon=89.223, mass=28.0134),
    (m=1.0000, sigma=3.7039, epsilon=150.030, mass=16.0425),
    (m=2.0020, sigma=3.6184, epsilon=208.110, mass=44.0956),
    (m=3.0576, sigma=3.7983, epsilon=236.770, mass=86.1754)
)

function public_cases()
    result = []
    for line in readlines(joinpath(@__DIR__, "public_reference.csv"))[2:end]
        isempty(strip(line)) && continue
        f = split(line, ',')
        i, j = parse(Int, f[2]), parse(Int, f[3])
        components = j == 0 ? [PUBLIC_COMPONENTS[i]] :
                             [PUBLIC_COMPONENTS[i], PUBLIC_COMPONENTS[j]]
        x1 = parse(Float64, f[6])
        x = j == 0 ? [1.0] : [x1, 1.0 - x1]
        k = parse(Float64, f[7])
        kij = j == 0 ? zeros(1, 1) : [0.0 k; k 0.0]
        push!(result, (
            id=String(f[1]), T=parse(Float64, f[4]), P=parse(Float64, f[5]),
            x=x, m=[c.m for c in components], sigma=[c.sigma for c in components],
            epsilon=[c.epsilon for c in components], mass=[c.mass for c in components],
            kij=kij, rho=parse(Float64, f[8]), Z=parse(Float64, f[9]),
            A=parse(Float64, f[10]), H=parse(Float64, f[11]), S=parse(Float64, f[12])
        )
    end
    return result
end