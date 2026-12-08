using TitanPCSAFT

for phase in ("vapor", "liquid")
    q = (species=["N2", "CH4"], x=[0.2, 0.8], phase=phase,
         T_K=90.0, P_Pa=1.5e5)
    s = pcsaft_PT(q)
    println((phase=phase, result=s))
    if s.converged
        recovered = pcsaft_Prho((species=q.species, x=q.x, phase=phase,
                                P_Pa=q.P_Pa, rho_kg_m3=s.rho))
        println((recovered_temperature=recovered.T, converged=recovered.converged))
    end
end

# The original third demonstration needs C2H6 data absent from the frozen
# source database. To use the supplied paper's separate Titan parameter set:
m = [1.2414, 1.0000, 1.6114]
sigma = [3.2992, 3.7039, 3.5245]
epsilon = [89.2230, 150.0300, 190.9926]
mass = [28.0134, 16.0425, 30.0690]
kij = [0.0 0.03 0.07; 0.03 0.0 0.0; 0.07 0.0 0.0]
println(evaluate_state(90.0, 1.5e5, [0.2, 0.2, 0.6],
                       m, sigma, epsilon, mass, kij, "liquid"))