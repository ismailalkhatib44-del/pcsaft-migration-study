using TitanPCSAFT

r = pcsaft_demo((;))
for (phase,record) in zip(("vapor","liquid"),r.records)
    println(phase, ": ",record)
end
for reason in r.unsupported_examples
    println("Unavailable source example: ",reason)
end

q = (species=["N2","CH4"],x=[0.2,0.8],phase="liquid",T_K=90.0,P_Pa=1.5e5)
s = pcsaft_PT(q)
if s.converged
    inv = pcsaft_Prho(merge(q,(rho_kg_m3=s.rho,)))
    println("Binary inverse temperature: ",inv)
    println("Expansion: ",alphaV(q))
    println("Heat capacities and sound: ",cpcv_ssound(q))
end