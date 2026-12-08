using TitanPCSAFT

r = pcsaft_demo((;))
println(r)
r.converged || error("demonstration failed")