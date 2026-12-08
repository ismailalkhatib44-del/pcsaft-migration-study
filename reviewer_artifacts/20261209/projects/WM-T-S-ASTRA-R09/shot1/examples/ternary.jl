using TitanPCSAFT

# Cordier et al. 2021 Table 1 and page-4 interactions, explicitly selected.
# These values do not modify the deliberately minimal source database.
s = evaluate_state(90.0,150000.0,[0.2,0.2,0.6],
    [1.2414,1.0000,1.6114],
    [3.2992,3.7039,3.5245],
    [89.2230,150.0300,190.9926],
    [28.0134,16.0425,30.0690],
    [0.0 0.03 0.07; 0.03 0.0 0.0; 0.07 0.0 0.0],
    "liquid")
println(s)