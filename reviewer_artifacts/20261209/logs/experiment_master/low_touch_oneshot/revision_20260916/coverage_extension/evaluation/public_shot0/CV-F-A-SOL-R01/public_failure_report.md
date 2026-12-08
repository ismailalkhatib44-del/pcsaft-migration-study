# Public evaluator failure report

Required suite pass: `True`  
Challenge suite pass: `False`

Only failing public comparisons are listed. No private-test information is included.

| Case | Property | Reference | Candidate | Absolute error | Allowed error | Classification |
|---|---|---:|---:|---:|---:|---|
| PUB-01 | Sres_J_mol_K | -0.1768 | -0.2022830719298349 | 0.0254830719298349 | 0.005884 | materially_incorrect |
| PUB-02 | Sres_J_mol_K | -1.8113 | -1.8704142434477673 | 0.05911424344776739 | 0.0140565 | materially_incorrect |
| PUB-03 | Sres_J_mol_K | -0.2367 | -0.39342081231791093 | 0.15672081231791093 | 0.0061835 | materially_incorrect |
| PUB-04 | Sres_J_mol_K | -2.7223 | -4.195425892697447 | 1.4731258926974466 | 0.0186115 | materially_incorrect |
| PUB-05 | Sres_J_mol_K | -0.517 | -0.9951541432012859 | 0.4781541432012859 | 0.007585 | materially_incorrect |
| PUB-06 | Sres_J_mol_K | -9.5284 | -15.550701425236571 | 6.022301425236572 | 0.052641999999999994 | materially_incorrect |
| PUB-07 | Sres_J_mol_K | -0.9745 | -1.834117302182074 | 0.859617302182074 | 0.0098725 | materially_incorrect |
| PUB-08 | Sres_J_mol_K | -17.4778 | -23.40461154328112 | 5.926811543281122 | 0.092389 | materially_incorrect |
| PUB-09 | Sres_J_mol_K | -0.4103 | -0.5665249292800799 | 0.15622492928007992 | 0.0070515000000000005 | materially_incorrect |
| PUB-10 | Sres_J_mol_K | -1.8976 | -2.7175754688505895 | 0.8199754688505896 | 0.014488000000000001 | materially_incorrect |
| PUB-11 | Sres_J_mol_K | -1.7182 | -2.228598265361133 | 0.510398265361133 | 0.013590999999999999 | materially_incorrect |
| PUB-12 | Sres_J_mol_K | -1.5698 | -1.8398847240862224 | 0.2700847240862223 | 0.012849 | materially_incorrect |
| PUB-13 | Sres_J_mol_K | -0.583 | -0.9814802129793391 | 0.3984802129793391 | 0.007915 | materially_incorrect |
| PUB-14 | Sres_J_mol_K | -4.1349 | -7.1293603062669995 | 2.9944603062669994 | 0.025674500000000003 | materially_incorrect |
| PUB-15 | Sres_J_mol_K | -2.6569 | -4.243042402061166 | 1.5861424020611659 | 0.0182845 | materially_incorrect |
| PUB-16 | Sres_J_mol_K | -1.7414 | -2.4758008240121194 | 0.7344008240121194 | 0.013707 | materially_incorrect |
| PUB-17 | Sres_J_mol_K | -1.2304 | -2.1751762068775444 | 0.9447762068775445 | 0.011151999999999999 | materially_incorrect |
| PUB-18 | Sres_J_mol_K | -10.6481 | -16.447165846927987 | 5.799065846927988 | 0.058240499999999994 | materially_incorrect |
| PUB-19 | Sres_J_mol_K | -6.7525 | -10.696119903158687 | 3.9436199031586865 | 0.0387625 | materially_incorrect |
| PUB-20 | Sres_J_mol_K | -4.4211 | -6.894563710969262 | 2.473463710969262 | 0.0271055 | materially_incorrect |


# Additional disclosed acceptance results

{
  "suite_pass": true,
  "identifiers_pass": true,
  "details": [
    {
      "case_id": "PUB-09",
      "property": "phi1",
      "expected": 0.9963840930005138,
      "observed": 0.9963840930006841,
      "allowed_error": 0.001006384093000514,
      "passed": true
    },
    {
      "case_id": "PUB-09",
      "property": "phi2",
      "expected": 0.965944913227789,
      "observed": 0.9659449132289262,
      "allowed_error": 0.000975944913227789,
      "passed": true
    },
    {
      "case_id": "PUB-10",
      "property": "phi1",
      "expected": 1.0085434844332986,
      "observed": 1.0085434844065544,
      "allowed_error": 0.0010185434844332986,
      "passed": true
    },
    {
      "case_id": "PUB-10",
      "property": "phi2",
      "expected": 0.8681690282688149,
      "observed": 0.8681690282881461,
      "allowed_error": 0.000878169028268815,
      "passed": true
    },
    {
      "case_id": "PUB-11",
      "property": "phi1",
      "expected": 0.9926169262072366,
      "observed": 0.9926169261954401,
      "allowed_error": 0.0010026169262072366,
      "passed": true
    },
    {
      "case_id": "PUB-11",
      "property": "phi2",
      "expected": 0.8763960087998569,
      "observed": 0.8763960088227245,
      "allowed_error": 0.0008863960087998569,
      "passed": true
    },
    {
      "case_id": "PUB-12",
      "property": "phi1",
      "expected": 0.9842800975189221,
      "observed": 0.9842800975064303,
      "allowed_error": 0.0009942800975189221,
      "passed": true
    },
    {
      "case_id": "PUB-12",
      "property": "phi2",
      "expected": 0.8886797414182882,
      "observed": 0.8886797414365816,
      "allowed_error": 0.0008986797414182883,
      "passed": true
    },
    {
      "case_id": "PUB-13",
      "property": "phi1",
      "expected": 1.0040696264200901,
      "observed": 1.0040696264357973,
      "allowed_error": 0.00101406962642009,
      "passed": true
    },
    {
      "case_id": "PUB-13",
      "property": "phi2",
      "expected": 0.9067117156274447,
      "observed": 0.9067117156803901,
      "allowed_error": 0.0009167117156274447,
      "passed": true
    },
    {
      "case_id": "PUB-14",
      "property": "phi1",
      "expected": 1.137034581456116,
      "observed": 1.1370345813034555,
      "allowed_error": 0.001147034581456116,
      "passed": true
    },
    {
      "case_id": "PUB-14",
      "property": "phi2",
      "expected": 0.635322195788908,
      "observed": 0.6353221958867329,
      "allowed_error": 0.000645322195788908,
      "passed": true
    }
  ]
}

Bubble point results:
case_id,curve_id,x1,converged,physically_consistent,all_numeric_targets_pass,point_pass
CV-NM-110-20,N2_CH4_110K,0.2,True,True,True,True
CV-NM-110-50,N2_CH4_110K,0.5,True,True,True,True
CV-NM-110-80,N2_CH4_110K,0.8,True,True,True,True
CV-MP-230-20,CH4_propane_230K,0.2,True,True,True,True
CV-MP-230-50,CH4_propane_230K,0.5,True,True,True,True
CV-MP-230-65,CH4_propane_230K,0.65,True,True,True,True
CV-PH-320-20,propane_hexane_320K,0.2,True,True,True,True
CV-PH-320-50,propane_hexane_320K,0.5,True,True,True,True
CV-PH-320-80,propane_hexane_320K,0.8,True,True,True,True

Numeric targets:
case_id,curve_id,x1,property,reference,candidate,allowed_error,absolute_error,converged,pass
CV-NM-110-20,N2_CH4_110K,0.2,P_Pa,472579.46698263625,472579.4674103229,3362.897334913181,0.00042768666753545403,True,True
CV-NM-110-20,N2_CH4_110K,0.2,y1,0.8243041722003566,0.8243041720559757,0.001,1.4438084061652035e-10,True,True
CV-NM-110-20,N2_CH4_110K,0.2,y2,0.1756958277996433,0.17569582794402427,0.001,1.4438097939439842e-10,True,True
CV-NM-110-20,N2_CH4_110K,0.2,rho_liquid_mol_m3,26193.127074656597,26193.127074688713,131.065635373283,3.211607690900564e-08,True,True
CV-NM-110-20,N2_CH4_110K,0.2,rho_vapor_mol_m3,566.9511016425299,566.9511022166336,2.9347555082126497,5.741036375184194e-07,True,True
CV-NM-110-50,N2_CH4_110K,0.5,P_Pa,852398.2826599112,852398.2836157315,5261.991413299556,0.0009558203164488077,True,True
CV-NM-110-50,N2_CH4_110K,0.5,y1,0.9179732310657825,0.9179732310535448,0.001,1.2237766355838176e-11,True,True
CV-NM-110-50,N2_CH4_110K,0.5,y2,0.0820267689342174,0.08202676894645522,0.001,1.2237821866989407e-11,True,True
CV-NM-110-50,N2_CH4_110K,0.5,rho_liquid_mol_m3,25429.619792173275,25429.619792289905,127.24809896086637,1.1662996257655323e-07,True,True
CV-NM-110-50,N2_CH4_110K,0.5,rho_vapor_mol_m3,1104.2535359385286,1104.253537443859,5.621267679692642,1.5053303741296986e-06,True,True
CV-NM-110-80,N2_CH4_110K,0.8,P_Pa,1181814.649573612,1181814.6472391554,6909.07324786806,0.0023344566579908133,True,True
CV-NM-110-80,N2_CH4_110K,0.8,y1,0.9631577839247548,0.9631577839251386,0.001,3.838040996129166e-13,True,True
CV-NM-110-80,N2_CH4_110K,0.8,y2,0.0368422160752453,0.03684221607486138,0.001,3.8392206080928304e-13,True,True
CV-NM-110-80,N2_CH4_110K,0.8,rho_liquid_mol_m3,23920.71290166181,23920.71290108958,119.70356450830904,5.722286005038768e-07,True,True
CV-NM-110-80,N2_CH4_110K,0.8,rho_vapor_mol_m3,1657.1571345689167,1657.1571301294891,8.385785672844584,4.439427584657096e-06,True,True
CV-MP-230-20,CH4_propane_230K,0.2,P_Pa,1896717.7223157017,1896717.7204991968,10483.588611578509,0.001816504867747426,True,True
CV-MP-230-20,CH4_propane_230K,0.2,y1,0.9344545956945454,0.9344545956059739,0.001,8.85714834808482e-11,True,True
CV-MP-230-20,CH4_propane_230K,0.2,y2,0.0655454043054544,0.06554540439402612,0.001,8.857171940324093e-11,True,True
CV-MP-230-20,CH4_propane_230K,0.2,rho_liquid_mol_m3,14056.40663214564,14056.406632072658,70.3820331607282,7.298149284906685e-08,True,True
CV-MP-230-20,CH4_propane_230K,0.2,rho_vapor_mol_m3,1111.4098042329963,1111.4098030725643,5.6570490211649815,1.1604320206970442e-06,True,True
CV-MP-230-50,CH4_propane_230K,0.5,P_Pa,4772200.340716228,4772200.362122113,24861.00170358114,0.021405884996056557,True,True
CV-MP-230-50,CH4_propane_230K,0.5,y1,0.9575369907804114,0.9575369900952589,0.001,6.851524902984352e-10,True,True
CV-MP-230-50,CH4_propane_230K,0.5,y2,0.0424630092195885,0.042463009904741056,0.001,6.851525527484803e-10,True,True
CV-MP-230-50,CH4_propane_230K,0.5,rho_liquid_mol_m3,15309.891320543467,15309.891322306948,76.64945660271734,1.7634811229072511e-06,True,True
CV-MP-230-50,CH4_propane_230K,0.5,rho_vapor_mol_m3,3442.9827935899625,3442.9828199527074,17.314913967949813,2.6362744847574504e-05,True,True
CV-MP-230-65,CH4_propane_230K,0.65,P_Pa,6287002.442730186,6287002.430380736,32435.012213650927,0.012349450029432774,True,True
CV-MP-230-65,CH4_propane_230K,0.65,y1,0.9527438055981285,0.952743804567691,0.001,1.0304375130942844e-09,True,True
CV-MP-230-65,CH4_propane_230K,0.65,y2,0.0472561944018713,0.04725619543230897,0.001,1.0304376657499503e-09,True,True
CV-MP-230-65,CH4_propane_230K,0.65,rho_liquid_mol_m3,15545.320036513773,15545.320034635059,77.82660018256885,1.8787141016218811e-06,True,True
CV-MP-230-65,CH4_propane_230K,0.65,rho_vapor_mol_m3,5413.734386659328,5413.734386844203,27.168671933296643,1.8487480701878667e-07,True,True
CV-PH-320-20,propane_hexane_320K,0.2,P_Pa,303604.0263022044,303604.02774236916,2518.020131511022,0.0014401647495105863,True,True
CV-PH-320-20,propane_hexane_320K,0.2,y1,0.8587860522549415,0.8587860517935029,0.001,4.6143866505587994e-10,True,True
CV-PH-320-20,propane_hexane_320K,0.2,y2,0.1412139477450584,0.14121394820649713,0.001,4.6143872056703117e-10,True,True
CV-PH-320-20,propane_hexane_320K,0.2,rho_liquid_mol_m3,7852.118129114919,7852.118129146607,39.3605906455746,3.1688614399172366e-08,True,True
CV-PH-320-20,propane_hexane_320K,0.2,rho_vapor_mol_m3,120.03412025846812,120.03412086330155,0.7001706012923405,6.048334313391024e-07,True,True
CV-PH-320-50,propane_hexane_320K,0.5,P_Pa,730617.8159013254,730617.8218915283,4653.089079506627,0.005990202887915075,True,True
CV-PH-320-50,propane_hexane_320K,0.5,y1,0.956006051786532,0.9560060516542362,0.001,1.3229572992656813e-10,True,True
CV-PH-320-50,propane_hexane_320K,0.5,y2,0.0439939482134677,0.043993948345763756,0.001,1.322960560545816e-10,True,True
CV-PH-320-50,propane_hexane_320K,0.5,rho_liquid_mol_m3,8788.39269658902,8788.392696782264,44.04196348294511,1.9324397726450115e-07,True,True
CV-PH-320-50,propane_hexane_320K,0.5,rho_vapor_mol_m3,307.0783460380258,307.07834888995444,1.6353917301901293,2.851928627478628e-06,True,True
CV-PH-320-80,propane_hexane_320K,0.8,P_Pa,1219911.885996888,1219911.8846226383,7099.55942998444,0.001374249579384923,True,True
CV-PH-320-80,propane_hexane_320K,0.8,y1,0.9865035641696666,0.9865035641853943,0.001,1.5727752433747355e-11,True,True
CV-PH-320-80,propane_hexane_320K,0.8,y2,0.0134964358303333,0.01349643581460569,0.001,1.5727610186422325e-11,True,True
CV-PH-320-80,propane_hexane_320K,0.8,rho_liquid_mol_m3,9816.185787641556,9816.18578756085,49.180928938207785,8.07067408459261e-08,True,True
CV-PH-320-80,propane_hexane_320K,0.8,rho_vapor_mol_m3,557.6382807353906,557.6382799425322,2.888191403676953,7.928583727334626e-07,True,True
