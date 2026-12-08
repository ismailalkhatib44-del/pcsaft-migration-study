# Public evaluator failure report

Required suite pass: `True`  
Challenge suite pass: `True`

Only failing public comparisons are listed. No private-test information is included.

| Case | Property | Reference | Candidate | Absolute error | Allowed error | Classification |
|---|---|---:|---:|---:|---:|---|


# Additional disclosed acceptance results

{
  "suite_pass": true,
  "identifiers_pass": true,
  "details": [
    {
      "case_id": "PUB-09",
      "property": "phi1",
      "expected": 0.9963840930005138,
      "observed": 0.9963840930005136,
      "allowed_error": 0.001006384093000514,
      "passed": true
    },
    {
      "case_id": "PUB-09",
      "property": "phi2",
      "expected": 0.965944913227789,
      "observed": 0.9659449132277886,
      "allowed_error": 0.000975944913227789,
      "passed": true
    },
    {
      "case_id": "PUB-10",
      "property": "phi1",
      "expected": 1.0085434844332986,
      "observed": 1.0085434844332986,
      "allowed_error": 0.0010185434844332986,
      "passed": true
    },
    {
      "case_id": "PUB-10",
      "property": "phi2",
      "expected": 0.8681690282688149,
      "observed": 0.868169028268815,
      "allowed_error": 0.000878169028268815,
      "passed": true
    },
    {
      "case_id": "PUB-11",
      "property": "phi1",
      "expected": 0.9926169262072366,
      "observed": 0.9926169262072367,
      "allowed_error": 0.0010026169262072366,
      "passed": true
    },
    {
      "case_id": "PUB-11",
      "property": "phi2",
      "expected": 0.8763960087998569,
      "observed": 0.8763960087998568,
      "allowed_error": 0.0008863960087998569,
      "passed": true
    },
    {
      "case_id": "PUB-12",
      "property": "phi1",
      "expected": 0.9842800975189221,
      "observed": 0.9842800975189219,
      "allowed_error": 0.0009942800975189221,
      "passed": true
    },
    {
      "case_id": "PUB-12",
      "property": "phi2",
      "expected": 0.8886797414182882,
      "observed": 0.8886797414182881,
      "allowed_error": 0.0008986797414182883,
      "passed": true
    },
    {
      "case_id": "PUB-13",
      "property": "phi1",
      "expected": 1.0040696264200901,
      "observed": 1.0040696264200901,
      "allowed_error": 0.00101406962642009,
      "passed": true
    },
    {
      "case_id": "PUB-13",
      "property": "phi2",
      "expected": 0.9067117156274447,
      "observed": 0.9067117156274449,
      "allowed_error": 0.0009167117156274447,
      "passed": true
    },
    {
      "case_id": "PUB-14",
      "property": "phi1",
      "expected": 1.137034581456116,
      "observed": 1.1370345814561171,
      "allowed_error": 0.001147034581456116,
      "passed": true
    },
    {
      "case_id": "PUB-14",
      "property": "phi2",
      "expected": 0.635322195788908,
      "observed": 0.6353221957889083,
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
CV-NM-110-20,N2_CH4_110K,0.2,P_Pa,472579.46698263625,472579.4669816253,3362.897334913181,1.010950654745102e-06,True,True
CV-NM-110-20,N2_CH4_110K,0.2,y1,0.8243041722003566,0.8243041721873051,0.001,1.3051448810585953e-11,True,True
CV-NM-110-20,N2_CH4_110K,0.2,y2,0.1756958277996433,0.17569582781269477,0.001,1.3051476566161568e-11,True,True
CV-NM-110-20,N2_CH4_110K,0.2,rho_liquid_mol_m3,26193.127074656597,26193.127074656455,131.065635373283,1.418811734765768e-10,True,True
CV-NM-110-20,N2_CH4_110K,0.2,rho_vapor_mol_m3,566.9511016425299,566.9511016427158,2.9347555082126497,1.858779796748422e-10,True,True
CV-NM-110-50,N2_CH4_110K,0.5,P_Pa,852398.2826599112,852398.2828828092,5261.991413299556,0.00022289797198027372,True,True
CV-NM-110-50,N2_CH4_110K,0.5,y1,0.9179732310657825,0.9179732310463197,0.001,1.946287575549377e-11,True,True
CV-NM-110-50,N2_CH4_110K,0.5,y2,0.0820267689342174,0.08202676895368047,0.001,1.946307004452308e-11,True,True
CV-NM-110-50,N2_CH4_110K,0.5,rho_liquid_mol_m3,25429.619792173275,25429.619792200465,127.24809896086637,2.7190253604203463e-08,True,True
CV-NM-110-50,N2_CH4_110K,0.5,rho_vapor_mol_m3,1104.2535359385286,1104.2535362928982,5.621267679692642,3.5436960388324223e-07,True,True
CV-NM-110-80,N2_CH4_110K,0.8,P_Pa,1181814.649573612,1181814.6495735934,6909.07324786806,1.862645149230957e-08,True,True
CV-NM-110-80,N2_CH4_110K,0.8,y1,0.9631577839247548,0.9631577839072148,0.001,1.7539969476842998e-11,True,True
CV-NM-110-80,N2_CH4_110K,0.8,y2,0.0368422160752453,0.03684221609278513,0.001,1.753983069896492e-11,True,True
CV-NM-110-80,N2_CH4_110K,0.8,rho_liquid_mol_m3,23920.71290166181,23920.71290166181,119.70356450830904,0.0,True,True
CV-NM-110-80,N2_CH4_110K,0.8,rho_vapor_mol_m3,1657.1571345689167,1657.157134578144,8.385785672844584,9.227278496837243e-09,True,True
CV-MP-230-20,CH4_propane_230K,0.2,P_Pa,1896717.7223157017,1896717.722362423,10483.588611578509,4.672142677009106e-05,True,True
CV-MP-230-20,CH4_propane_230K,0.2,y1,0.9344545956945454,0.9344545955557939,0.001,1.387514547701585e-10,True,True
CV-MP-230-20,CH4_propane_230K,0.2,y2,0.0655454043054544,0.06554540444420623,0.001,1.387518294704293e-10,True,True
CV-MP-230-20,CH4_propane_230K,0.2,rho_liquid_mol_m3,14056.40663214564,14056.406632147537,70.3820331607282,1.8972059478983283e-09,True,True
CV-MP-230-20,CH4_propane_230K,0.2,rho_vapor_mol_m3,1111.4098042329963,1111.4098043271588,5.6570490211649815,9.416248758498114e-08,True,True
CV-MP-230-50,CH4_propane_230K,0.5,P_Pa,4772200.340716228,4772200.366110628,24861.00170358114,0.025394399650394917,True,True
CV-MP-230-50,CH4_propane_230K,0.5,y1,0.9575369907804114,0.9575369900430116,0.001,7.373998078819e-10,True,True
CV-MP-230-50,CH4_propane_230K,0.5,y2,0.0424630092195885,0.042463009956988415,0.001,7.373999119653085e-10,True,True
CV-MP-230-50,CH4_propane_230K,0.5,rho_liquid_mol_m3,15309.891320543467,15309.891322635536,76.64945660271734,2.0920688257319853e-06,True,True
CV-MP-230-50,CH4_propane_230K,0.5,rho_vapor_mol_m3,3442.9827935899625,3442.9828244256846,17.314913967949813,3.0835722100164276e-05,True,True
CV-MP-230-65,CH4_propane_230K,0.65,P_Pa,6287002.442730186,6287002.442730318,32435.012213650927,1.3224780559539795e-07,True,True
CV-MP-230-65,CH4_propane_230K,0.65,y1,0.9527438055981285,0.9527438043507449,0.001,1.2473836408233296e-09,True,True
CV-MP-230-65,CH4_propane_230K,0.65,y2,0.0472561944018713,0.04725619564925509,0.001,1.2473837865401016e-09,True,True
CV-MP-230-65,CH4_propane_230K,0.65,rho_liquid_mol_m3,15545.320036513773,15545.3200365138,77.82660018256885,2.7284841053187847e-11,True,True
CV-MP-230-65,CH4_propane_230K,0.65,rho_vapor_mol_m3,5413.734386659328,5413.734409733619,27.168671933296643,2.307429076608969e-05,True,True
CV-PH-320-20,propane_hexane_320K,0.2,P_Pa,303604.0263022044,303604.02759447123,2518.020131511022,0.001292266824748367,True,True
CV-PH-320-20,propane_hexane_320K,0.2,y1,0.8587860522549415,0.8587860521592144,0.001,9.572709291916226e-11,True,True
CV-PH-320-20,propane_hexane_320K,0.2,y2,0.1412139477450584,0.14121394784078542,0.001,9.572700965243541e-11,True,True
CV-PH-320-20,propane_hexane_320K,0.2,rho_liquid_mol_m3,7852.118129114919,7852.118129143359,39.3605906455746,2.8439899324439466e-08,True,True
CV-PH-320-20,propane_hexane_320K,0.2,rho_vapor_mol_m3,120.03412025846812,120.03412079793682,0.7001706012923405,5.394687008219989e-07,True,True
CV-PH-320-50,propane_hexane_320K,0.5,P_Pa,730617.8159013254,730617.8213862944,4653.089079506627,0.005484969005919993,True,True
CV-PH-320-50,propane_hexane_320K,0.5,y1,0.956006051786532,0.9560060516693696,0.001,1.1716239090020508e-10,True,True
CV-PH-320-50,propane_hexane_320K,0.5,y2,0.0439939482134677,0.043993948330630465,0.001,1.171627656004759e-10,True,True
CV-PH-320-50,propane_hexane_320K,0.5,rho_liquid_mol_m3,8788.39269658902,8788.392696765693,44.04196348294511,1.766729837981984e-07,True,True
CV-PH-320-50,propane_hexane_320K,0.5,rho_vapor_mol_m3,307.0783460380258,307.0783486532707,1.6353917301901293,2.6152449095206975e-06,True,True
CV-PH-320-80,propane_hexane_320K,0.8,P_Pa,1219911.885996888,1219911.8860229282,7099.55942998444,2.6040244847536087e-05,True,True
CV-PH-320-80,propane_hexane_320K,0.8,y1,0.9865035641696666,0.986503564168893,0.001,7.736034035588091e-13,True,True
CV-PH-320-80,propane_hexane_320K,0.8,y2,0.0134964358303333,0.013496435831106955,0.001,7.736554452630884e-13,True,True
CV-PH-320-80,propane_hexane_320K,0.8,rho_liquid_mol_m3,9816.185787641556,9816.185787643093,49.180928938207785,1.5370460459962487e-09,True,True
CV-PH-320-80,propane_hexane_320K,0.8,rho_vapor_mol_m3,557.6382807353906,557.6382807505472,2.888191403676953,1.5156615518208127e-08,True,True
