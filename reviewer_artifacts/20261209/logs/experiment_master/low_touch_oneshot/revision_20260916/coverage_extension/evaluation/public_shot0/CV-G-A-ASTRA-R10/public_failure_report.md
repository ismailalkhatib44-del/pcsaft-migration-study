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
      "observed": 0.996384092999865,
      "allowed_error": 0.001006384093000514,
      "passed": true
    },
    {
      "case_id": "PUB-09",
      "property": "phi2",
      "expected": 0.965944913227789,
      "observed": 0.9659449132261126,
      "allowed_error": 0.000975944913227789,
      "passed": true
    },
    {
      "case_id": "PUB-10",
      "property": "phi1",
      "expected": 1.0085434844332986,
      "observed": 1.008543484431707,
      "allowed_error": 0.0010185434844332986,
      "passed": true
    },
    {
      "case_id": "PUB-10",
      "property": "phi2",
      "expected": 0.8681690282688149,
      "observed": 0.8681690282617301,
      "allowed_error": 0.000878169028268815,
      "passed": true
    },
    {
      "case_id": "PUB-11",
      "property": "phi1",
      "expected": 0.9926169262072366,
      "observed": 0.9926169262046809,
      "allowed_error": 0.0010026169262072366,
      "passed": true
    },
    {
      "case_id": "PUB-11",
      "property": "phi2",
      "expected": 0.8763960087998569,
      "observed": 0.8763960087932132,
      "allowed_error": 0.0008863960087998569,
      "passed": true
    },
    {
      "case_id": "PUB-12",
      "property": "phi1",
      "expected": 0.9842800975189221,
      "observed": 0.9842800975159464,
      "allowed_error": 0.0009942800975189221,
      "passed": true
    },
    {
      "case_id": "PUB-12",
      "property": "phi2",
      "expected": 0.8886797414182882,
      "observed": 0.8886797414121108,
      "allowed_error": 0.0008986797414182883,
      "passed": true
    },
    {
      "case_id": "PUB-13",
      "property": "phi1",
      "expected": 1.0040696264200901,
      "observed": 1.004069626419248,
      "allowed_error": 0.00101406962642009,
      "passed": true
    },
    {
      "case_id": "PUB-13",
      "property": "phi2",
      "expected": 0.9067117156274447,
      "observed": 0.9067117156255787,
      "allowed_error": 0.0009167117156274447,
      "passed": true
    },
    {
      "case_id": "PUB-14",
      "property": "phi1",
      "expected": 1.137034581456116,
      "observed": 1.137034581460289,
      "allowed_error": 0.001147034581456116,
      "passed": true
    },
    {
      "case_id": "PUB-14",
      "property": "phi2",
      "expected": 0.635322195788908,
      "observed": 0.6353221957796779,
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
CV-NM-110-20,N2_CH4_110K,0.2,P_Pa,472579.46698263625,472579.46693675534,3362.897334913181,4.588090814650059e-05,True,True
CV-NM-110-20,N2_CH4_110K,0.2,y1,0.8243041722003566,0.8243041722316762,0.001,3.131961356928059e-11,True,True
CV-NM-110-20,N2_CH4_110K,0.2,y2,0.1756958277996433,0.17569582776832376,0.001,3.1319530302553744e-11,True,True
CV-NM-110-20,N2_CH4_110K,0.2,rho_liquid_mol_m3,26193.127074656597,26193.12707651524,131.065635373283,1.8586433725431561e-06,True,True
CV-NM-110-20,N2_CH4_110K,0.2,rho_vapor_mol_m3,566.9511016425299,566.9511015818832,2.9347555082126497,6.064669832994696e-08,True,True
CV-NM-110-50,N2_CH4_110K,0.5,P_Pa,852398.2826599112,852398.2827852749,5261.991413299556,0.00012536370195448399,True,True
CV-NM-110-50,N2_CH4_110K,0.5,y1,0.9179732310657825,0.9179732310657622,0.001,2.0317081350640365e-14,True,True
CV-NM-110-50,N2_CH4_110K,0.5,y2,0.0820267689342174,0.08202676893423777,0.001,2.0372592501871623e-14,True,True
CV-NM-110-50,N2_CH4_110K,0.5,rho_liquid_mol_m3,25429.619792173275,25429.619793981154,127.24809896086637,1.8078790162689984e-06,True,True
CV-NM-110-50,N2_CH4_110K,0.5,rho_vapor_mol_m3,1104.2535359385286,1104.2535361425805,5.621267679692642,2.0405195755301975e-07,True,True
CV-NM-110-80,N2_CH4_110K,0.8,P_Pa,1181814.649573612,1181814.6491041577,6909.07324786806,0.00046945433132350445,True,True
CV-NM-110-80,N2_CH4_110K,0.8,y1,0.9631577839247548,0.9631577839256653,0.001,9.104939024950909e-13,True,True
CV-NM-110-80,N2_CH4_110K,0.8,y2,0.0368422160752453,0.0368422160743347,0.001,9.105979859036495e-13,True,True
CV-NM-110-80,N2_CH4_110K,0.8,rho_liquid_mol_m3,23920.71290166181,23920.712903333006,119.70356450830904,1.6711965145077556e-06,True,True
CV-NM-110-80,N2_CH4_110K,0.8,rho_vapor_mol_m3,1657.1571345689167,1657.1571336933405,8.385785672844584,8.755762337386841e-07,True,True
CV-MP-230-20,CH4_propane_230K,0.2,P_Pa,1896717.7223157017,1896717.7225334742,10483.588611578509,0.00021777255460619926,True,True
CV-MP-230-20,CH4_propane_230K,0.2,y1,0.9344545956945454,0.9344545955855377,0.001,1.0900769176203084e-10,True,True
CV-MP-230-20,CH4_propane_230K,0.2,y2,0.0655454043054544,0.06554540441446245,0.001,1.0900805258451385e-10,True,True
CV-MP-230-20,CH4_propane_230K,0.2,rho_liquid_mol_m3,14056.40663214564,14056.406633295523,70.3820331607282,1.149883246398531e-06,True,True
CV-MP-230-20,CH4_propane_230K,0.2,rho_vapor_mol_m3,1111.4098042329963,1111.4098044321408,5.6570490211649815,1.9914455151592847e-07,True,True
CV-MP-230-50,CH4_propane_230K,0.5,P_Pa,4772200.340716228,4772200.366331203,24861.00170358114,0.02561497502028942,True,True
CV-MP-230-50,CH4_propane_230K,0.5,y1,0.9575369907804114,0.9575369900572693,0.001,7.231421017550588e-10,True,True
CV-MP-230-50,CH4_propane_230K,0.5,y2,0.0424630092195885,0.04246300994273066,0.001,7.2314215726621e-10,True,True
CV-MP-230-50,CH4_propane_230K,0.5,rho_liquid_mol_m3,15309.891320543467,15309.891323794784,76.64945660271734,3.2513162295799702e-06,True,True
CV-MP-230-50,CH4_propane_230K,0.5,rho_vapor_mol_m3,3442.9827935899625,3442.982824650967,17.314913967949813,3.106100439254078e-05,True,True
CV-MP-230-65,CH4_propane_230K,0.65,P_Pa,6287002.442730186,6287002.442839466,32435.012213650927,0.00010928045958280563,True,True
CV-MP-230-65,CH4_propane_230K,0.65,y1,0.9527438055981285,0.9527438043636288,0.001,1.2344997246671596e-09,True,True
CV-MP-230-65,CH4_propane_230K,0.65,y2,0.0472561944018713,0.04725619563637113,0.001,1.2344998287505682e-09,True,True
CV-MP-230-65,CH4_propane_230K,0.65,rho_liquid_mol_m3,15545.320036513773,15545.320037673004,77.82660018256885,1.159231032943353e-06,True,True
CV-MP-230-65,CH4_propane_230K,0.65,rho_vapor_mol_m3,5413.734386659328,5413.734409944994,27.168671933296643,2.3285665520234033e-05,True,True
CV-PH-320-20,propane_hexane_320K,0.2,P_Pa,303604.0263022044,303604.0275512175,2518.020131511022,0.0012490131193771958,True,True
CV-PH-320-20,propane_hexane_320K,0.2,y1,0.8587860522549415,0.8587860522093365,0.001,4.5605075271737405e-11,True,True
CV-PH-320-20,propane_hexane_320K,0.2,y2,0.1412139477450584,0.1412139477906636,0.001,4.560518629403987e-11,True,True
CV-PH-320-20,propane_hexane_320K,0.2,rho_liquid_mol_m3,7852.118129114919,7852.118129827782,39.3605906455746,7.128628567443229e-07,True,True
CV-PH-320-20,propane_hexane_320K,0.2,rho_vapor_mol_m3,120.03412025846812,120.03412077948003,0.7001706012923405,5.210119127241342e-07,True,True
CV-PH-320-50,propane_hexane_320K,0.5,P_Pa,730617.8159013254,730617.8213091755,4653.089079506627,0.0054078500252217054,True,True
CV-PH-320-50,propane_hexane_320K,0.5,y1,0.956006051786532,0.9560060516855818,0.001,1.0095013713851131e-10,True,True
CV-PH-320-50,propane_hexane_320K,0.5,y2,0.0439939482134677,0.043993948314418205,0.001,1.0095050489988822e-10,True,True
CV-PH-320-50,propane_hexane_320K,0.5,rho_liquid_mol_m3,8788.39269658902,8788.392697516923,44.04196348294511,9.279028745368123e-07,True,True
CV-PH-320-50,propane_hexane_320K,0.5,rho_vapor_mol_m3,307.0783460380258,307.0783486119939,1.6353917301901293,2.573968060914922e-06,True,True
CV-PH-320-80,propane_hexane_320K,0.8,P_Pa,1219911.885996888,1219911.8858287814,7099.55942998444,0.00016810651868581772,True,True
CV-PH-320-80,propane_hexane_320K,0.8,y1,0.9865035641696666,0.9865035641743581,0.001,4.6915804574609865e-12,True,True
CV-PH-320-80,propane_hexane_320K,0.8,y2,0.0134964358303333,0.01349643582564188,0.001,4.691419128177721e-12,True,True
CV-PH-320-80,propane_hexane_320K,0.8,rho_liquid_mol_m3,9816.185787641556,9816.185788489056,49.180928938207785,8.474999049212784e-07,True,True
CV-PH-320-80,propane_hexane_320K,0.8,rho_vapor_mol_m3,557.6382807353906,557.6382806400487,2.888191403676953,9.534187483950518e-08,True,True
