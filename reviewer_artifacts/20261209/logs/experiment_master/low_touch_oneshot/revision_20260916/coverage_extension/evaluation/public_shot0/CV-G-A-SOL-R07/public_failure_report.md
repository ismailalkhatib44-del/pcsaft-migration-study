# Public evaluator failure report

Required suite pass: `True`  
Challenge suite pass: `False`

Only failing public comparisons are listed. No private-test information is included.

| Case | Property | Reference | Candidate | Absolute error | Allowed error | Classification |
|---|---|---:|---:|---:|---:|---|
| PUB-01 | Sres_J_mol_K | -0.1768 | -0.20228307455586503 | 0.025483074555865015 | 0.005884 | materially_incorrect |
| PUB-02 | Sres_J_mol_K | -1.8113 | -1.87041426848677 | 0.05911426848677004 | 0.0140565 | materially_incorrect |
| PUB-03 | Sres_J_mol_K | -0.2367 | -0.3934208176617698 | 0.1567208176617698 | 0.0061835 | materially_incorrect |
| PUB-04 | Sres_J_mol_K | -2.7223 | -4.19542594846817 | 1.4731259484681698 | 0.0186115 | materially_incorrect |
| PUB-05 | Sres_J_mol_K | -0.517 | -0.9951541570678107 | 0.4781541570678107 | 0.007585 | materially_incorrect |
| PUB-06 | Sres_J_mol_K | -9.5284 | -15.55070162665868 | 6.022301626658681 | 0.052641999999999994 | materially_incorrect |
| PUB-07 | Sres_J_mol_K | -0.9745 | -1.834117328441878 | 0.8596173284418779 | 0.0098725 | materially_incorrect |
| PUB-08 | Sres_J_mol_K | -17.4778 | -23.404611875846605 | 5.926811875846607 | 0.092389 | materially_incorrect |
| PUB-09 | Sres_J_mol_K | -0.4103 | -0.566524936854779 | 0.156224936854779 | 0.0070515000000000005 | materially_incorrect |
| PUB-10 | Sres_J_mol_K | -1.8976 | -2.717575505307063 | 0.819975505307063 | 0.014488000000000001 | materially_incorrect |
| PUB-11 | Sres_J_mol_K | -1.7182 | -2.228598295301148 | 0.5103982953011479 | 0.013590999999999999 | materially_incorrect |
| PUB-12 | Sres_J_mol_K | -1.5698 | -1.8398847488057892 | 0.27008474880578914 | 0.012849 | materially_incorrect |
| PUB-13 | Sres_J_mol_K | -0.583 | -0.981480226385167 | 0.398480226385167 | 0.007915 | materially_incorrect |
| PUB-14 | Sres_J_mol_K | -4.1349 | -7.1293603993604595 | 2.9944603993604595 | 0.025674500000000003 | materially_incorrect |
| PUB-15 | Sres_J_mol_K | -2.6569 | -4.243042458628396 | 1.5861424586283959 | 0.0182845 | materially_incorrect |
| PUB-16 | Sres_J_mol_K | -1.7414 | -2.4758008571761656 | 0.7344008571761655 | 0.013707 | materially_incorrect |
| PUB-17 | Sres_J_mol_K | -1.2304 | -2.1751762370786913 | 0.9447762370786914 | 0.011151999999999999 | materially_incorrect |
| PUB-18 | Sres_J_mol_K | -10.6481 | -16.447166062452958 | 5.799066062452958 | 0.058240499999999994 | materially_incorrect |
| PUB-19 | Sres_J_mol_K | -6.7525 | -10.696120044126404 | 3.943620044126404 | 0.0387625 | materially_incorrect |
| PUB-20 | Sres_J_mol_K | -4.4211 | -6.8945638034761965 | 2.4734638034761964 | 0.0271055 | materially_incorrect |


# Additional disclosed acceptance results

{
  "suite_pass": true,
  "identifiers_pass": true,
  "details": [
    {
      "case_id": "PUB-09",
      "property": "phi1",
      "expected": 0.9963840930005138,
      "observed": 0.9963840930137503,
      "allowed_error": 0.001006384093000514,
      "passed": true
    },
    {
      "case_id": "PUB-09",
      "property": "phi2",
      "expected": 0.965944913227789,
      "observed": 0.9659449132262331,
      "allowed_error": 0.000975944913227789,
      "passed": true
    },
    {
      "case_id": "PUB-10",
      "property": "phi1",
      "expected": 1.0085434844332986,
      "observed": 1.0085434844901002,
      "allowed_error": 0.0010185434844332986,
      "passed": true
    },
    {
      "case_id": "PUB-10",
      "property": "phi2",
      "expected": 0.8681690282688149,
      "observed": 0.8681690282399254,
      "allowed_error": 0.000878169028268815,
      "passed": true
    },
    {
      "case_id": "PUB-11",
      "property": "phi1",
      "expected": 0.9926169262072366,
      "observed": 0.9926169262023262,
      "allowed_error": 0.0010026169262072366,
      "passed": true
    },
    {
      "case_id": "PUB-11",
      "property": "phi2",
      "expected": 0.8763960087998569,
      "observed": 0.8763960088156285,
      "allowed_error": 0.0008863960087998569,
      "passed": true
    },
    {
      "case_id": "PUB-12",
      "property": "phi1",
      "expected": 0.9842800975189221,
      "observed": 0.9842800975275247,
      "allowed_error": 0.0009942800975189221,
      "passed": true
    },
    {
      "case_id": "PUB-12",
      "property": "phi2",
      "expected": 0.8886797414182882,
      "observed": 0.8886797414256318,
      "allowed_error": 0.0008986797414182883,
      "passed": true
    },
    {
      "case_id": "PUB-13",
      "property": "phi1",
      "expected": 1.0040696264200901,
      "observed": 1.0040696263903213,
      "allowed_error": 0.00101406962642009,
      "passed": true
    },
    {
      "case_id": "PUB-13",
      "property": "phi2",
      "expected": 0.9067117156274447,
      "observed": 0.9067117156283133,
      "allowed_error": 0.0009167117156274447,
      "passed": true
    },
    {
      "case_id": "PUB-14",
      "property": "phi1",
      "expected": 1.137034581456116,
      "observed": 1.1370345814179,
      "allowed_error": 0.001147034581456116,
      "passed": true
    },
    {
      "case_id": "PUB-14",
      "property": "phi2",
      "expected": 0.635322195788908,
      "observed": 0.635322195810617,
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
CV-NM-110-20,N2_CH4_110K,0.2,P_Pa,472579.46698263625,472579.4667780944,3362.897334913181,0.0002045418368652463,True,True
CV-NM-110-20,N2_CH4_110K,0.2,y1,0.8243041722003566,0.8243041719154887,0.001,2.8486790704107534e-10,True,True
CV-NM-110-20,N2_CH4_110K,0.2,y2,0.1756958277996433,0.17569582808451142,0.001,2.8486812908568027e-10,True,True
CV-NM-110-20,N2_CH4_110K,0.2,rho_liquid_mol_m3,26193.127074656597,26193.12707650675,131.065635373283,1.850152330007404e-06,True,True
CV-NM-110-20,N2_CH4_110K,0.2,rho_vapor_mol_m3,566.9511016425299,566.9511013840643,2.9347555082126497,2.584656613180414e-07,True,True
CV-NM-110-50,N2_CH4_110K,0.5,P_Pa,852398.2826599112,852398.2821586101,5261.991413299556,0.0005013011395931244,True,True
CV-NM-110-50,N2_CH4_110K,0.5,y1,0.9179732310657825,0.9179732311037367,0.001,3.7954195342138064e-11,True,True
CV-NM-110-50,N2_CH4_110K,0.5,y2,0.0820267689342174,0.08202676889626316,0.001,3.795423697550149e-11,True,True
CV-NM-110-50,N2_CH4_110K,0.5,rho_liquid_mol_m3,25429.619792173275,25429.619793903457,127.24809896086637,1.7301827028859407e-06,True,True
CV-NM-110-50,N2_CH4_110K,0.5,rho_vapor_mol_m3,1104.2535359385286,1104.2535351432546,5.621267679692642,7.952739906613715e-07,True,True
CV-NM-110-80,N2_CH4_110K,0.8,P_Pa,1181814.649573612,1181814.649598619,6909.07324786806,2.5006942451000214e-05,True,True
CV-NM-110-80,N2_CH4_110K,0.8,y1,0.9631577839247548,0.9631577839124666,0.001,1.2288170481156158e-11,True,True
CV-NM-110-80,N2_CH4_110K,0.8,y2,0.0368422160752453,0.036842216087533304,0.001,1.2288003947702464e-11,True,True
CV-NM-110-80,N2_CH4_110K,0.8,rho_liquid_mol_m3,23920.71290166181,23920.71290345033,119.70356450830904,1.7885213310364634e-06,True,True
CV-NM-110-80,N2_CH4_110K,0.8,rho_vapor_mol_m3,1657.1571345689167,1657.1571346416238,8.385785672844584,7.270705282280687e-08,True,True
CV-MP-230-20,CH4_propane_230K,0.2,P_Pa,1896717.7223157017,1896717.7218187614,10483.588611578509,0.0004969402216374874,True,True
CV-MP-230-20,CH4_propane_230K,0.2,y1,0.9344545956945454,0.9344545954810601,0.001,2.134852294943812e-10,True,True
CV-MP-230-20,CH4_propane_230K,0.2,y2,0.0655454043054544,0.06554540451893989,0.001,2.1348549317234955e-10,True,True
CV-MP-230-20,CH4_propane_230K,0.2,rho_liquid_mol_m3,14056.40663214564,14056.406633265391,70.3820331607282,1.1197516869287938e-06,True,True
CV-MP-230-20,CH4_propane_230K,0.2,rho_vapor_mol_m3,1111.4098042329963,1111.4098040016631,5.6570490211649815,2.313331606274005e-07,True,True
CV-MP-230-50,CH4_propane_230K,0.5,P_Pa,4772200.340716228,4772200.366402966,24861.00170358114,0.025686738081276417,True,True
CV-MP-230-50,CH4_propane_230K,0.5,y1,0.9575369907804114,0.9575369900898781,0.001,6.905332972095835e-10,True,True
CV-MP-230-50,CH4_propane_230K,0.5,y2,0.0424630092195885,0.042463009910121946,0.001,6.905334429263554e-10,True,True
CV-MP-230-50,CH4_propane_230K,0.5,rho_liquid_mol_m3,15309.891320543467,15309.891323803935,76.64945660271734,3.2604675652692094e-06,True,True
CV-MP-230-50,CH4_propane_230K,0.5,rho_vapor_mol_m3,3442.9827935899625,3442.982824531507,17.314913967949813,3.094154453719966e-05,True,True
CV-MP-230-65,CH4_propane_230K,0.65,P_Pa,6287002.442730186,6287002.440668486,32435.012213650927,0.002061699517071247,True,True
CV-MP-230-65,CH4_propane_230K,0.65,y1,0.9527438055981285,0.9527438044326547,0.001,1.1654738285571398e-09,True,True
CV-MP-230-65,CH4_propane_230K,0.65,y2,0.0472561944018713,0.04725619556734525,0.001,1.1654739465183361e-09,True,True
CV-MP-230-65,CH4_propane_230K,0.65,rho_liquid_mol_m3,15545.320036513773,15545.320037338008,77.82660018256885,8.242350304499269e-07,True,True
CV-MP-230-65,CH4_propane_230K,0.65,rho_vapor_mol_m3,5413.734386659328,5413.734405362131,27.168671933296643,1.8702802663028706e-05,True,True
CV-PH-320-20,propane_hexane_320K,0.2,P_Pa,303604.0263022044,303604.02842619544,2518.020131511022,0.0021239910274744034,True,True
CV-PH-320-20,propane_hexane_320K,0.2,y1,0.8587860522549415,0.8587860527105621,0.001,4.556205412953318e-10,True,True
CV-PH-320-20,propane_hexane_320K,0.2,y2,0.1412139477450584,0.14121394728943795,0.001,4.5562045802860496e-10,True,True
CV-PH-320-20,propane_hexane_320K,0.2,rho_liquid_mol_m3,7852.118129114919,7852.118129846802,39.3605906455746,7.318831194425002e-07,True,True
CV-PH-320-20,propane_hexane_320K,0.2,rho_vapor_mol_m3,120.03412025846812,120.03412113595034,0.7001706012923405,8.774822219947964e-07,True,True
CV-PH-320-50,propane_hexane_320K,0.5,P_Pa,730617.8159013254,730617.820866498,4653.089079506627,0.004965172614902258,True,True
CV-PH-320-50,propane_hexane_320K,0.5,y1,0.956006051786532,0.9560060516156563,0.001,1.7087564696538493e-10,True,True
CV-PH-320-50,propane_hexane_320K,0.5,y2,0.0439939482134677,0.04399394838434365,0.001,1.708759522767167e-10,True,True
CV-PH-320-50,propane_hexane_320K,0.5,rho_liquid_mol_m3,8788.39269658902,8788.39269750067,44.04196348294511,9.116502042161301e-07,True,True
CV-PH-320-50,propane_hexane_320K,0.5,rho_vapor_mol_m3,307.0783460380258,307.0783484040371,1.6353917301901293,2.3660113015466777e-06,True,True
CV-PH-320-80,propane_hexane_320K,0.8,P_Pa,1219911.885996888,1219911.8870395736,7099.55942998444,0.001042685704305768,True,True
CV-PH-320-80,propane_hexane_320K,0.8,y1,0.9865035641696666,0.9865035641717107,0.001,2.0441426329398382e-12,True,True
CV-PH-320-80,propane_hexane_320K,0.8,y2,0.0134964358303333,0.013496435828289322,0.001,2.0439778342096204e-12,True,True
CV-PH-320-80,propane_hexane_320K,0.8,rho_liquid_mol_m3,9816.185787641556,9816.185788560002,49.180928938207785,9.184459486277774e-07,True,True
CV-PH-320-80,propane_hexane_320K,0.8,rho_vapor_mol_m3,557.6382807353906,557.6382813384909,2.888191403676953,6.031002612871816e-07,True,True
