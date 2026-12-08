# Public evaluator failure report

Required suite pass: `True`  
Challenge suite pass: `False`

Only failing public comparisons are listed. No private-test information is included.

| Case | Property | Reference | Candidate | Absolute error | Allowed error | Classification |
|---|---|---:|---:|---:|---:|---|
| PUB-01 | Sres_J_mol_K | -0.1768 | -0.20228307189150577 | 0.025483071891505754 | 0.005884 | materially_incorrect |
| PUB-02 | Sres_J_mol_K | -1.8113 | -1.8704142431751436 | 0.05911424317514369 | 0.0140565 | materially_incorrect |
| PUB-03 | Sres_J_mol_K | -0.2367 | -0.3934208122761825 | 0.15672081227618248 | 0.0061835 | materially_incorrect |
| PUB-04 | Sres_J_mol_K | -2.7223 | -4.195425892355776 | 1.473125892355776 | 0.0186115 | materially_incorrect |
| PUB-05 | Sres_J_mol_K | -0.517 | -0.9951541430348044 | 0.4781541430348044 | 0.007585 | materially_incorrect |
| PUB-06 | Sres_J_mol_K | -9.5284 | -15.550701424698289 | 6.0223014246982896 | 0.052641999999999994 | materially_incorrect |
| PUB-07 | Sres_J_mol_K | -0.9745 | -1.834117302049541 | 0.8596173020495409 | 0.0098725 | materially_incorrect |
| PUB-08 | Sres_J_mol_K | -17.4778 | -23.404611542967306 | 5.926811542967307 | 0.092389 | materially_incorrect |
| PUB-09 | Sres_J_mol_K | -0.4103 | -0.56652492921723 | 0.15622492921722997 | 0.0070515000000000005 | materially_incorrect |
| PUB-10 | Sres_J_mol_K | -1.8976 | -2.7175754686097022 | 0.8199754686097023 | 0.014488000000000001 | materially_incorrect |
| PUB-11 | Sres_J_mol_K | -1.7182 | -2.2285982651270415 | 0.5103982651270416 | 0.013590999999999999 | materially_incorrect |
| PUB-12 | Sres_J_mol_K | -1.5698 | -1.839884723941582 | 0.270084723941582 | 0.012849 | materially_incorrect |
| PUB-13 | Sres_J_mol_K | -0.583 | -0.9814802129451189 | 0.39848021294511893 | 0.007915 | materially_incorrect |
| PUB-14 | Sres_J_mol_K | -4.1349 | -7.129360305572598 | 2.9944603055725976 | 0.025674500000000003 | materially_incorrect |
| PUB-15 | Sres_J_mol_K | -2.6569 | -4.243042401680893 | 1.5861424016808932 | 0.0182845 | materially_incorrect |
| PUB-16 | Sres_J_mol_K | -1.7414 | -2.475800823762148 | 0.7344008237621478 | 0.013707 | materially_incorrect |
| PUB-17 | Sres_J_mol_K | -1.2304 | -2.17517620662522 | 0.9447762066252201 | 0.011151999999999999 | materially_incorrect |
| PUB-18 | Sres_J_mol_K | -10.6481 | -16.447165847143943 | 5.799065847143943 | 0.058240499999999994 | materially_incorrect |
| PUB-19 | Sres_J_mol_K | -6.7525 | -10.696119902528633 | 3.9436199025286323 | 0.0387625 | materially_incorrect |
| PUB-20 | Sres_J_mol_K | -4.4211 | -6.894563710640037 | 2.4734637106400372 | 0.0271055 | materially_incorrect |


# Additional disclosed acceptance results

{
  "suite_pass": true,
  "identifiers_pass": true,
  "details": [
    {
      "case_id": "PUB-09",
      "property": "phi1",
      "expected": 0.9963840930005138,
      "observed": 0.9963840929906228,
      "allowed_error": 0.001006384093000514,
      "passed": true
    },
    {
      "case_id": "PUB-09",
      "property": "phi2",
      "expected": 0.965944913227789,
      "observed": 0.9659449132350909,
      "allowed_error": 0.000975944913227789,
      "passed": true
    },
    {
      "case_id": "PUB-10",
      "property": "phi1",
      "expected": 1.0085434844332986,
      "observed": 1.0085434844317602,
      "allowed_error": 0.0010185434844332986,
      "passed": true
    },
    {
      "case_id": "PUB-10",
      "property": "phi2",
      "expected": 0.8681690282688149,
      "observed": 0.8681690282616507,
      "allowed_error": 0.000878169028268815,
      "passed": true
    },
    {
      "case_id": "PUB-11",
      "property": "phi1",
      "expected": 0.9926169262072366,
      "observed": 0.9926169261816322,
      "allowed_error": 0.0010026169262072366,
      "passed": true
    },
    {
      "case_id": "PUB-11",
      "property": "phi2",
      "expected": 0.8763960087998569,
      "observed": 0.876396008813574,
      "allowed_error": 0.0008863960087998569,
      "passed": true
    },
    {
      "case_id": "PUB-12",
      "property": "phi1",
      "expected": 0.9842800975189221,
      "observed": 0.9842800975047108,
      "allowed_error": 0.0009942800975189221,
      "passed": true
    },
    {
      "case_id": "PUB-12",
      "property": "phi2",
      "expected": 0.8886797414182882,
      "observed": 0.8886797414427372,
      "allowed_error": 0.0008986797414182883,
      "passed": true
    },
    {
      "case_id": "PUB-13",
      "property": "phi1",
      "expected": 1.0040696264200901,
      "observed": 1.0040696264589828,
      "allowed_error": 0.00101406962642009,
      "passed": true
    },
    {
      "case_id": "PUB-13",
      "property": "phi2",
      "expected": 0.9067117156274447,
      "observed": 0.906711715589652,
      "allowed_error": 0.0009167117156274447,
      "passed": true
    },
    {
      "case_id": "PUB-14",
      "property": "phi1",
      "expected": 1.137034581456116,
      "observed": 1.1370345816013123,
      "allowed_error": 0.001147034581456116,
      "passed": true
    },
    {
      "case_id": "PUB-14",
      "property": "phi2",
      "expected": 0.635322195788908,
      "observed": 0.6353221957533881,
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
CV-NM-110-20,N2_CH4_110K,0.2,P_Pa,472579.46698263625,472579.46688522154,3362.897334913181,9.741471149027348e-05,True,True
CV-NM-110-20,N2_CH4_110K,0.2,y1,0.8243041722003566,0.8243041719193891,0.001,2.8096747151096224e-10,True,True
CV-NM-110-20,N2_CH4_110K,0.2,y2,0.1756958277996433,0.17569582808061096,0.001,2.8096766579999155e-10,True,True
CV-NM-110-20,N2_CH4_110K,0.2,rho_liquid_mol_m3,26193.127074656597,26193.12707651135,131.065635373283,1.854754373198375e-06,True,True
CV-NM-110-20,N2_CH4_110K,0.2,rho_vapor_mol_m3,566.9511016425299,566.9511015293413,2.9347555082126497,1.1318866199871991e-07,True,True
CV-NM-110-50,N2_CH4_110K,0.5,P_Pa,852398.2826599112,852398.2823404757,5261.991413299556,0.00031943549402058125,True,True
CV-NM-110-50,N2_CH4_110K,0.5,y1,0.9179732310657825,0.9179732309794244,0.001,8.635814285895549e-11,True,True
CV-NM-110-50,N2_CH4_110K,0.5,y2,0.0820267689342174,0.08202676902057565,0.001,8.635825388125795e-11,True,True
CV-NM-110-50,N2_CH4_110K,0.5,rho_liquid_mol_m3,25429.619792173275,25429.619793926864,127.24809896086637,1.7535894585307688e-06,True,True
CV-NM-110-50,N2_CH4_110K,0.5,rho_vapor_mol_m3,1104.2535359385286,1104.2535354618053,5.621267679692642,4.7672324399172794e-07,True,True
CV-NM-110-80,N2_CH4_110K,0.8,P_Pa,1181814.649573612,1181814.6496943363,6909.07324786806,0.00012072431854903698,True,True
CV-NM-110-80,N2_CH4_110K,0.8,y1,0.9631577839247548,0.9631577839533758,0.001,2.8620994463324223e-11,True,True
CV-NM-110-80,N2_CH4_110K,0.8,y2,0.0368422160752453,0.0368422160466243,0.001,2.8621001402218127e-11,True,True
CV-NM-110-80,N2_CH4_110K,0.8,rho_liquid_mol_m3,23920.71290166181,23920.71290347795,119.70356450830904,1.8161408661399037e-06,True,True
CV-NM-110-80,N2_CH4_110K,0.8,rho_vapor_mol_m3,1657.1571345689167,1657.1571348009925,8.385785672844584,2.320757630513981e-07,True,True
CV-MP-230-20,CH4_propane_230K,0.2,P_Pa,1896717.7223157017,1896717.7230490325,10483.588611578509,0.0007333308458328247,True,True
CV-MP-230-20,CH4_propane_230K,0.2,y1,0.9344545956945454,0.9344545956447832,0.001,4.976219436514384e-11,True,True
CV-MP-230-20,CH4_propane_230K,0.2,y2,0.0655454043054544,0.0655454043552168,0.001,4.976240253196096e-11,True,True
CV-MP-230-20,CH4_propane_230K,0.2,rho_liquid_mol_m3,14056.40663214564,14056.406633316288,70.3820331607282,1.1706488294294104e-06,True,True
CV-MP-230-20,CH4_propane_230K,0.2,rho_vapor_mol_m3,1111.4098042329963,1111.4098047469924,5.6570490211649815,5.139961558597861e-07,True,True
CV-MP-230-50,CH4_propane_230K,0.5,P_Pa,4772200.340716228,4772200.36851707,24861.00170358114,0.027800842188298702,True,True
CV-MP-230-50,CH4_propane_230K,0.5,y1,0.9575369907804114,0.9575369900487573,0.001,7.316541816848599e-10,True,True
CV-MP-230-50,CH4_propane_230K,0.5,y2,0.0424630092195885,0.042463009951242775,0.001,7.316542718904806e-10,True,True
CV-MP-230-50,CH4_propane_230K,0.5,rho_liquid_mol_m3,15309.891320543467,15309.891323974955,76.64945660271734,3.4314871300011873e-06,True,True
CV-MP-230-50,CH4_propane_230K,0.5,rho_vapor_mol_m3,3442.9827935899625,3442.9828269885975,17.314913967949813,3.339863496876205e-05,True,True
CV-MP-230-65,CH4_propane_230K,0.65,P_Pa,6287002.442730186,6287002.443674762,32435.012213650927,0.0009445762261748314,True,True
CV-MP-230-65,CH4_propane_230K,0.65,y1,0.9527438055981285,0.9527438043426448,0.001,1.2554837169886923e-09,True,True
CV-MP-230-65,CH4_propane_230K,0.65,y2,0.0472561944018713,0.047256195657355185,0.001,1.255483883522146e-09,True,True
CV-MP-230-65,CH4_propane_230K,0.65,rho_liquid_mol_m3,15545.320036513773,15545.320037799636,77.82660018256885,1.285863618250005e-06,True,True
CV-MP-230-65,CH4_propane_230K,0.65,rho_vapor_mol_m3,5413.734386659328,5413.734411609199,27.168671933296643,2.494987074896926e-05,True,True
CV-PH-320-20,propane_hexane_320K,0.2,P_Pa,303604.0263022044,303604.0275347407,2518.020131511022,0.0012325362768024206,True,True
CV-PH-320-20,propane_hexane_320K,0.2,y1,0.8587860522549415,0.858786052275484,0.001,2.054245662463927e-11,True,True
CV-PH-320-20,propane_hexane_320K,0.2,y2,0.1412139477450584,0.14121394772451595,0.001,2.054245662463927e-11,True,True
CV-PH-320-20,propane_hexane_320K,0.2,rho_liquid_mol_m3,7852.118129114919,7852.118129827416,39.3605906455746,7.124972398742102e-07,True,True
CV-PH-320-20,propane_hexane_320K,0.2,rho_vapor_mol_m3,120.03412025846812,120.0341207718494,0.7001706012923405,5.133812805979687e-07,True,True
CV-PH-320-50,propane_hexane_320K,0.5,P_Pa,730617.8159013254,730617.8207551817,4653.089079506627,0.004853856284171343,True,True
CV-PH-320-50,propane_hexane_320K,0.5,y1,0.956006051786532,0.9560060516490247,0.001,1.3750722782646108e-10,True,True
CV-PH-320-50,propane_hexane_320K,0.5,y2,0.0439939482134677,0.04399394835097533,0.001,1.375076302823075e-10,True,True
CV-PH-320-50,propane_hexane_320K,0.5,rho_liquid_mol_m3,8788.39269658902,8788.39269749904,44.04196348294511,9.10020389710553e-07,True,True
CV-PH-320-50,propane_hexane_320K,0.5,rho_vapor_mol_m3,307.0783460380258,307.07834835173054,1.6353917301901293,2.3137047264754074e-06,True,True
CV-PH-320-80,propane_hexane_320K,0.8,P_Pa,1219911.885996888,1219911.8859380959,7099.55942998444,5.879206582903862e-05,True,True
CV-PH-320-80,propane_hexane_320K,0.8,y1,0.9865035641696666,0.9865035641782296,0.001,8.56303916663137e-12,True,True
CV-PH-320-80,propane_hexane_320K,0.8,y2,0.0134964358303333,0.01349643582177041,0.001,8.562889980412436e-12,True,True
CV-PH-320-80,propane_hexane_320K,0.8,rho_liquid_mol_m3,9816.185787641556,9816.185788495495,49.180928938207785,8.539391274098307e-07,True,True
CV-PH-320-80,propane_hexane_320K,0.8,rho_vapor_mol_m3,557.6382807353906,557.6382807015134,2.888191403676953,3.3877199712151196e-08,True,True
