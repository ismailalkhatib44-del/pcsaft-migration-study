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
      "observed": 0.9963840930020357,
      "allowed_error": 0.001006384093000514,
      "passed": true
    },
    {
      "case_id": "PUB-09",
      "property": "phi2",
      "expected": 0.965944913227789,
      "observed": 0.9659449132260474,
      "allowed_error": 0.000975944913227789,
      "passed": true
    },
    {
      "case_id": "PUB-10",
      "property": "phi1",
      "expected": 1.0085434844332986,
      "observed": 1.0085434844104704,
      "allowed_error": 0.0010185434844332986,
      "passed": true
    },
    {
      "case_id": "PUB-10",
      "property": "phi2",
      "expected": 0.8681690282688149,
      "observed": 0.8681690282674205,
      "allowed_error": 0.000878169028268815,
      "passed": true
    },
    {
      "case_id": "PUB-11",
      "property": "phi1",
      "expected": 0.9926169262072366,
      "observed": 0.9926169262066861,
      "allowed_error": 0.0010026169262072366,
      "passed": true
    },
    {
      "case_id": "PUB-11",
      "property": "phi2",
      "expected": 0.8763960087998569,
      "observed": 0.8763960087992071,
      "allowed_error": 0.0008863960087998569,
      "passed": true
    },
    {
      "case_id": "PUB-12",
      "property": "phi1",
      "expected": 0.9842800975189221,
      "observed": 0.9842800975299212,
      "allowed_error": 0.0009942800975189221,
      "passed": true
    },
    {
      "case_id": "PUB-12",
      "property": "phi2",
      "expected": 0.8886797414182882,
      "observed": 0.8886797413915014,
      "allowed_error": 0.0008986797414182883,
      "passed": true
    },
    {
      "case_id": "PUB-13",
      "property": "phi1",
      "expected": 1.0040696264200901,
      "observed": 1.004069626480759,
      "allowed_error": 0.00101406962642009,
      "passed": true
    },
    {
      "case_id": "PUB-13",
      "property": "phi2",
      "expected": 0.9067117156274447,
      "observed": 0.9067117155715672,
      "allowed_error": 0.0009167117156274447,
      "passed": true
    },
    {
      "case_id": "PUB-14",
      "property": "phi1",
      "expected": 1.137034581456116,
      "observed": 1.137034581722394,
      "allowed_error": 0.001147034581456116,
      "passed": true
    },
    {
      "case_id": "PUB-14",
      "property": "phi2",
      "expected": 0.635322195788908,
      "observed": 0.6353221957152403,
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
CV-NM-110-20,N2_CH4_110K,0.2,P_Pa,472579.46698263625,472579.46689369256,3362.897334913181,8.894369238987565e-05,True,True
CV-NM-110-20,N2_CH4_110K,0.2,y1,0.8243041722003566,0.8243041721633071,0.001,3.7049474599371024e-11,True,True
CV-NM-110-20,N2_CH4_110K,0.2,y2,0.1756958277996433,0.1756958278366929,0.001,3.70496133772491e-11,True,True
CV-NM-110-20,N2_CH4_110K,0.2,rho_liquid_mol_m3,26193.127074656597,26193.127074649976,131.065635373283,6.6211214289069176e-09,True,True
CV-NM-110-20,N2_CH4_110K,0.2,rho_vapor_mol_m3,566.9511016425299,566.9511015683963,2.9347555082126497,7.413359526253771e-08,True,True
CV-NM-110-50,N2_CH4_110K,0.5,P_Pa,852398.2826599112,852398.2815549929,5261.991413299556,0.0011049183085560799,True,True
CV-NM-110-50,N2_CH4_110K,0.5,y1,0.9179732310657825,0.9179732308502514,0.001,2.1553114848416044e-10,True,True
CV-NM-110-50,N2_CH4_110K,0.5,y2,0.0820267689342174,0.0820267691497486,0.001,2.1553120399531167e-10,True,True
CV-NM-110-50,N2_CH4_110K,0.5,rho_liquid_mol_m3,25429.619792173275,25429.619792030102,127.24809896086637,1.4317265595309436e-07,True,True
CV-NM-110-50,N2_CH4_110K,0.5,rho_vapor_mol_m3,1104.2535359385286,1104.2535343284997,5.621267679692642,1.6100289030873682e-06,True,True
CV-NM-110-80,N2_CH4_110K,0.8,P_Pa,1181814.649573612,1181814.6489952237,6909.07324786806,0.0005783883389085531,True,True
CV-NM-110-80,N2_CH4_110K,0.8,y1,0.9631577839247548,0.9631577838675327,0.001,5.7222115934507656e-11,True,True
CV-NM-110-80,N2_CH4_110K,0.8,y2,0.0368422160752453,0.0368422161324673,0.001,5.722199797331129e-11,True,True
CV-NM-110-80,N2_CH4_110K,0.8,rho_liquid_mol_m3,23920.71290166181,23920.712901508563,119.70356450830904,1.5324621926993132e-07,True,True
CV-NM-110-80,N2_CH4_110K,0.8,rho_vapor_mol_m3,1657.1571345689167,1657.1571333773195,8.385785672844584,1.1915972208953463e-06,True,True
CV-MP-230-20,CH4_propane_230K,0.2,P_Pa,1896717.7223157017,1896717.7254273244,10483.588611578509,0.0031116227619349957,True,True
CV-MP-230-20,CH4_propane_230K,0.2,y1,0.9344545956945454,0.9344545956339054,0.001,6.06399375158162e-11,True,True
CV-MP-230-20,CH4_propane_230K,0.2,y2,0.0655454043054544,0.06554540436609457,0.001,6.064017343820893e-11,True,True
CV-MP-230-20,CH4_propane_230K,0.2,rho_liquid_mol_m3,14056.40663214564,14056.406632272032,70.3820331607282,1.2639247870538384e-07,True,True
CV-MP-230-20,CH4_propane_230K,0.2,rho_vapor_mol_m3,1111.4098042329963,1111.409806299758,5.6570490211649815,2.0667616809078027e-06,True,True
CV-MP-230-50,CH4_propane_230K,0.5,P_Pa,4772200.340716228,4772200.374230405,24861.00170358114,0.033514177426695824,True,True
CV-MP-230-50,CH4_propane_230K,0.5,y1,0.9575369907804114,0.957536990049,0.001,7.314114869316768e-10,True,True
CV-MP-230-50,CH4_propane_230K,0.5,y2,0.0424630092195885,0.04246300995100005,0.001,7.314115493817219e-10,True,True
CV-MP-230-50,CH4_propane_230K,0.5,rho_liquid_mol_m3,15309.891320543467,15309.891323302862,76.64945660271734,2.7593941922532395e-06,True,True
CV-MP-230-50,CH4_propane_230K,0.5,rho_vapor_mol_m3,3442.9827935899625,3442.982833051279,17.314913967949813,3.946131664633867e-05,True,True
CV-MP-230-65,CH4_propane_230K,0.65,P_Pa,6287002.442730186,6287002.439266254,32435.012213650927,0.003463931381702423,True,True
CV-MP-230-65,CH4_propane_230K,0.65,y1,0.9527438055981285,0.9527438043974612,0.001,1.200667343326245e-09,True,True
CV-MP-230-65,CH4_propane_230K,0.65,y2,0.0472561944018713,0.0472561956025388,0.001,1.2006674959819108e-09,True,True
CV-MP-230-65,CH4_propane_230K,0.65,rho_liquid_mol_m3,15545.320036513773,15545.320036016406,77.82660018256885,4.973662726115435e-07,True,True
CV-MP-230-65,CH4_propane_230K,0.65,rho_vapor_mol_m3,5413.734386659328,5413.7344039207965,27.168671933296643,1.7261468201468233e-05,True,True
CV-PH-320-20,propane_hexane_320K,0.2,P_Pa,303604.0263022044,303604.0277041967,2518.020131511022,0.0014019922818988562,True,True
CV-PH-320-20,propane_hexane_320K,0.2,y1,0.8587860522549415,0.8587860519376401,0.001,3.1730140737096235e-10,True,True
CV-PH-320-20,propane_hexane_320K,0.2,y2,0.1412139477450584,0.14121394806235987,0.001,3.173014628821136e-10,True,True
CV-PH-320-20,propane_hexane_320K,0.2,rho_liquid_mol_m3,7852.118129114919,7852.118129146013,39.3605906455746,3.1094714358914644e-08,True,True
CV-PH-320-20,propane_hexane_320K,0.2,rho_vapor_mol_m3,120.03412025846812,120.03412085475586,0.7001706012923405,5.962877338561157e-07,True,True
CV-PH-320-50,propane_hexane_320K,0.5,P_Pa,730617.8159013254,730617.8204405899,4653.089079506627,0.004539264482446015,True,True
CV-PH-320-50,propane_hexane_320K,0.5,y1,0.956006051786532,0.9560060515874919,0.001,1.990401177209833e-10,True,True
CV-PH-320-50,propane_hexane_320K,0.5,y2,0.0439939482134677,0.043993948412508144,0.001,1.9904044384899677e-10,True,True
CV-PH-320-50,propane_hexane_320K,0.5,rho_liquid_mol_m3,8788.39269658902,8788.392696736248,44.04196348294511,1.4722718333359808e-07,True,True
CV-PH-320-50,propane_hexane_320K,0.5,rho_vapor_mol_m3,307.0783460380258,307.0783482296039,1.6353917301901293,2.191578062138433e-06,True,True
CV-PH-320-80,propane_hexane_320K,0.8,P_Pa,1219911.885996888,1219911.8860897887,7099.55942998444,9.29008238017559e-05,True,True
CV-PH-320-80,propane_hexane_320K,0.8,y1,0.9865035641696666,0.9865035641649813,0.001,4.685252186220623e-12,True,True
CV-PH-320-80,propane_hexane_320K,0.8,y2,0.0134964358303333,0.013496435835018694,0.001,4.685394433545653e-12,True,True
CV-PH-320-80,propane_hexane_320K,0.8,rho_liquid_mol_m3,9816.185787641556,9816.185787646202,49.180928938207785,4.6456989366561174e-09,True,True
CV-PH-320-80,propane_hexane_320K,0.8,rho_vapor_mol_m3,557.6382807353906,557.6382807308134,2.888191403676953,4.577145773509983e-09,True,True
