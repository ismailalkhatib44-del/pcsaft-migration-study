# Public evaluator failure report

Required suite pass: `True`  
Challenge suite pass: `False`

Only failing public comparisons are listed. No private-test information is included.

| Case | Property | Reference | Candidate | Absolute error | Allowed error | Classification |
|---|---|---:|---:|---:|---:|---|
| PUB-01 | Sres_J_mol_K | -0.1768 | -0.20228307455540895 | 0.025483074555408936 | 0.005884 | materially_incorrect |
| PUB-02 | Sres_J_mol_K | -1.8113 | -1.8704142684379736 | 0.05911426843797374 | 0.0140565 | materially_incorrect |
| PUB-03 | Sres_J_mol_K | -0.2367 | -0.3934208176496799 | 0.1567208176496799 | 0.0061835 | materially_incorrect |
| PUB-04 | Sres_J_mol_K | -2.7223 | -4.195425948285849 | 1.473125948285849 | 0.0186115 | materially_incorrect |
| PUB-05 | Sres_J_mol_K | -0.517 | -0.9951541570655718 | 0.47815415706557174 | 0.007585 | materially_incorrect |
| PUB-06 | Sres_J_mol_K | -9.5284 | -15.550701624985223 | 6.022301624985223 | 0.052641999999999994 | materially_incorrect |
| PUB-07 | Sres_J_mol_K | -0.9745 | -1.8341173284233356 | 0.8596173284233356 | 0.0098725 | materially_incorrect |
| PUB-08 | Sres_J_mol_K | -17.4778 | -23.404611872936474 | 5.926811872936476 | 0.092389 | materially_incorrect |
| PUB-09 | Sres_J_mol_K | -0.4103 | -0.5665249368422107 | 0.15622493684221073 | 0.0070515000000000005 | materially_incorrect |
| PUB-10 | Sres_J_mol_K | -1.8976 | -2.717575505206783 | 0.8199755052067832 | 0.014488000000000001 | materially_incorrect |
| PUB-11 | Sres_J_mol_K | -1.7182 | -2.2285982952311936 | 0.5103982952311936 | 0.013590999999999999 | materially_incorrect |
| PUB-12 | Sres_J_mol_K | -1.5698 | -1.8398847487521792 | 0.27008474875217914 | 0.012849 | materially_incorrect |
| PUB-13 | Sres_J_mol_K | -0.583 | -0.9814802263699596 | 0.3984802263699596 | 0.007915 | materially_incorrect |
| PUB-14 | Sres_J_mol_K | -4.1349 | -7.1293603990605305 | 2.9944603990605305 | 0.025674500000000003 | materially_incorrect |
| PUB-15 | Sres_J_mol_K | -2.6569 | -4.243042458487794 | 1.5861424584877946 | 0.0182845 | materially_incorrect |
| PUB-16 | Sres_J_mol_K | -1.7414 | -2.475800857107658 | 0.7344008571076581 | 0.013707 | materially_incorrect |
| PUB-17 | Sres_J_mol_K | -1.2304 | -2.1751762370456404 | 0.9447762370456405 | 0.011151999999999999 | materially_incorrect |
| PUB-18 | Sres_J_mol_K | -10.6481 | -16.44716606049696 | 5.799066060496962 | 0.058240499999999994 | materially_incorrect |
| PUB-19 | Sres_J_mol_K | -6.7525 | -10.696120043466957 | 3.9436200434669564 | 0.0387625 | materially_incorrect |
| PUB-20 | Sres_J_mol_K | -4.4211 | -6.894563803241728 | 2.473463803241728 | 0.0271055 | materially_incorrect |


# Additional disclosed acceptance results

{
  "suite_pass": true,
  "identifiers_pass": true,
  "details": [
    {
      "case_id": "PUB-09",
      "property": "phi1",
      "expected": 0.9963840930005138,
      "observed": 0.9963840929946334,
      "allowed_error": 0.001006384093000514,
      "passed": true
    },
    {
      "case_id": "PUB-09",
      "property": "phi2",
      "expected": 0.965944913227789,
      "observed": 0.965944913205466,
      "allowed_error": 0.000975944913227789,
      "passed": true
    },
    {
      "case_id": "PUB-10",
      "property": "phi1",
      "expected": 1.0085434844332986,
      "observed": 1.0085434844905272,
      "allowed_error": 0.0010185434844332986,
      "passed": true
    },
    {
      "case_id": "PUB-10",
      "property": "phi2",
      "expected": 0.8681690282688149,
      "observed": 0.8681690283122381,
      "allowed_error": 0.000878169028268815,
      "passed": true
    },
    {
      "case_id": "PUB-11",
      "property": "phi1",
      "expected": 0.9926169262072366,
      "observed": 0.9926169262815379,
      "allowed_error": 0.0010026169262072366,
      "passed": true
    },
    {
      "case_id": "PUB-11",
      "property": "phi2",
      "expected": 0.8763960087998569,
      "observed": 0.8763960087254269,
      "allowed_error": 0.0008863960087998569,
      "passed": true
    },
    {
      "case_id": "PUB-12",
      "property": "phi1",
      "expected": 0.9842800975189221,
      "observed": 0.9842800976071696,
      "allowed_error": 0.0009942800975189221,
      "passed": true
    },
    {
      "case_id": "PUB-12",
      "property": "phi2",
      "expected": 0.8886797414182882,
      "observed": 0.8886797414365811,
      "allowed_error": 0.0008986797414182883,
      "passed": true
    },
    {
      "case_id": "PUB-13",
      "property": "phi1",
      "expected": 1.0040696264200901,
      "observed": 1.0040696264375364,
      "allowed_error": 0.00101406962642009,
      "passed": true
    },
    {
      "case_id": "PUB-13",
      "property": "phi2",
      "expected": 0.9067117156274447,
      "observed": 0.9067117155482647,
      "allowed_error": 0.0009167117156274447,
      "passed": true
    },
    {
      "case_id": "PUB-14",
      "property": "phi1",
      "expected": 1.137034581456116,
      "observed": 1.137034581555945,
      "allowed_error": 0.001147034581456116,
      "passed": true
    },
    {
      "case_id": "PUB-14",
      "property": "phi2",
      "expected": 0.635322195788908,
      "observed": 0.6353221958867425,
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
CV-NM-110-20,N2_CH4_110K,0.2,P_Pa,472579.46698263625,472579.4684150247,3362.897334913181,0.0014323884388431907,True,True
CV-NM-110-20,N2_CH4_110K,0.2,y1,0.8243041722003566,0.8243041726958524,0.001,4.954958665592812e-10,True,True
CV-NM-110-20,N2_CH4_110K,0.2,y2,0.1756958277996433,0.17569582730414754,0.001,4.954957555369788e-10,True,True
CV-NM-110-20,N2_CH4_110K,0.2,rho_liquid_mol_m3,26193.127074656597,26193.127074762713,131.065635373283,1.0611620382405818e-07,True,True
CV-NM-110-20,N2_CH4_110K,0.2,rho_vapor_mol_m3,566.9511016425299,566.9511035155409,2.9347555082126497,1.8730110014075763e-06,True,True
CV-NM-110-50,N2_CH4_110K,0.5,P_Pa,852398.2826599112,852398.2822799607,5261.991413299556,0.0003799505066126585,True,True
CV-NM-110-50,N2_CH4_110K,0.5,y1,0.9179732310657825,0.9179732310227042,0.001,4.307831868999301e-11,True,True
CV-NM-110-50,N2_CH4_110K,0.5,y2,0.0820267689342174,0.08202676897729572,0.001,4.307831868999301e-11,True,True
CV-NM-110-50,N2_CH4_110K,0.5,rho_liquid_mol_m3,25429.619792173275,25429.619792126647,127.24809896086637,4.6627974370494485e-08,True,True
CV-NM-110-50,N2_CH4_110K,0.5,rho_vapor_mol_m3,1104.2535359385286,1104.25353534998,5.621267679692642,5.885485734324902e-07,True,True
CV-NM-110-80,N2_CH4_110K,0.8,P_Pa,1181814.649573612,1181814.6495087037,6909.07324786806,6.490829400718212e-05,True,True
CV-NM-110-80,N2_CH4_110K,0.8,y1,0.9631577839247548,0.9631577838664337,0.001,5.83211257065841e-11,True,True
CV-NM-110-80,N2_CH4_110K,0.8,y2,0.0368422160752453,0.03684221613356636,0.001,5.832106325653896e-11,True,True
CV-NM-110-80,N2_CH4_110K,0.8,rho_liquid_mol_m3,23920.71290166181,23920.712901645507,119.70356450830904,1.6301783034577966e-08,True,True
CV-NM-110-80,N2_CH4_110K,0.8,rho_vapor_mol_m3,1657.1571345689167,1657.157134480548,8.385785672844584,8.836877896101214e-08,True,True
CV-MP-230-20,CH4_propane_230K,0.2,P_Pa,1896717.7223157017,1896717.7215547212,10483.588611578509,0.0007609804160892963,True,True
CV-MP-230-20,CH4_propane_230K,0.2,y1,0.9344545956945454,0.934454595613793,0.001,8.075240476301815e-11,True,True
CV-MP-230-20,CH4_propane_230K,0.2,y2,0.0655454043054544,0.06554540438620698,0.001,8.075258517425965e-11,True,True
CV-MP-230-20,CH4_propane_230K,0.2,rho_liquid_mol_m3,14056.40663214564,14056.406632114162,70.3820331607282,3.1477611628361046e-08,True,True
CV-MP-230-20,CH4_propane_230K,0.2,rho_vapor_mol_m3,1111.4098042329963,1111.409803767686,5.6570490211649815,4.653102223528549e-07,True,True
CV-MP-230-50,CH4_propane_230K,0.5,P_Pa,4772200.340716228,4772200.375133466,24861.00170358114,0.03441723808646202,True,True
CV-MP-230-50,CH4_propane_230K,0.5,y1,0.9575369907804114,0.9575369900267048,0.001,7.537066526452918e-10,True,True
CV-MP-230-50,CH4_propane_230K,0.5,y2,0.0424630092195885,0.04246300997329511,0.001,7.537066040730345e-10,True,True
CV-MP-230-50,CH4_propane_230K,0.5,rho_liquid_mol_m3,15309.891320543467,15309.89132337839,76.64945660271734,2.8349222702672705e-06,True,True
CV-MP-230-50,CH4_propane_230K,0.5,rho_vapor_mol_m3,3442.9827935899625,3442.9828339970923,17.314913967949813,4.040712974529015e-05,True,True
CV-MP-230-65,CH4_propane_230K,0.65,P_Pa,6287002.442730186,6287002.434265019,32435.012213650927,0.008465166203677654,True,True
CV-MP-230-65,CH4_propane_230K,0.65,y1,0.9527438055981285,0.9527438045131716,0.001,1.0849569020976446e-09,True,True
CV-MP-230-65,CH4_propane_230K,0.65,y2,0.0472561944018713,0.047256195486828335,0.001,1.0849570339366288e-09,True,True
CV-MP-230-65,CH4_propane_230K,0.65,rho_liquid_mol_m3,15545.320036513773,15545.320035226217,77.82660018256885,1.2875552783953026e-06,True,True
CV-MP-230-65,CH4_propane_230K,0.65,rho_vapor_mol_m3,5413.734386659328,5413.734393858797,27.168671933296643,7.199469109764323e-06,True,True
CV-PH-320-20,propane_hexane_320K,0.2,P_Pa,303604.0263022044,303604.02734885743,2518.020131511022,0.0010466530220583081,True,True
CV-PH-320-20,propane_hexane_320K,0.2,y1,0.8587860522549415,0.8587860523608728,0.001,1.0593126376079454e-10,True,True
CV-PH-320-20,propane_hexane_320K,0.2,y2,0.1412139477450584,0.14121394763912726,0.001,1.0593115273849207e-10,True,True
CV-PH-320-20,propane_hexane_320K,0.2,rho_liquid_mol_m3,7852.118129114919,7852.118129137355,39.3605906455746,2.2436324798036367e-08,True,True
CV-PH-320-20,propane_hexane_320K,0.2,rho_vapor_mol_m3,120.03412025846812,120.03412069334364,0.7001706012923405,4.348755169303331e-07,True,True
CV-PH-320-50,propane_hexane_320K,0.5,P_Pa,730617.8159013254,730617.8223937592,4653.089079506627,0.006492433720268309,True,True
CV-PH-320-50,propane_hexane_320K,0.5,y1,0.956006051786532,0.9560060517003705,0.001,8.616152236129437e-11,True,True
CV-PH-320-50,propane_hexane_320K,0.5,y2,0.0439939482134677,0.043993948299629645,0.001,8.616194563382251e-11,True,True
CV-PH-320-50,propane_hexane_320K,0.5,rho_liquid_mol_m3,8788.39269658902,8788.392696799065,44.04196348294511,2.1004416339565068e-07,True,True
CV-PH-320-50,propane_hexane_320K,0.5,rho_vapor_mol_m3,307.0783460380258,307.0783491246543,1.6353917301901293,3.0866285101183166e-06,True,True
CV-PH-320-80,propane_hexane_320K,0.8,P_Pa,1219911.885996888,1219911.8852377713,7099.55942998444,0.0007591166067868471,True,True
CV-PH-320-80,propane_hexane_320K,0.8,y1,0.9865035641696666,0.9865035641861012,0.001,1.6434631433526192e-11,True,True
CV-PH-320-80,propane_hexane_320K,0.8,y2,0.0134964358303333,0.013496435813898812,0.001,1.6434487451477686e-11,True,True
CV-PH-320-80,propane_hexane_320K,0.8,rho_liquid_mol_m3,9816.185787641556,9816.185787597437,49.180928938207785,4.411958798300475e-08,True,True
CV-PH-320-80,propane_hexane_320K,0.8,rho_vapor_mol_m3,557.6382807353906,557.6382802964011,2.888191403676953,4.3898944568354636e-07,True,True
