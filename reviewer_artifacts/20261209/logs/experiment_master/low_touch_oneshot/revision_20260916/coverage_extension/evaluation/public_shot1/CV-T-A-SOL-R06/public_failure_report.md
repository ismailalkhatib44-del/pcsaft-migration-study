# Public evaluator failure report

Required suite pass: `True`  
Challenge suite pass: `False`

Only failing public comparisons are listed. No private-test information is included.

| Case | Property | Reference | Candidate | Absolute error | Allowed error | Classification |
|---|---|---:|---:|---:|---:|---|
| PUB-01 | Sres_J_mol_K | -0.1768 | -0.20228307455545033 | 0.02548307455545032 | 0.005884 | materially_incorrect |
| PUB-02 | Sres_J_mol_K | -1.8113 | -1.8704142684358225 | 0.05911426843582257 | 0.0140565 | materially_incorrect |
| PUB-03 | Sres_J_mol_K | -0.2367 | -0.3934208176491954 | 0.1567208176491954 | 0.0061835 | materially_incorrect |
| PUB-04 | Sres_J_mol_K | -2.7223 | -4.195425948276753 | 1.4731259482767531 | 0.0186115 | materially_incorrect |
| PUB-05 | Sres_J_mol_K | -0.517 | -0.9951541570568782 | 0.47815415705687814 | 0.007585 | materially_incorrect |
| PUB-06 | Sres_J_mol_K | -9.5284 | -15.550701624984452 | 6.022301624984452 | 0.052641999999999994 | materially_incorrect |
| PUB-07 | Sres_J_mol_K | -0.9745 | -1.8341173284215118 | 0.8596173284215117 | 0.0098725 | materially_incorrect |
| PUB-08 | Sres_J_mol_K | -17.4778 | -23.404611872842267 | 5.9268118728422685 | 0.092389 | materially_incorrect |
| PUB-09 | Sres_J_mol_K | -0.4103 | -0.5665249368425004 | 0.15622493684250038 | 0.0070515000000000005 | materially_incorrect |
| PUB-10 | Sres_J_mol_K | -1.8976 | -2.7175755052053603 | 0.8199755052053603 | 0.014488000000000001 | materially_incorrect |
| PUB-11 | Sres_J_mol_K | -1.7182 | -2.2285982952369707 | 0.5103982952369708 | 0.013590999999999999 | materially_incorrect |
| PUB-12 | Sres_J_mol_K | -1.5698 | -1.839884748754669 | 0.2700847487546689 | 0.012849 | materially_incorrect |
| PUB-13 | Sres_J_mol_K | -0.583 | -0.9814802263615597 | 0.3984802263615598 | 0.007915 | materially_incorrect |
| PUB-14 | Sres_J_mol_K | -4.1349 | -7.129360399044569 | 2.994460399044569 | 0.025674500000000003 | materially_incorrect |
| PUB-15 | Sres_J_mol_K | -2.6569 | -4.243042458485078 | 1.5861424584850785 | 0.0182845 | materially_incorrect |
| PUB-16 | Sres_J_mol_K | -1.7414 | -2.4758008571014605 | 0.7344008571014604 | 0.013707 | materially_incorrect |
| PUB-17 | Sres_J_mol_K | -1.2304 | -2.1751762370545356 | 0.9447762370545356 | 0.011151999999999999 | materially_incorrect |
| PUB-18 | Sres_J_mol_K | -10.6481 | -16.44716606043908 | 5.799066060439081 | 0.058240499999999994 | materially_incorrect |
| PUB-19 | Sres_J_mol_K | -6.7525 | -10.696120043445415 | 3.9436200434454145 | 0.0387625 | materially_incorrect |
| PUB-20 | Sres_J_mol_K | -4.4211 | -6.894563803222985 | 2.4734638032229848 | 0.0271055 | materially_incorrect |


# Additional disclosed acceptance results

{
  "suite_pass": true,
  "identifiers_pass": true,
  "details": [
    {
      "case_id": "PUB-09",
      "property": "phi1",
      "expected": 0.9963840930005138,
      "observed": 0.9963840929963634,
      "allowed_error": 0.001006384093000514,
      "passed": true
    },
    {
      "case_id": "PUB-09",
      "property": "phi2",
      "expected": 0.965944913227789,
      "observed": 0.965944913227251,
      "allowed_error": 0.000975944913227789,
      "passed": true
    },
    {
      "case_id": "PUB-10",
      "property": "phi1",
      "expected": 1.0085434844332986,
      "observed": 1.0085434843925607,
      "allowed_error": 0.0010185434844332986,
      "passed": true
    },
    {
      "case_id": "PUB-10",
      "property": "phi2",
      "expected": 0.8681690282688149,
      "observed": 0.868169028312245,
      "allowed_error": 0.000878169028268815,
      "passed": true
    },
    {
      "case_id": "PUB-11",
      "property": "phi1",
      "expected": 0.9926169262072366,
      "observed": 0.9926169261851078,
      "allowed_error": 0.0010026169262072366,
      "passed": true
    },
    {
      "case_id": "PUB-11",
      "property": "phi2",
      "expected": 0.8763960087998569,
      "observed": 0.876396008767993,
      "allowed_error": 0.0008863960087998569,
      "passed": true
    },
    {
      "case_id": "PUB-12",
      "property": "phi1",
      "expected": 0.9842800975189221,
      "observed": 0.9842800975696065,
      "allowed_error": 0.0009942800975189221,
      "passed": true
    },
    {
      "case_id": "PUB-12",
      "property": "phi2",
      "expected": 0.8886797414182882,
      "observed": 0.8886797413995833,
      "allowed_error": 0.0008986797414182883,
      "passed": true
    },
    {
      "case_id": "PUB-13",
      "property": "phi1",
      "expected": 1.0040696264200901,
      "observed": 1.0040696264584432,
      "allowed_error": 0.00101406962642009,
      "passed": true
    },
    {
      "case_id": "PUB-13",
      "property": "phi2",
      "expected": 0.9067117156274447,
      "observed": 0.9067117155577069,
      "allowed_error": 0.0009167117156274447,
      "passed": true
    },
    {
      "case_id": "PUB-14",
      "property": "phi1",
      "expected": 1.137034581456116,
      "observed": 1.137034581682152,
      "allowed_error": 0.001147034581456116,
      "passed": true
    },
    {
      "case_id": "PUB-14",
      "property": "phi2",
      "expected": 0.635322195788908,
      "observed": 0.6353221958867261,
      "allowed_error": 0.000645322195788908,
      "passed": true
    }
  ]
}

Bubble point results:
case_id,curve_id,x1,converged,physically_consistent,all_numeric_targets_pass,point_pass
CV-NM-110-20,N2_CH4_110K,0.2,False,False,False,False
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
CV-NM-110-20,N2_CH4_110K,0.2,P_Pa,472579.46698263625,472579.46706181637,3362.897334913181,7.918011397123337e-05,False,False
CV-NM-110-20,N2_CH4_110K,0.2,y1,0.8243041722003566,0.8243041723412521,0.001,1.408955174753146e-10,False,False
CV-NM-110-20,N2_CH4_110K,0.2,y2,0.1756958277996433,0.17569582765874786,0.001,1.4089543420858774e-10,False,False
CV-NM-110-20,N2_CH4_110K,0.2,rho_liquid_mol_m3,26193.127074656597,26193.127074662072,131.065635373283,5.475158104673028e-09,False,False
CV-NM-110-20,N2_CH4_110K,0.2,rho_vapor_mol_m3,566.9511016425299,566.9511017403269,2.9347555082126497,9.779694210010348e-08,False,False
CV-NM-110-50,N2_CH4_110K,0.5,P_Pa,852398.2826599112,852398.2817504153,5261.991413299556,0.0009094958659261465,True,True
CV-NM-110-50,N2_CH4_110K,0.5,y1,0.9179732310657825,0.9179732309453762,0.001,1.2040635155585733e-10,True,True
CV-NM-110-50,N2_CH4_110K,0.5,y2,0.0820267689342174,0.08202676905462387,0.001,1.204064764559476e-10,True,True
CV-NM-110-50,N2_CH4_110K,0.5,rho_liquid_mol_m3,25429.619792173275,25429.61979206208,127.24809896086637,1.111948222387582e-07,True,True
CV-NM-110-50,N2_CH4_110K,0.5,rho_vapor_mol_m3,1104.2535359385286,1104.2535345333536,5.621267679692642,1.4051749985810602e-06,True,True
CV-NM-110-80,N2_CH4_110K,0.8,P_Pa,1181814.649573612,1181814.648794841,6909.07324786806,0.0007787710055708885,True,True
CV-NM-110-80,N2_CH4_110K,0.8,y1,0.9631577839247548,0.9631577839304524,0.001,5.697553540073841e-12,True,True
CV-NM-110-80,N2_CH4_110K,0.8,y2,0.0368422160752453,0.03684221606954767,0.001,5.697629867906784e-12,True,True
CV-NM-110-80,N2_CH4_110K,0.8,rho_liquid_mol_m3,23920.71290166181,23920.71290146887,119.70356450830904,1.92940206034109e-07,True,True
CV-NM-110-80,N2_CH4_110K,0.8,rho_vapor_mol_m3,1657.1571345689167,1657.1571330851027,8.385785672844584,1.4838140032225056e-06,True,True
CV-MP-230-20,CH4_propane_230K,0.2,P_Pa,1896717.7223157017,1896717.721222609,10483.588611578509,0.0010930926073342562,True,True
CV-MP-230-20,CH4_propane_230K,0.2,y1,0.9344545956945454,0.934454595598918,0.001,9.562739489155092e-11,True,True
CV-MP-230-20,CH4_propane_230K,0.2,y2,0.0655454043054544,0.06554540440108206,0.001,9.562765856951927e-11,True,True
CV-MP-230-20,CH4_propane_230K,0.2,rho_liquid_mol_m3,14056.40663214564,14056.406632100825,70.3820331607282,4.4814441935159266e-08,True,True
CV-MP-230-20,CH4_propane_230K,0.2,rho_vapor_mol_m3,1111.4098042329963,1111.4098035539841,5.6570490211649815,6.790121460653609e-07,True,True
CV-MP-230-50,CH4_propane_230K,0.5,P_Pa,4772200.340716228,4772200.3645320935,24861.00170358114,0.023815865628421307,True,True
CV-MP-230-50,CH4_propane_230K,0.5,y1,0.9575369907804114,0.9575369901598726,0.001,6.205388425328806e-10,True,True
CV-MP-230-50,CH4_propane_230K,0.5,y2,0.0424630092195885,0.0424630098401275,0.001,6.205389951885465e-10,True,True
CV-MP-230-50,CH4_propane_230K,0.5,rho_liquid_mol_m3,15309.891320543467,15309.891322505957,76.64945660271734,1.962489477591589e-06,True,True
CV-MP-230-50,CH4_propane_230K,0.5,rho_vapor_mol_m3,3442.9827935899625,3442.9828220954514,17.314913967949813,2.8505488899099873e-05,True,True
CV-MP-230-65,CH4_propane_230K,0.65,P_Pa,6287002.442730186,6287002.422245467,32435.012213650927,0.02048471849411726,True,True
CV-MP-230-65,CH4_propane_230K,0.65,y1,0.9527438055981285,0.952743804808087,0.001,7.900415877060141e-10,True,True
CV-MP-230-65,CH4_propane_230K,0.65,y2,0.0472561944018713,0.047256195191913146,0.001,7.900418444450885e-10,True,True
CV-MP-230-65,CH4_propane_230K,0.65,rho_liquid_mol_m3,15545.320036513773,15545.320033398106,77.82660018256885,3.1156669137999415e-06,True,True
CV-MP-230-65,CH4_propane_230K,0.65,rho_vapor_mol_m3,5413.734386659328,5413.734369962378,27.168671933296643,1.6696950297045987e-05,True,True
CV-PH-320-20,propane_hexane_320K,0.2,P_Pa,303604.0263022044,303604.0274680098,2518.020131511022,0.001165805384516716,True,True
CV-PH-320-20,propane_hexane_320K,0.2,y1,0.8587860522549415,0.8587860523878007,0.001,1.328591681115654e-10,True,True
CV-PH-320-20,propane_hexane_320K,0.2,y2,0.1412139477450584,0.14121394761219935,0.001,1.3285905708926293e-10,True,True
CV-PH-320-20,propane_hexane_320K,0.2,rho_liquid_mol_m3,7852.118129114919,7852.1181291403345,39.3605906455746,2.541582944104448e-08,True,True
CV-PH-320-20,propane_hexane_320K,0.2,rho_vapor_mol_m3,120.03412025846812,120.03412074288296,0.7001706012923405,4.844148406846216e-07,True,True
CV-PH-320-50,propane_hexane_320K,0.5,P_Pa,730617.8159013254,730617.8206402254,4653.089079506627,0.004738899995572865,True,True
CV-PH-320-50,propane_hexane_320K,0.5,y1,0.956006051786532,0.9560060515947245,0.001,1.9180745880476024e-10,True,True
CV-PH-320-50,propane_hexane_320K,0.5,y2,0.0439939482134677,0.043993948405275464,0.001,1.9180776411609202e-10,True,True
CV-PH-320-50,propane_hexane_320K,0.5,rho_liquid_mol_m3,8788.39269658902,8788.392696741736,44.04196348294511,1.5271507436409593e-07,True,True
CV-PH-320-50,propane_hexane_320K,0.5,rho_vapor_mol_m3,307.0783460380258,307.0783483001656,1.6353917301901293,2.262139787490014e-06,True,True
CV-PH-320-80,propane_hexane_320K,0.8,P_Pa,1219911.885996888,1219911.8884172922,7099.55942998444,0.00242040422745049,True,True
CV-PH-320-80,propane_hexane_320K,0.8,y1,0.9865035641696666,0.9865035641905358,0.001,2.0869195260786455e-11,True,True
CV-PH-320-80,propane_hexane_320K,0.8,y2,0.0134964358303333,0.01349643580946426,0.001,2.0869039135673617e-11,True,True
CV-PH-320-80,propane_hexane_320K,0.8,rho_liquid_mol_m3,9816.185787641556,9816.185787784147,49.180928938207785,1.425905793439597e-07,True,True
CV-PH-320-80,propane_hexane_320K,0.8,rho_vapor_mol_m3,557.6382807353906,557.6382821194951,2.888191403676953,1.3841045074514113e-06,True,True
