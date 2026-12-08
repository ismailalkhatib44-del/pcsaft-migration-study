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
      "observed": 0.9963840930005298,
      "allowed_error": 0.001006384093000514,
      "passed": true
    },
    {
      "case_id": "PUB-09",
      "property": "phi2",
      "expected": 0.965944913227789,
      "observed": 0.965944913227966,
      "allowed_error": 0.000975944913227789,
      "passed": true
    },
    {
      "case_id": "PUB-10",
      "property": "phi1",
      "expected": 1.0085434844332986,
      "observed": 1.008543484433364,
      "allowed_error": 0.0010185434844332986,
      "passed": true
    },
    {
      "case_id": "PUB-10",
      "property": "phi2",
      "expected": 0.8681690282688149,
      "observed": 0.8681690282684603,
      "allowed_error": 0.000878169028268815,
      "passed": true
    },
    {
      "case_id": "PUB-11",
      "property": "phi1",
      "expected": 0.9926169262072366,
      "observed": 0.9926169262072312,
      "allowed_error": 0.0010026169262072366,
      "passed": true
    },
    {
      "case_id": "PUB-11",
      "property": "phi2",
      "expected": 0.8763960087998569,
      "observed": 0.8763960088001531,
      "allowed_error": 0.0008863960087998569,
      "passed": true
    },
    {
      "case_id": "PUB-12",
      "property": "phi1",
      "expected": 0.9842800975189221,
      "observed": 0.9842800975188839,
      "allowed_error": 0.0009942800975189221,
      "passed": true
    },
    {
      "case_id": "PUB-12",
      "property": "phi2",
      "expected": 0.8886797414182882,
      "observed": 0.8886797414177954,
      "allowed_error": 0.0008986797414182883,
      "passed": true
    },
    {
      "case_id": "PUB-13",
      "property": "phi1",
      "expected": 1.0040696264200901,
      "observed": 1.0040696264200764,
      "allowed_error": 0.00101406962642009,
      "passed": true
    },
    {
      "case_id": "PUB-13",
      "property": "phi2",
      "expected": 0.9067117156274447,
      "observed": 0.9067117156276786,
      "allowed_error": 0.0009167117156274447,
      "passed": true
    },
    {
      "case_id": "PUB-14",
      "property": "phi1",
      "expected": 1.137034581456116,
      "observed": 1.1370345814548388,
      "allowed_error": 0.001147034581456116,
      "passed": true
    },
    {
      "case_id": "PUB-14",
      "property": "phi2",
      "expected": 0.635322195788908,
      "observed": 0.6353221957909045,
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
CV-NM-110-20,N2_CH4_110K,0.2,P_Pa,472579.46698263625,472579.46698315965,3362.897334913181,5.234032869338989e-07,True,True
CV-NM-110-20,N2_CH4_110K,0.2,y1,0.8243041722003566,0.8243041721872606,0.001,1.3095968753873422e-11,True,True
CV-NM-110-20,N2_CH4_110K,0.2,y2,0.1756958277996433,0.17569582781273935,0.001,1.3096052020600268e-11,True,True
CV-NM-110-20,N2_CH4_110K,0.2,rho_liquid_mol_m3,26193.127074656597,26193.12707465631,131.065635373283,2.874003257602453e-10,True,True
CV-NM-110-20,N2_CH4_110K,0.2,rho_vapor_mol_m3,566.9511016425299,566.9511016453305,2.9347555082126497,2.8005615604342893e-09,True,True
CV-NM-110-50,N2_CH4_110K,0.5,P_Pa,852398.2826599112,852398.282882768,5261.991413299556,0.000222856760956347,True,True
CV-NM-110-50,N2_CH4_110K,0.5,y1,0.9179732310657825,0.9179732310463198,0.001,1.9462764733191307e-11,True,True
CV-NM-110-50,N2_CH4_110K,0.5,y2,0.0820267689342174,0.08202676895368012,0.001,1.9462723099827883e-11,True,True
CV-NM-110-50,N2_CH4_110K,0.5,rho_liquid_mol_m3,25429.619792173275,25429.619792201156,127.24809896086637,2.7881469577550888e-08,True,True
CV-NM-110-50,N2_CH4_110K,0.5,rho_vapor_mol_m3,1104.2535359385286,1104.2535362843828,5.621267679692642,3.4585423236421775e-07,True,True
CV-NM-110-80,N2_CH4_110K,0.8,P_Pa,1181814.649573612,1181814.6495736954,6909.07324786806,8.335337042808533e-08,True,True
CV-NM-110-80,N2_CH4_110K,0.8,y1,0.9631577839247548,0.9631577839072136,0.001,1.7541190722170086e-11,True,True
CV-NM-110-80,N2_CH4_110K,0.8,y2,0.0368422160752453,0.03684221609278647,0.001,1.7541169905488374e-11,True,True
CV-NM-110-80,N2_CH4_110K,0.8,rho_liquid_mol_m3,23920.71290166181,23920.71290166196,119.70356450830904,1.4915713109076023e-10,True,True
CV-NM-110-80,N2_CH4_110K,0.8,rho_vapor_mol_m3,1657.1571345689167,1657.1571345819768,8.385785672844584,1.3060116543783806e-08,True,True
CV-MP-230-20,CH4_propane_230K,0.2,P_Pa,1896717.7223157017,1896717.722362495,10483.588611578509,4.67933714389801e-05,True,True
CV-MP-230-20,CH4_propane_230K,0.2,y1,0.9344545956945454,0.9344545955557932,0.001,1.3875212090397326e-10,True,True
CV-MP-230-20,CH4_propane_230K,0.2,y2,0.0655454043054544,0.06554540444420663,0.001,1.3875223192627573e-10,True,True
CV-MP-230-20,CH4_propane_230K,0.2,rho_liquid_mol_m3,14056.40663214564,14056.406632148146,70.3820331607282,2.5065673980861902e-09,True,True
CV-MP-230-20,CH4_propane_230K,0.2,rho_vapor_mol_m3,1111.4098042329963,1111.4098043300799,5.6570490211649815,9.708355719340034e-08,True,True
CV-MP-230-50,CH4_propane_230K,0.5,P_Pa,4772200.340716228,4772200.366110671,24861.00170358114,0.025394443422555923,True,True
CV-MP-230-50,CH4_propane_230K,0.5,y1,0.9575369907804114,0.9575369900430114,0.001,7.374000299265049e-10,True,True
CV-MP-230-50,CH4_propane_230K,0.5,y2,0.0424630092195885,0.042463009956988595,0.001,7.3740009237655e-10,True,True
CV-MP-230-50,CH4_propane_230K,0.5,rho_liquid_mol_m3,15309.891320543467,15309.891322638461,76.64945660271734,2.094993760692887e-06,True,True
CV-MP-230-50,CH4_propane_230K,0.5,rho_vapor_mol_m3,3442.9827935899625,3442.982824444288,17.314913967949813,3.085432535954169e-05,True,True
CV-MP-230-65,CH4_propane_230K,0.65,P_Pa,6287002.442730186,6287002.4427304,32435.012213650927,2.1420419216156006e-07,True,True
CV-MP-230-65,CH4_propane_230K,0.65,y1,0.9527438055981285,0.9527438043507442,0.001,1.2473843069571444e-09,True,True
CV-MP-230-65,CH4_propane_230K,0.65,y2,0.0472561944018713,0.04725619564925571,0.001,1.247384411040553e-09,True,True
CV-MP-230-65,CH4_propane_230K,0.65,rho_liquid_mol_m3,15545.320036513773,15545.320036520163,77.82660018256885,6.390109774656594e-09,True,True
CV-MP-230-65,CH4_propane_230K,0.65,rho_vapor_mol_m3,5413.734386659328,5413.734409649134,27.168671933296643,2.2989805984252598e-05,True,True
CV-PH-320-20,propane_hexane_320K,0.2,P_Pa,303604.0263022044,303604.027611618,2518.020131511022,0.0013094135792925954,True,True
CV-PH-320-20,propane_hexane_320K,0.2,y1,0.8587860522549415,0.8587860521592456,0.001,9.569589565217029e-11,True,True
CV-PH-320-20,propane_hexane_320K,0.2,y2,0.1412139477450584,0.14121394784075433,0.001,9.569592340774591e-11,True,True
CV-PH-320-20,propane_hexane_320K,0.2,rho_liquid_mol_m3,7852.118129114919,7852.118129143731,39.3605906455746,2.8811882657464594e-08,True,True
CV-PH-320-20,propane_hexane_320K,0.2,rho_vapor_mol_m3,120.03412025846812,120.03412080381442,0.7001706012923405,5.453462961213518e-07,True,True
CV-PH-320-50,propane_hexane_320K,0.5,P_Pa,730617.8159013254,730617.8214052664,4653.089079506627,0.005503940978087485,True,True
CV-PH-320-50,propane_hexane_320K,0.5,y1,0.956006051786532,0.9560060516688623,0.001,1.1766965180015632e-10,True,True
CV-PH-320-50,propane_hexane_320K,0.5,y2,0.0439939482134677,0.04399394833113773,0.001,1.1767003343932103e-10,True,True
CV-PH-320-50,propane_hexane_320K,0.5,rho_liquid_mol_m3,8788.39269658902,8788.392696766663,44.04196348294511,1.7764250515028834e-07,True,True
CV-PH-320-50,propane_hexane_320K,0.5,rho_vapor_mol_m3,307.0783460380258,307.0783486561018,1.6353917301901293,2.61807599599706e-06,True,True
CV-PH-320-80,propane_hexane_320K,0.8,P_Pa,1219911.885996888,1219911.8860237983,7099.55942998444,2.6910332962870598e-05,True,True
CV-PH-320-80,propane_hexane_320K,0.8,y1,0.9865035641696666,0.9865035641688934,0.001,7.73159314348959e-13,True,True
CV-PH-320-80,propane_hexane_320K,0.8,y2,0.0134964358303333,0.013496435831106626,0.001,7.733258478026528e-13,True,True
CV-PH-320-80,propane_hexane_320K,0.8,rho_liquid_mol_m3,9816.185787641556,9816.185787643395,49.180928938207785,1.838998286984861e-09,True,True
CV-PH-320-80,propane_hexane_320K,0.8,rho_vapor_mol_m3,557.6382807353906,557.638280750909,2.888191403676953,1.551836703583831e-08,True,True
