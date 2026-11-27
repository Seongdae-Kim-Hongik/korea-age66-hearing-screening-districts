#!/usr/bin/env python3
# make_pool_sets_hear.py - Writes the model-settings files sets_HEAR_<version>.json (principal std3; sensitivity versions s577, s2, sc, y1317, x2011, pa),
#  the hypothesis table and their SHA-256 hashes (sets_HEAR_hash_before_fit.txt), fixed before the covariate models were fitted.
#  Principal set S1_narrative_full = 10 hypothesised district characteristics; 5 fixed adjustments; 3 negative controls; sensitivity-only variables.
import os, json, hashlib
import pandas as pd
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.dirname(os.path.dirname(HERE)); PAN = os.path.join(ROOT, "02_패널")
POOL = "EXT_canonical_pool_HEAR.csv"
P = pd.read_csv(os.path.join(PAN, POOL), encoding="utf-8-sig"); assert len(P) == 229 * 7 and P.drop(columns=["vil_n_sqlite", "vil_n_corrected"], errors="ignore").notna().all().all()
FORCED = ["urban_population_share", "physicians_per_1000", "sex_ratio", "fiscal_independence", "pop80_share"]
NEG = ["hit_and_run_rate", "traffic_culture_index", "fires_per_10000"]
SENS = ["living_alone_elderly", "care_institutions_per100k", "obesity_rate", "screening_uptake", "medical_aid1_per100k", "moderate_pa_rate", "public_sport_fac_per100k", "village_sport_fac_per100k"]
HYP = ["factory_land_share", "farm_population_share", "diabetes_dx_rate", "hypertension_dx_rate", "smoking_rate", "high_risk_drinking", "tertiary_educated_share", "basic_livelihood_rate", "clinics_per100k", "walking_rate"]
X = lambda L: ["ext__" + v for v in L]; XK = lambda v: "ext__" + v
EXPECT = {
 "factory_land_share": "+ (factory land share: proxy of manufacturing noise exposure, cumulative noise-induced hearing loss; alternative 0 = exposure ends at retirement before age 66)",
 "farm_population_share": "+ (farm household population share: farm machinery and livestock noise, rural older labour; alternative - = different screening test conditions in rural areas; two-sided interpretation fixed)",
 "diabetes_dx_rate": "+ (Community Health Survey physician-diagnosed diabetes: microvascular damage and cochlear dysfunction)",
 "hypertension_dx_rate": "+ (Community Health Survey physician-diagnosed hypertension: vascular cochlear ischaemia)",
 "smoking_rate": "+ (current smoking: higher risk of high-frequency hearing loss)",
 "high_risk_drinking": "+ (high-risk drinking: mixed evidence (moderate drinking protective, heavy drinking harmful); two-sided interpretation fixed, default +)",
 "tertiary_educated_share": "- (university-educated share: socioeconomic advantage, fewer noisy occupations; alternative + = awareness of mild hearing loss and test response)",
 "basic_livelihood_rate": "+ (public assistance recipient rate: deprivation, noisy occupations, multimorbidity; alternative - = different screening measurement and response in deprived districts; two-sided)",
 "clinics_per100k": "+ (clinics per 100 000: primary care access including otolaryngology, recognition and detection; alternative - = earlier management, less progression)",
 "walking_rate": "- (walking practice: protection through cardiovascular health, one factor among several)",
}
SETS = {"S1_narrative_full": X(HYP),
        "S2_core": X(["factory_land_share", "diabetes_dx_rate", "smoking_rate", "tertiary_educated_share", "basic_livelihood_rate"]),
        "S3_noise_occupation": X(["factory_land_share", "farm_population_share"]),
        "S4_cardiometabolic": X(["diabetes_dx_rate", "hypertension_dx_rate", "smoking_rate", "high_risk_drinking"]),
        "S5_socioeconomic_access": X(["tertiary_educated_share", "basic_livelihood_rate", "clinics_per100k"]),
        "S6_noise_cardiometabolic": X(["factory_land_share", "farm_population_share", "diabetes_dx_rate", "hypertension_dx_rate", "smoking_rate"])}
pov = [{"year": 2023, "fbd_region": "경상남도창원시", "population": 1009038, "source": "KOSIS DT_1YL20651E, 2023 total for the integrated Changwon city"}]
allv = ["hear_cases", "hear_tested"] + FORCED + NEG + SENS + HYP
LAB_M = "sex-standardised expected hearing-impairment results among 66-year-old life-transition health screening participants who took the hearing test (national sex-specific annual rates x district examinees by sex), 2011-2017"
WIN = {"W1_2011-13": [2011, 2013], "W2_2014-15": [2014, 2015], "W3_2016-17": [2016, 2017]}
def make():
    return {
     "tag": "HEAR", "outcome_column": "ext__hear_cases",
     "outcome_label_en": "66-year-old participants of the National Screening Program for Transitional Ages judged as hearing impairment (NHIS health screening statistics DT_35007_N031, annual)",
     "disease_en": "Hearing impairment at age 66 on national life-transition screening",
     "disease_ko": "만 66세 생애전환기 건강진단 청력저하",
     "pathway": "hearing-epidemiology set: occupational noise proxies (factory land share, farm household population share), cardiometabolic risk (diabetes and hypertension diagnosis, smoking, high-risk drinking), socioeconomic position (university education, public assistance), detection and access (clinics), walking as one factor among several",
     "selection_basis": "Outcome selected by spatial screening criteria fixed before results (adjusted Moran's I >= 0.25, permutation p < 0.001, urban-rural R2 < 0.40, BYM2 mixing >= 0.5, persistence >= 0.5, maximum overlap with other outcomes <= 0.8)",
     "offset": "ext__hear_tested", "exclude_years": [],
     "forced": X(FORCED), "negative_controls": X(NEG),
     "offset_E_column": "E_std", "offset_E_file": "HEAR_Estd3.csv", "offset_E_label": LAB_M,
     "graph": "Principal adjacency graph in INLA graph format, read from the ST_GRAPH environment variable (229 districts, 593 edges, boundary-file order)",
     "population_override": pov, "sensitivity_only_extra": X(SENS),
     "version": "std3 hearing-epidemiology set (occupational noise proxies, cardiometabolic risk, socioeconomic position, detection and access, walking), 2011-2017",
     "fixed_on": "hashed (SHA-256) and recorded in the analysis log before the covariate models were fitted",
     "sets": SETS, "transform": {XK(v): "none" for v in FORCED + NEG + SENS + HYP},
     "expected_direction": {XK(k): v for k, v in EXPECT.items()},
     "evidence": {XK(k): "direction and mechanism fixed before fitting; literature references are given in the article" for k in HYP},
     "rules": {"likelihood": "Poisson or negative binomial, whichever forced-adjustment-only model has the lower WAIC", "set_choice": "Lowest WAIC; within 4 WAIC points, the set with fewer variables", "credible": "95% CrI excludes 1", "vif_drop": 10, "vif_action": "drop", "multiverse_specs": 200,
               "main_model_note": "Principal model = S1_narrative_full (10 hypothesised characteristics + 5 fixed adjustments); the set is not changed after fitting; candidates with VIF > 10 are removed by 80 (vif_action drop); the chain stops if a fixed adjustment keeps VIF > 10.",
               "years": [2011, 2017], "windows": WIN, "covid_post_from": 2020, "windows_note": "Three periods fixed before results were seen (2011-13, 2014-15, 2016-17). covid_post_from lies outside the window (2020), so the COVID-19 split (S5) is recorded as not applicable."},
     "note": "HEAR = 66-year-old participants of the National Screening Program for Transitional Ages judged as hearing impairment on the first-stage hearing test / hearing test examinees. District tables end in 2017 because the age-66 programme moved into the general health screening in 2018.",
     "extra_columns": {"ext__" + v: [POOL, v] for v in allv}}
OUT = {}
VERS = {
 "std3": None,
 "s577": ("sensitivity: queen contiguity graph (577 edges)", {}),
 "s2": ("sensitivity: no fixed adjustment for the share aged 80 or older", {"forced": X(FORCED[:4])}),
 "sc": ("sensitivity: crude expected counts (examinees x national annual rate)", {"offset_E_column": "E_crude", "offset_E_label": "crude E (examinees x national annual rate)"}),
 "y1317": ("sensitivity: 2013-2017 (after the 2013 increase in examinees, +26%)", {"exclude_years": [2011, 2012]}),
 "x2011": ("sensitivity: 2011 excluded (year before Sejong city, Yeongi county combined)", {"exclude_years": [2011]}),
 "pa": ("sensitivity: three sports indicators (moderate physical activity, public and village sports facilities) added as fixed adjustments", {"forced": X(FORCED + ["moderate_pa_rate", "public_sport_fac_per100k", "village_sport_fac_per100k"])}),
}
for ver, spec in VERS.items():
    j = make()
    if spec:
        j["sens_note"] = spec[0]; j.update(spec[1])
        if "forced" in spec[1]: j["sensitivity_only_extra"] = [v for v in j["sensitivity_only_extra"] if v not in j["forced"]]
    OUT[ver] = j
H = []
for ver, j in OUT.items():
    fp = os.path.join(HERE, f"sets_HEAR_{ver}.json"); json.dump(j, open(fp, "w"), ensure_ascii=False, indent=1)
    H.append(f"sets_HEAR_{ver}.json sha256={hashlib.sha256(open(fp, 'rb').read()).hexdigest()}")
open(os.path.join(HERE, "sets_HEAR_hash_before_fit.txt"), "w").write("# sets_HEAR json SHA-256, before fitting\n" + "\n".join(H) + "\n")
rows = [dict(variable=XK(v), role="hypothesis", expected_direction=EXPECT[v], in_S1=True) for v in HYP] + [dict(variable=XK(v), role="forced_control", expected_direction="fixed adjustment (no directional hypothesis)", in_S1=True) for v in FORCED] + \
       [dict(variable=XK(v), role="negative_control", expected_direction="0 (no association expected)", in_S1=False) for v in NEG] + [dict(variable=XK(v), role="sensitivity_only", expected_direction="sensitivity only", in_S1=False) for v in SENS]
pd.DataFrame(rows).to_csv(os.path.join(HERE, "hypothesis_table_HEAR.csv"), index=False, encoding="utf-8-sig")
H.append("hypothesis_table_HEAR.csv sha256=" + hashlib.sha256(open(os.path.join(HERE, "hypothesis_table_HEAR.csv"), "rb").read()).hexdigest())
open(os.path.join(HERE, "sets_HEAR_hash_before_fit.txt"), "w").write("# sets_HEAR json and hypothesis table SHA-256, before fitting\n" + "\n".join(H) + "\n")
print("\n".join(H))
