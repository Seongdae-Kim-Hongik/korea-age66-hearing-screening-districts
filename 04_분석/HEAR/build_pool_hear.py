#!/usr/bin/env python3
# build_pool_hear.py - Builds the district-year covariate pool 2011-2017 from the reference district-year dataset (SQLite, read-only; ST_REF_DATASET):
#  raw (*_raw) columns, values checked for agreement across the tags that carry them; corrected village sports facility counts
#  (gate/code/06_village_corrections.py) with within-district interpolation; outcome and offset from 02_패널/HEAR_Estd3.csv.
#  Output: 02_패널/EXT_canonical_pool_HEAR.csv, gate/G00_base_hash.txt, gate/tables/G00_village_changed_cells.csv
import os, hashlib, sqlite3, unicodedata
import numpy as np, pandas as pd
NFC = lambda s: unicodedata.normalize("NFC", str(s))
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.dirname(os.path.dirname(HERE)); PAN = os.path.join(ROOT, "02_패널"); GT = os.path.join(HERE, "gate")
DB = os.environ["ST_REF_DATASET"]
sha = lambda p: hashlib.sha256(open(p, "rb").read()).hexdigest()
h0 = sha(DB); m0 = os.stat(DB).st_mtime
con = sqlite3.connect(f"file:{DB}?mode=ro", uri=True)
M = {"walking_rate": "walking_practice_rate", "moderate_pa_rate": "moderate_pa_rate", "public_sport_fac_per100k": "public_sports_facilities_per_100k", "village_sport_fac_per100k": "village_sports_facilities_per_100k",
     "obesity_rate": "obesity_rate", "high_risk_drinking": "high_risk_drinking_rate", "smoking_rate": "current_smoking_rate", "screening_uptake": "screening_uptake",
     "basic_livelihood_rate": "basic_livelihood_rate", "urban_population_share": "urban_population_share", "physicians_per_1000": "physicians_per_1000", "sex_ratio": "sex_ratio", "fiscal_independence": "fiscal_independence",
     "pop80_share": "pop80_share", "hit_and_run_rate": "hit_and_run_rate", "traffic_culture_index": "traffic_culture_index", "fires_per_10000": "fires_per_10000", "tertiary_educated_share": "tertiary_educated_share",
     "living_alone_elderly": "older_single_household_share",
     "care_institutions_per100k": "care_institutions_per_100k",
     "factory_land_share": "factory_land_share", "farm_population_share": "farm_population_share_ward0", "diabetes_dx_rate": "diabetes_diagnosis_rate", "hypertension_dx_rate": "hypertension_diagnosis_rate",
     "clinics_per100k": "clinics_per_100k", "medical_aid1_per100k": "medical_aid1_patients_per_100k", "regular_employee_share": "regular_employee_share"}
cols = ",".join(f'"{v}_raw"' for v in M.values())
D = pd.read_sql(f'select tag, year, fbd_region, sigungu_cd, population, {cols} from disease_panel where year between 2011 and 2017', con); D["fbd_region"] = D.fbd_region.map(NFC)
D["sigungu_cd"] = D.sigungu_cd.astype(str).str.replace(r"\.0$", "", regex=True); key = D[D.tag == "ALZ"][["year", "fbd_region", "sigungu_cd", "population"]].sort_values(["year", "fbd_region"]).reset_index(drop=True)
assert len(key) == 229 * 7 and key.fbd_region.nunique() == 229
P = key.copy(); log = []
for k, v in M.items():
    c = v + "_raw"; ok = D.groupby("tag")[c].apply(lambda s: s.notna().sum() == 1603); tags = [t for t in ok[ok].index if not (k == "public_sport_fac_per100k" and t == "BRCA")]
    assert tags, (k, "no tag carries all 229 x 7 cells")
    W = D[D.tag.isin(tags)].pivot_table(index=["year", "fbd_region"], columns="tag", values=c)
    spread = float((W.max(1) - W.min(1)).abs().max()); assert spread < 1e-9, (k, spread)
    s = W.iloc[:, 0].rename(k); P = P.merge(s.reset_index(), on=["year", "fbd_region"], how="left", validate="one_to_one"); log.append((k, c, len(tags), tags[0], spread))
V = pd.read_csv(os.path.join(GT, "tables", "T07b_village_sports_facilities_corrected.csv"), dtype={"sigungu_cd": str}, encoding="utf-8-sig")
P = P.merge(V, on=["sigungu_cd", "year"], how="left", validate="one_to_one"); assert P.loc[P.year != 2015, "vil_n_sqlite"].notna().all() and P.loc[P.year == 2015, "vil_n_sqlite"].isna().all()
chk = (P.vil_n_sqlite / P.population * 1e5 - P.village_sport_fac_per100k).abs().max(); assert chk < 1e-6, chk
v15 = P[P.year == 2015].village_sport_fac_per100k.copy()
P["village_sport_fac_per100k_sqlite"] = P.village_sport_fac_per100k
P["village_sport_fac_per100k"] = (P.vil_n_corrected / P.population * 1e5)
P["village_sport_fac_per100k"] = P.groupby("fbd_region").village_sport_fac_per100k.transform(lambda s: s.interpolate(method="linear", limit_area="inside"))
assert P.village_sport_fac_per100k.notna().all(), P[P.village_sport_fac_per100k.isna()][["fbd_region", "year"]]
ch = P[(P.village_sport_fac_per100k - P.village_sport_fac_per100k_sqlite).abs() > 1e-9]
ch[["year", "fbd_region", "sigungu_cd", "population", "vil_n_sqlite", "vil_n_corrected", "village_sport_fac_per100k_sqlite", "village_sport_fac_per100k"]].assign(var="village_sport_fac_per100k", rule="village sports facility correction (gate/code/06) + linear interpolation of missing cells within district").to_csv(
    os.path.join(GT, "tables", "G00_village_changed_cells.csv"), index=False, encoding="utf-8-sig")
print("village sports facility cells changed (2011-17):", len(ch))
E = pd.read_csv(os.path.join(PAN, "HEAR_Estd3.csv"), encoding="utf-8-sig"); E["fbd_region"] = E.fbd_region.map(NFC)
P = P.merge(E[["year", "fbd_region", "cases", "offset"]].rename(columns={"cases": "hear_cases", "offset": "hear_tested"}), on=["year", "fbd_region"], how="left", validate="one_to_one")
assert P.hear_cases.notna().all() and (P.hear_tested > 0).all()
miss = P.drop(columns=["vil_n_sqlite", "vil_n_corrected"]).isna().sum(); assert miss.sum() == 0, miss[miss > 0]
P.drop(columns=["vil_n_sqlite", "vil_n_corrected"]).to_csv(os.path.join(PAN, "EXT_canonical_pool_HEAR.csv"), index=False, encoding="utf-8-sig")
con.close(); h1 = sha(DB); m1 = os.stat(DB).st_mtime
open(os.path.join(GT, "G00_base_hash.txt"), "w").write(f"reference dataset {os.path.basename(DB)}\nbefore sha256={h0} mtime={m0}\nafter sha256={h1} mtime={m1}\nunchanged={h0 == h1 and m0 == m1}\n" + "\n".join(f"{a}<-{b} tags {c} (first {d}) max difference between tags {e}" for a, b, c, d, e in log) + "\n")
print("pool", P.shape, "reference file hash unchanged:", h0 == h1 and m0 == m1)
