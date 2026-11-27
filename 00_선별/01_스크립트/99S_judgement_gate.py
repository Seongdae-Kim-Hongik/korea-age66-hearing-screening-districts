#!/usr/bin/env python3
# 99S_judgement_gate.py - Judgement check for the candidate outcomes: national positive rate by year (breaks of +/-30%), year-to-year rank correlation of district log SIRs,
#  and the 2010 national rates (outside the window) from DT_35007_N031. Input: ST_KOSIS_RAW, 00_선별/02_패널/<TAG>_Estd3n.csv. Output: 00_선별/99S_judgement_*.csv
import os, json, numpy as np, pandas as pd
from scipy.stats import spearmanr
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.dirname(HERE); SEL = ROOT; PAN = os.path.join(ROOT, "02_패널")
R1, R2 = [], []
for T in ["HEAR", "VISN", "PFNC", "DEP66", "DEP40"]:
    d = pd.read_csv(os.path.join(PAN, f"{T}_Estd3n.csv"), encoding="utf-8-sig")
    nat = d.groupby("year")[["cases", "offset"]].sum(); nat["rate"] = nat.cases / nat.offset; nat["ratio_prev"] = nat.rate / nat.rate.shift()
    for y, r in nat.iterrows(): R1.append(dict(TAG=T, year=y, numerator=int(r.cases), denominator=int(r.offset), rate=round(r.rate, 4), ratio_prev=round(r.ratio_prev, 3) if pd.notna(r.ratio_prev) else None, brk=bool(pd.notna(r.ratio_prev) and abs(r.ratio_prev - 1) >= 0.30)))
    d["l"] = np.log((d.cases + 0.5) / d.E_std); w = d.pivot(index="fbd_region", columns="year", values="l")
    for y in w.columns[1:]: R2.append(dict(TAG=T, pair=f"{y-1}-{y}", rho=round(spearmanr(w[y - 1], w[y]).correlation, 3)))
raw = json.load(open(os.path.join(os.environ["ST_KOSIS_RAW"], "DT_35007_N031", "2010.json")))
nat10 = {x["C3"]: float(x["DT"]) for x in raw if x["C1"] == "15350AC400Z1" and x["C2_NM"] == "합계"}
print("[gate] 2010 national rates: hearing", round(nat10["00303"] / nat10["003"], 4), "vision", round(nat10["00203"] / nat10["002"], 4), "physical function", round((nat10["00403"] + nat10["00404"]) / nat10["004"], 4))
A = pd.DataFrame(R1); B = pd.DataFrame(R2)
A.to_csv(os.path.join(SEL, "99S_judgement_national_rates.csv"), index=False, encoding="utf-8-sig"); B.to_csv(os.path.join(SEL, "99S_judgement_yearpair_rank.csv"), index=False, encoding="utf-8-sig")
print(A.pivot(index="year", columns="TAG", values="rate").to_string()); print(A.pivot(index="year", columns="TAG", values="ratio_prev").to_string())
print(B.pivot(index="pair", columns="TAG", values="rho").to_string())
