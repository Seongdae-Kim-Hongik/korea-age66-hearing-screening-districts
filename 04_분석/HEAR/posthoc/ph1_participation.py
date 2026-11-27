#!/usr/bin/env python3
# ph1_participation.py - Post-hoc check of the inverse association with the public assistance rate: age-66 screening participation by district
#  (KOSIS DT_35007_N021 eligible persons and first-stage examinees, summed with the same district rule as 99L_build_Estd_hear.py).
#  Run from 04_분석/HEAR/posthoc/. Output: ph1_participation_panel.csv, ph1_corr.csv (Spearman correlations with district characteristics)
import os, sys, importlib.util, numpy as np, pandas as pd
from scipy.stats import spearmanr
SC = os.path.join(os.path.dirname(os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))), "01_스크립트"); sys.argv = [sys.argv[0]]
src = open(os.path.join(SC, "99L_build_Estd_hear.py"), encoding="utf-8").read(); src = src[:src.index("SPEC = {")]
g = {"__file__": os.path.join(SC, "99L_build_Estd_hear.py"), "__name__": "ph1"}; exec(compile(src, "99Lhead", "exec"), g)
D = g["read_tbl"]("DT_35007_N021", g["YEARS"]); D = D[D.C3_NM.eq("66세")].copy(); D["C1"] = D.C1.astype(str).str.upper()
I = {n: c for c, n in D[["ITM_ID", "ITM_NM"]].drop_duplicates().values}
Se, Ne, _ = g["to_sgg"](D, "DT_35007_N021", lambda X: X.ITM_NM.eq("대상인원")); Ss, Ns, _ = g["to_sgg"](D, "DT_35007_N021", lambda X: X.ITM_NM.eq("1차수검인원"))
for nm, S, N in (("eligible", Se, Ne), ("screened", Ss, Ns)):
    r = S.groupby(level=[0, 1]).sum() / N; print(nm, "district sum / national", round(r.min(), 4), round(r.max(), 4)); assert (r.sub(1).abs() <= 0.001).all()
b = g["base"].copy(); idx = pd.MultiIndex.from_arrays([b.year, b.key])
b["eligible66"] = Se.xs("합계", level=1).reindex(idx).values; b["screened66"] = Ss.xs("합계", level=1).reindex(idx).values
assert b[["eligible66", "screened66"]].notna().all().all() and (b.eligible66 > 0).all()
b["part66_raw"] = b.screened66 / b.eligible66 * 100; b["part66"] = (b.part66_raw - b.part66_raw.mean()) / b.part66_raw.std(ddof=0)
b[["year", "fbd_region", "eligible66", "screened66", "part66_raw", "part66"]].to_csv("ph1_participation_panel.csv", index=False, encoding="utf-8-sig")
P = pd.read_csv("../panel_HEAR_std3.csv", encoding="utf-8-sig"); m = P.merge(b[["year", "fbd_region", "part66_raw"]], on=["year", "fbd_region"], validate="one_to_one")
rows = [dict(var=v, rho=round(spearmanr(m[v], m.part66_raw).correlation, 3)) for v in ["basic_livelihood_rate_raw", "urban_population_share_raw", "physicians_per_1000_raw", "ext__clinics_per100k_raw", "fiscal_independence_raw", "pop80_share_raw", "screening_uptake_raw", "SIR"] if v in m]
pd.DataFrame(rows).to_csv("ph1_corr.csv", index=False); print(pd.DataFrame(rows).to_string()); print("participation range", round(b.part66_raw.min(), 1), round(b.part66_raw.median(), 1), round(b.part66_raw.max(), 1))
