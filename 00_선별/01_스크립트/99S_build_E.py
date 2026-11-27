#!/usr/bin/env python3
# 99S_build_E.py - Screening stage: district counts and sex-standardised expected counts for the screened candidate outcomes of the age-66 (and age-40) life-transition screening:
#  HEAR (hearing impairment / hearing test examinees), VISN (vision impairment / vision test examinees), PFNC (mild or severe physical-function result / examinees),
#  DEP66 and DEP40 (first-stage depression screen positive / first-stage examinees). District tables exist for 2011-2017 only (the programme moved into the general
#  screening in 2018). E = sum over sex of national sex-specific rate x district examinees, rescaled so that yearly sum E = sum cases (no added constant).
#  Input: KOSIS JSON files (ST_KOSIS_RAW), district key from the reference dataset (ST_REF_DATASET). Output: 00_선별/02_패널/<TAG>_Estd3n.csv and check tables in 00_선별/
import os, json, sqlite3, importlib.util, unicodedata
import numpy as np, pandas as pd
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.dirname(HERE); PAN = os.path.join(ROOT, "02_패널"); SEL = ROOT; os.makedirs(PAN, exist_ok=True)
RAW = os.environ["ST_KOSIS_RAW"]
DB = os.environ["ST_REF_DATASET"]
def _load(nm, f):
    s = importlib.util.spec_from_file_location(nm, os.path.join(os.environ.get("ST_ROOT", os.path.dirname(ROOT)), "01_스크립트", f)); m = importlib.util.module_from_spec(s); s.loader.exec_module(m); return m
cw = _load("cw", "40_region_crosswalk.py"); m50 = _load("m50", "50_build_master_panel.py")
NFC = lambda s: unicodedata.normalize("NFC", str(s))
YEARS = list(range(2011, 2018)); SEXES = ["남자", "여자"]
con = sqlite3.connect(f"file:{DB}?mode=ro", uri=True)
base = pd.read_sql("select year, key, fbd_region from disease_panel where tag='PERIO'", con); base["fbd_region"] = base.fbd_region.map(NFC); base["key"] = base.key.map(NFC)
PKEYS = set(base.key); assert len(PKEYS) == 229
K2R = dict(zip(base.key, base.fbd_region)); base = base[base.year.isin(YEARS)].reset_index(drop=True)
CITY_SIDO = {"수원시": "경기도", "성남시": "경기도", "안양시": "경기도", "안산시": "경기도", "고양시": "경기도", "용인시": "경기도", "부천시": "경기도", "화성시": "경기도",
             "청주시": "충청북도", "천안시": "충청남도", "전주시": "전라북도", "포항시": "경상북도", "창원시": "경상남도"}
def read_tbl(tbl, years):
    out = []
    for y in years:
        D = pd.DataFrame(json.load(open(os.path.join(RAW, tbl, f"{y}.json")))); D["year"] = y
        D["v"] = pd.to_numeric(D.DT.astype(str).str.replace(",", ""), errors="coerce"); out.append(D)
    return pd.concat(out, ignore_index=True)
TRACE = []
def to_sgg(D, tbl, sel):
    D = D[sel(D)].copy(); D["C1_NM"] = D.C1_NM.map(NFC).str.strip(); D["C1"] = D.C1.astype(str)
    nat = D.C1 == "15350AC400Z1"; hdr = D.C1.str.len().eq(12) & D.C1.str.startswith("15350AC400") & ~nat
    par = set(zip(D.year, D.C1.str[:12].where(D.C1.str.len().gt(12))))
    leaf = hdr & ~pd.Series([(y, c) in par for y, c in zip(D.year, D.C1)], index=D.index); hdr = hdr & ~leaf
    H = D[hdr].drop_duplicates(["year", "C1"]); hmap = {(y, c): n for y, c, n in zip(H.year, H.C1, H.C1_NM)}
    D["sido_raw"] = [hmap.get((y, c[:12])) if len(c) > 12 else (n if lf else None) for y, c, n, lf in zip(D.year, D.C1, D.C1_NM, leaf)]
    SIDO_FULL = {"서울": "서울특별시", "부산": "부산광역시", "대구": "대구광역시", "인천": "인천광역시", "광주": "광주광역시", "대전": "대전광역시", "울산": "울산광역시", "세종": "세종특별자치시",
                 "경기": "경기도", "강원": "강원도", "충북": "충청북도", "충남": "충청남도", "전북": "전라북도", "전남": "전라남도", "경북": "경상북도", "경남": "경상남도", "제주": "제주특별자치도"}
    D["sido_raw"] = D.sido_raw.map(lambda s: SIDO_FULL.get(s, s) if isinstance(s, str) else s)
    kid = ~nat & ~hdr
    orphan = kid & D.sido_raw.isna()
    D.loc[orphan, "sido_raw"] = D.loc[orphan, "C1_NM"].map(lambda n: next((v for c, v in CITY_SIDO.items() if n.replace(" ", "").startswith(c)), None))
    assert D.loc[kid, "sido_raw"].notna().all(), D.loc[kid & D.sido_raw.isna(), ["year", "C1", "C1_NM"]].drop_duplicates().values.tolist()
    K = D[kid].copy(); K["nm"] = K.C1_NM.str.replace(" ", "", regex=False)
    K.loc[K.sido_raw.eq("세종특별자치시") & K.C1.str.len().eq(12), "nm"] = "세종시"
    pr = K[["sido_raw", "nm"]].drop_duplicates()
    mp = {(a, b): m50.map_region(a, b, PKEYS) for a, b in zip(pr.sido_raw, pr.nm)}
    K["key"] = [mp[(a, b)]["key"] for a, b in zip(K.sido_raw, K.nm)]; K["role"] = [mp[(a, b)]["role"] for a, b in zip(K.sido_raw, K.nm)]
    K["flag"] = [mp[(a, b)]["flag"] for a, b in zip(K.sido_raw, K.nm)]
    un = K[K.key.isna()][["year", "sido_raw", "nm"]].drop_duplicates(); assert un.empty, un.values.tolist()
    K["key"] = K.key.map(NFC)
    hasprim = set(map(tuple, K[K.role == "primary"][["key", "year"]].drop_duplicates().values))
    K["used"] = ~((K.role == "sub").values & np.array([(k, y) in hasprim for k, y in zip(K.key, K.year)]))
    for r in K.drop_duplicates(["year", "C1", "C1_NM"]).itertuples():
        TRACE.append(dict(table=tbl, year=r.year, source_code=r.C1, source_province=r.sido_raw, source_region=r.C1_NM, key=r.key, fbd_region=K2R.get(r.key), role=r.role, rule=r.flag or ("one_to_one" if r.role == "primary" else r.role), used=bool(r.used)))
    S = K[K.used].groupby(["year", "C2_NM", "key"]).v.sum(min_count=1)
    N = D[nat].groupby(["year", "C2_NM"]).v.sum(min_count=1)
    return S, N, int(K[K.used].groupby("year").key.nunique().min())
SPEC = {
    "HEAR": ("DT_35007_N031", lambda D: D.C3.eq("00303"), lambda D: D.C3.eq("003")),
    "VISN": ("DT_35007_N031", lambda D: D.C3.eq("00203"), lambda D: D.C3.eq("002")),
    "PFNC": ("DT_35007_N031", lambda D: D.C3.isin(["00403", "00404"]), lambda D: D.C3.eq("004")),
    "DEP66": ("DT_35007_N118", lambda D: D.C3.eq("004") & D.C4.eq("004_3"), lambda D: D.C3.eq("004") & D.C4.eq("004_1")),
    "DEP40": ("DT_35007_N118", lambda D: D.C3.eq("003") & D.C4.eq("004_3"), lambda D: D.C3.eq("003") & D.C4.eq("004_1")),
}
NATCHK = []; RT = {}
for T, (tbl, fnum, fden) in SPEC.items():
    D = read_tbl(tbl, YEARS)
    Sn, Nn, kn = to_sgg(D, tbl, fnum); Sd, Nd, kd = to_sgg(D, tbl, fden)
    for nm, S, N in (("numerator", Sn, Nn), ("denominator", Sd, Nd)):
        for (y, s), v in S.groupby(level=[0, 1]).sum().items():
            NATCHK.append(dict(TAG=T, table=tbl, item=nm, year=y, sex=s, district_sum=v, national=N.get((y, s), np.nan), ratio=v / N.get((y, s), np.nan), n_keys=min(kn, kd)))
    P = base.copy()
    for s in SEXES:
        P[f"n_{s}"] = Sn.xs(s, level=1).reindex(pd.MultiIndex.from_arrays([P.year, P.key])).values
        P[f"d_{s}"] = Sd.xs(s, level=1).reindex(pd.MultiIndex.from_arrays([P.year, P.key])).values
    P["cases"] = Sn.xs("합계", level=1).reindex(pd.MultiIndex.from_arrays([P.year, P.key])).values
    P["offset"] = Sd.xs("합계", level=1).reindex(pd.MultiIndex.from_arrays([P.year, P.key])).values
    miss = P[P.cases.isna() | P.offset.isna()][["year", "fbd_region"]].values.tolist(); print(f"[99S] {T} missing cells {len(miss)} {miss[:6]}")
    P = P[P.cases.notna() & P.offset.notna() & (P.offset > 0)].reset_index(drop=True)
    dd = (P.cases - P.n_남자 - P.n_여자).abs().max(); print(f"[99S] {T} max |total - (male + female)| {dd}")
    E = np.zeros(len(P))
    for s in SEXES:
        r = P.groupby("year")[f"n_{s}"].sum() / P.groupby("year")[f"d_{s}"].sum(); RT[(T, s)] = r
        E += P[f"d_{s}"].fillna(0).values * P.year.map(r).values
    P["E_raw"] = E
    P["E_std"] = E * P.year.map(P.groupby("year").cases.sum()).values / pd.Series(E).groupby(P.year.values).transform("sum").values
    P["E_crude"] = P.offset * P.year.map(P.groupby("year").cases.sum() / P.groupby("year").offset.sum())
    assert (P.groupby("year").E_std.sum() - P.groupby("year").cases.sum()).abs().max() < 1e-6 * P.cases.sum() and (P.E_std > 0).all()
    sir = P.groupby("fbd_region").cases.sum() / P.groupby("fbd_region").E_std.sum()
    print(f"[99S] {T}: rows {len(P)}, districts {P.fbd_region.nunique()}, total {int(P.cases.sum()):,}, zero cells {(P.cases == 0).sum()}, rate {P.cases.sum()/P.offset.sum():.4f}, SIR P90/P10 {np.percentile(sir,90)/np.percentile(sir,10):.2f}")
    P[["year", "fbd_region", "offset", "cases", "E_std", "E_crude"]].to_csv(os.path.join(PAN, f"{T}_Estd3n.csv"), index=False, encoding="utf-8-sig")
NC = pd.DataFrame(NATCHK); NC.to_csv(os.path.join(SEL, "99S_national_sum_check.csv"), index=False, encoding="utf-8-sig")
print(NC.groupby(["TAG", "item"]).agg(ratio_min=("ratio", "min"), ratio_max=("ratio", "max"), keys=("n_keys", "min")).round(4).to_string())
bad = NC[NC.ratio.sub(1).abs() > 0.001]; print("[99S] district sum differs from national total", len(bad)); print(bad.head(12).to_string())
pd.DataFrame(TRACE).to_csv(os.path.join(SEL, "99S_district_trace.csv"), index=False, encoding="utf-8-sig")
pd.DataFrame({f"{T}_{s}": r for (T, s), r in RT.items()}).round(5).to_csv(os.path.join(SEL, "99S_national_rates.csv"), encoding="utf-8-sig")
