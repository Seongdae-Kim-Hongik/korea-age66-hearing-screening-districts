# District-level spatiotemporal study of hearing impairment at Korea's age-66 national screening, 2011-2017

Analysis code for a district-level study of hearing impairment results among 66-year-old participants of Korea's National Screening Program for Transitional Ages across the 229 districts (si-gun-gu), 2011-2017, analysed with Bayesian spatiotemporal models (R-INLA, BYM2).

This code is released under the MIT licence. Version 1.0.0. Archived copy: https://doi.org/10.5281/zenodo.24575601.

## Contents

This repository contains code and model-settings files only. No data, adjacency graph, boundary file, result tables or CSV files are included. All source statistics are public (KOSIS, Statistics Korea); the processed district-year data are available from the author on reasonable request.

| Path | What it is |
|---|---|
| `00_선별/01_스크립트/` | KOSIS download script, screening-stage counts, the judgement check and the comparison-outcome panels |
| `01_스크립트/` | Master panel, outcome and expected counts, analytic panel, model scripts, sensitivity suite and `_var_labels.json` (variable labels) |
| `04_분석/HEAR/` | Covariate pool builder, settings writer, model settings `sets_HEAR_*.json` (principal `std3`), run scripts and the robustness/numbers summary |
| `04_분석/HEAR/gate/code/` | Village sports facility correction |
| `04_분석/HEAR/posthoc/` | Post-hoc screening-participation check |

Every script starts with an English header comment (purpose, inputs, outputs).

## Korean identifiers

Korean text appears only where it identifies data in the Korean source tables, and is kept so that the code matches the tables byte for byte:

- folder and file names of the working tree (`00_선별`, `01_스크립트`, `02_패널`, `04_분석`, `시군구_마스터키.csv`, `MASTER_시군구_연도_wide.parquet`, `식중독최종.csv`);
- province, city and district names, and the name-matching rules for boundary changes (`40_region_crosswalk.py`, `50_build_master_panel.py`, `06_village_corrections.py`, `88k_struct_kh.R` region groups, `88X_hear_extra.R`);
- KOSIS item and category labels used to select rows (for example sex `남자`/`여자`/`합계`, total `계`, age `66세`, item names such as `대상인원`), and source column names in the reference dataset (for example `vil__계`);
- the Korean variable labels (`label_ko`) of `_var_labels.json`, which are copied into result tables next to the English labels, and the Korean outcome name in the settings files (`disease_ko`);
- source file names, source labels, unit labels and boundary-flag values that `50_build_master_panel.py` writes into the master panel and its variable dictionary (the same values as in the reference dataset), and the Korean source-dictionary column names it reads;
- keywords that `_st_config.py` matches in Korean source column names and settings text (for example `도시지역인구`, `그대로`, `10만`).

Comments, messages, check-table notes and result labels other than `label_ko` are in English.

## Data sources (KOSIS table IDs)

| Table | Content | Used for |
|---|---|---|
| DT_35007_N031 (org 350) | Age-66 life-transition screening by district and sex: hearing, vision and physical-function tests, 2010-2017 | Outcome (hearing impairment, item 00303; examinees, item 003), comparison outcome VISN, judgement check |
| DT_35007_N118 (org 350) | Age-40 and age-66 mood and depression screening by district and sex, 2011-2017 | Comparison outcome DEP66 (screening stage) |
| DT_35007_N021 (org 350) | Age-66 eligible persons and first-stage examinees by district | Post-hoc participation check |
| DT_1YL20651E | 2023 population of the integrated Changwon city | Population override for one district-year (outside the 2011-2017 window; kept for the shared panel code) |

District tables exist for 2011-2017 only: from 2018 the age-66 tests became part of the general health screening and KOSIS publishes them by province only. Covariates are read from a reference district-year dataset (SQLite, read-only) compiled from public district statistics (KOSIS e-local indicators, Community Health Survey, health-care institution statistics, public assistance statistics, population and housing census); see the variable table below.

## Model

The principal model (`S1_narrative_full`, version `std3`) contains the hypothesised district characteristics below (occupational noise proxies, cardiometabolic risk, socioeconomic position, detection and access, walking) and 5 fixed adjustments, with a BYM2 spatial term, a first-order random walk in time and an unstructured year term; offset = log expected count (no added constant); the likelihood is chosen by WAIC among Poisson and negative binomial forced-adjustment-only models. Periods: 2011-2013, 2014-2015, 2016-2017. A covariate is called robust when it is credible in the principal model, in at least 75% of the 200 multiverse subsets with a consistent sign in at least 95%, and credible with the same sign in at least 80% of the alternative analyses (`90_hear_summary_numbers.py`).

| Variable | Role | Description | Source |
|---|---|---|---|
| `hear_cases` | outcome | 66-year-old participants of the National Screening Program for Transitional Ages judged as hearing impairment on the first-stage hearing test | KOSIS DT_35007_N031 (NHIS health screening statistics), item 00303 |
| `hear_tested` | offset base | Hearing test examinees aged 66 | KOSIS DT_35007_N031, item 003 |
| `E_std (E_sex, E_crude)` | offset | Expected count, indirect standardisation by sex (single age 66; E_sex equals E_std); crude alternative | Derived from DT_35007_N031 |
| `factory_land_share` | hypothesis | Factory land share of district area (occupational noise proxy) | Reference dataset (public district statistics) |
| `farm_population_share` | hypothesis | Farm household population share (occupational noise proxy); removed by the VIF check (VIF > 10), so the principal model has 9 hypothesised characteristics | Reference dataset (public district statistics) |
| `diabetes_dx_rate` | hypothesis | Physician-diagnosed diabetes, adults 30+ | Community Health Survey (DT_DIA_DOCTOR) |
| `hypertension_dx_rate` | hypothesis | Physician-diagnosed hypertension, adults 30+ | Community Health Survey (DT_HYPER_DOCTOR) |
| `smoking_rate` | hypothesis | Current smoking rate | Community Health Survey (DT_H_SM) |
| `high_risk_drinking` | hypothesis | High-risk drinking rate | Community Health Survey (DT_117075_H_DR_HIGH_WH) |
| `tertiary_educated_share` | hypothesis | University-educated share | Population and housing census, interpolated between censuses |
| `basic_livelihood_rate` | hypothesis | Public assistance (basic livelihood security) recipient rate | Public assistance statistics |
| `clinics_per100k` | hypothesis | Clinics per 100 000 residents | Health-care institution statistics (DT_HIRA4B) |
| `walking_rate` | hypothesis | Walking practice rate | Community Health Survey (DT_H_EX_WALK) |
| `urban_population_share, physicians_per_1000, sex_ratio, fiscal_independence, pop80_share` | fixed adjustment | Urban-zone population share, physicians per 1000, sex ratio, fiscal independence, share aged 80+ | KOSIS e-local indicators (DT_1YL20421E, DT_1YL20981, DT_1YL20701, DT_1YL20891); resident registration statistics |
| `hit_and_run_rate, traffic_culture_index, fires_per_10000` | negative control | Hit-and-run accident rate, traffic culture index, fires per 10 000 | KOSIS e-local indicators (DT_1YL13901, DT_1YL20331, DT_1YL21081) |
| `living_alone_elderly, care_institutions_per100k, obesity_rate, screening_uptake, medical_aid1_per100k, moderate_pa_rate, public_sport_fac_per100k, village_sport_fac_per100k` | sensitivity only | Older single-person households, care institutions, obesity, screening uptake, medical aid type 1, moderate physical activity, public and village sports facilities | Reference dataset |

Sensitivity versions (`sets_HEAR_<version>.json`): `s577` queen contiguity graph, `s2` without the share aged 80+, `sc` crude expected counts, `y1317` 2013-2017, `x2011` without 2011, `pa` three sports indicators added as fixed adjustments.

## Environment variables

| Variable | Meaning |
|---|---|
| `ST_ROOT` | Working root holding `01_스크립트/`, `02_패널/` and `04_분석/`; the run scripts default to the repository root |
| `ST_KOSIS_RAW` | Folder of downloaded KOSIS JSON files (`<tblId>/<year>.json`) |
| `KOSIS_API_KEY` | The user's own KOSIS Open API key (download script only; no key is included) |
| `ST_DATA_ROOT` | Folder holding the district-year population panel `식중독최종.csv` (229 districts), read by the district key scripts; must be set because `40_region_crosswalk.py` and `50_build_master_panel.py` read it at import |
| `ST_REF_DATASET` | Path of the reference district-year dataset (SQLite file, opened read-only) |
| `ST_SHP` | District boundary shapefile (229 districts, 2024 boundaries); default `data/boundary/final.shp` |
| `ST_GRAPH` | Principal adjacency graph in INLA graph format (229 districts, 593 edges, boundary-file order) |
| `ST_VER`, `TAG` | Model version (`std3` or a sensitivity version) and outcome tag (`HEAR`), set by the run scripts |
| `NCO` | Comparison outcomes for `99S_prep.py` and the sensitivity suite (`VISN,DEP66`) |
| `SK_RSLOTS` | Number of concurrent R jobs in `rslot.sh` (default 3) |
| `ST_THREADS` | INLA threads per model (the run scripts use 1) |
| `ST_MV_DEFER`, `ST_MV_PARTS`, `ST_MV_RANGE` | `ST_MV_DEFER=1` postpones the 200-subset multiverse in `81_fit_inla_hear.R`; `ST_MV_PARTS=k` with `ST_MV_RANGE=a-b` runs it in k blocks that the main run then merges |
| `ST_MV_N`, `ST_SENS_LITE` | Multiverse size and a light mode used for the sensitivity versions (set in `run_hear_chain.sh`) |
| `EXG` | Group of additional analyses run by `88X_hear_extra.R` (`A`, `B`, `C`) |

To unpack the archive on macOS, use `ditto -x -k <zip> <folder>` or Python `zipfile`; the system `unzip` may fail on the Korean folder names.

## Reproduction order

Run from `ST_ROOT` after setting the environment variables above.

| Step | Script | Output |
|---|---|---|
| 0 | `00_선별/01_스크립트/kosis_fetch.py 350 DT_35007_N031 2010 2017`, `... DT_35007_N118 2011 2017`, `... DT_35007_N021 2011 2017` | KOSIS source tables (own API key in `KOSIS_API_KEY`) in `ST_KOSIS_RAW` |
| 1 | `01_스크립트/45_master_from_refdataset.py` | District-year master panel `02_패널/MASTER_시군구_연도_wide.parquet`, read from table `source_master_all_years` of `ST_REF_DATASET` (the same table that `50_build_master_panel.py` builds from source-specific wide files, which are not distributed) |
| 2 | `01_스크립트/99L_build_Estd_hear.py` (imports `40_region_crosswalk.py` and `50_build_master_panel.py`, which read `ST_DATA_ROOT` at import, so set it even though this step does not open the file) | Outcome counts (hearing impairment at age 66), offset (hearing test examinees) and sex-standardised expected counts `02_패널/HEAR_Estd3.csv`; checks in `04_분석/HEAR/gate/E/` |
| 3 | `00_선별/01_스크립트/99S_build_E.py`, then `99S_judgement_gate.py` and `99S_prep.py` | Screening-stage counts of the candidate outcomes, the judgement check, and the comparison-outcome panels (vision impairment `VISN`, depression screen positive `DEP66`) used by the sensitivity suite |
| 4 | `04_분석/HEAR/gate/code/06_village_corrections.py`, then `04_분석/HEAR/build_pool_hear.py` | Corrected village sports facility counts and the district-year covariate pool `02_패널/EXT_canonical_pool_HEAR.csv` |
| 5 | `04_분석/HEAR/make_pool_sets_hear.py` | Model settings `sets_HEAR_*.json` and hypothesis table, hashed (SHA-256) before the covariate models were fitted (the published `sets_HEAR_*.json` are the output of this step) |
| 6 | `ST_VER=std3 python3 01_스크립트/80_build_disease_panel_v.py HEAR` | Analytic panel `04_분석/HEAR/panel_HEAR_std3.csv` (imputation counts, VIF check) |
| 7 | `04_분석/HEAR/run_hear_chain.sh`, then `run_hear_chain_part2.sh` | Principal model, 200-subset multiverse, six likelihoods, period models, emerging hot spots, Knorr-Held models, Spatial+, sensitivity suite, six sensitivity versions, extra sensitivity analyses, robustness verdicts and `numbers_hear.json` |
| 8 | `cd 04_분석/HEAR/posthoc && python3 ph1_participation.py && Rscript ph1_fit.R` | Post-hoc check of the inverse public-assistance association against age-66 screening participation |

## Output map

Result tables are written to `04_분석/HEAR/results_<version>/` unless another folder is shown.

| Script | Output |
|---|---|
| `45_master_from_refdataset.py` | 02_패널/MASTER_시군구_연도_wide.parquet |
| `99L_build_Estd_hear.py` | 02_패널/HEAR_Estd3.csv; 04_분석/HEAR/gate/E/E_*_HEAR.csv |
| `99S_build_E.py / 99S_prep.py` | 00_선별/02_패널/<TAG>_Estd3n.csv; 02_패널/VISN_Estd.csv, DEP66_Estd.csv; 04_분석/VISN/panel_VISN.csv, 04_분석/DEP66/panel_DEP66.csv |
| `06_village_corrections.py / build_pool_hear.py` | 04_분석/HEAR/gate/tables/T07*.csv; 02_패널/EXT_canonical_pool_HEAR.csv |
| `make_pool_sets_hear.py` | 04_분석/HEAR/sets_HEAR_<version>.json, hypothesis_table_HEAR.csv, sets_HEAR_hash_before_fit.txt |
| `80_build_disease_panel_v.py` | 04_분석/HEAR/panel_HEAR_<version>.csv, panel_META_*, panel_INFO_*, config_* |
| `81_fit_inla_hear.R` | results_<version>/S1_likelihood.csv, S2 set comparison (HM_setcompare_*), S3_main_IRR.csv, S3_main_fit.csv, S3_negcontrol.csv, S6_spatial_RR.csv, S8_residual_moran.csv, S4_window_*.csv, S5_covid.csv (not applicable), S6_moran_year.csv, S7_multiverse_*.csv, S9_typeI_IRR.csv |
| `81R_hear_refit_lik.R` | S0_repro_meta.csv, S1b_refit_twice.csv, S1c_likelihood5.csv, S1c_likelihood5_coef.csv |
| `85 / 86 / 86b / 87` | S4b_window_*.csv; S11_ehsa*.csv, S11b_moran_yearly_EB.csv, S12*_persistence*.csv; S27_ehsa_mk_*.csv; S4c_window_grid_table.csv |
| `88g_sens_prep.py / 88g_sens_suite.R / 89g_sens_combine.py` | S41_*.csv |
| `88h_ppc_varpart.R` | S42_ppc.csv, S42_pit_hist.csv, S42_variance_partition.csv |
| `88k_struct_kh.R` | S43_part_<analysis>.csv, S43_sensitivity_*.csv, S50_*.csv |
| `88X_hear_extra.R` | S60_extra_*.csv |
| `90_hear_summary_numbers.py` | numbers_hear.json, results_std3/S90_robustness_verdict.csv, result_signature_HEAR.json |
| `ph1_participation.py / ph1_fit.R` | 04_분석/HEAR/posthoc/ph1_participation_panel.csv, ph1_corr.csv, ph1_fit_IRR.csv |

R jobs are wrapped in `rslot.sh` and run with one INLA thread (`ST_THREADS=1`) so that WAIC comparisons are reproducible.

## Software

R 4.6.0 with R-INLA 25.10.19, sf 1.1.1, spdep 1.4.2, jsonlite, Matrix, ggplot2 and dplyr; Python 3.9 with pandas 2.3, numpy 2.0, scipy, statsmodels, geopandas 1.0, pymannkendall, matplotlib, tabulate and pyarrow (`requirements.txt`). Newer INLA versions may shift DIC/WAIC by a few points without changing the rate ratios. The original run used the R session locale `ko_KR` (UTF-8, the default of the system the analysis was run on); another locale changes the sort order of Korean district names and can shift WAIC/DIC in the first decimal, so set `LANG=ko_KR.UTF-8` (or leave the system default) to reproduce the tables exactly.

## Licence

MIT (see `LICENSE`).
