# Comparator Type Is the Largest Identifiable Source of Heterogeneity in PTSD Treatment Trials: Topological, Network, Machine-Learning and Meta-Analytic Evidence from 345 Randomized Trials: code and data

This repository reproduces every number, table and figure in "Comparator Type Is the Largest Identifiable Source of Heterogeneity in PTSD Treatment Trials: Topological, Network, Machine-Learning and Meta-Analytic Evidence from 345 Randomized Trials" (Dalal, Mazin, Patel, Nallamilli, Bhaskar and Jahanikia). Study 1 is exploratory and maps heterogeneity across trials with network analysis, Mapper and persistent homology, trial-grouped machine learning and a mediation SEM. Study 2 is a three-level meta-analysis of comparator type with publication-bias adjustment.

## Data

The source is the PTSD Trials Standardized Data Repository maintained by the U.S. Department of Veterans Affairs National Center for PTSD (https://ptsd-va.data.socrata.com), release updated November 5–6, 2026. `data/raw/` holds the three tables: PTSD Continuous Outcomes Between Arms (udp2-wgg5), Study Interventions (jckr-i5ky) and Sample Characteristics (yd5e-48pf). `01_build_dataset.py` applies the selection rules described in its docstring and in Section 2.1 of the manuscript, writes the analytic file `data/analytic_comparisons.csv` (564 effect sizes from 345 trials; columns in `schema.md`) and the missing-data cross-tabulations `data/missing_crosstabs.json`, which also holds the flow counts for Figure 1.

## Requirements

Python 3.10 or later with `pandas numpy scipy scikit-learn matplotlib networkx kmapper ripser persim adjustText`. R 4.3 or later with `metafor clubSandwich lavaan dplyr readr jsonlite RoBMA`; RoBMA needs JAGS 4 (https://mcmc-jags.sourceforge.io). The reported results used RoBMA 3.1.0, BayesTools 0.2.17, runjags 2.2.2-1.1 and rjags 4-15 with JAGS 4.3.2; `output/study2/sessionInfo.txt` lists the other R package versions. Building the documents additionally needs Node.js with the `docx` package and LibreOffice.

## Running

`bash run_all.sh` runs everything in order and writes all results to `output/` (about 25 minutes, most of it RoBMA). Random seeds are fixed, so results are identical across runs on the same package versions. `bash manuscript/make_manuscript.sh` then builds the manuscript and supplementary material from `manuscript/manuscript.txt` and the outputs.

## Scripts

| script | what it does | manuscript |
|---|---|---|
| 01_build_dataset.py | repository tables → `data/analytic_comparisons.csv` and `data/missing_crosstabs.json` | Section 2.1, Figure 1 |
| s1_common.py | shared Study 1 helpers: trial × comparator units, feature matrix | Section 2.2.1 |
| 02_study1_landscape.py | trial descriptives, comparator associations, Spearman correlation structure | Table 1, Section 3.1, Figure S1 data |
| 03_study1_network.py | evidence network, centrality, Louvain communities vs degree-preserving null | Section 3.2.1, Figure 2 |
| 04_study1_tda.py | Mapper permutation tests over 12 cover settings; persistent homology vs column-shuffled null | Section 3.2.2, Figure 3, Figure S2, Tables S3–S4 |
| 05_study1_ml.py | ridge, random forest and gradient boosting with trial-grouped CV; label-permutation check; held-out permutation importance | Section 3.2.3, Table S5 |
| 06_study1_sem_interactions.R | lavaan mediation SEM; comparator × modality / military / decade meta-regressions | Section 3.2.4, Tables S6–S7 |
| 07_study2_meta_analysis.R | three-level CR2 models, inactive subtypes, multivariable model, modality strata, vcalc, scale hierarchy, PET-PEESE, selection model | Sections 3.3–3.6, Tables 2–5, S8, S10, S12 |
| 07c_supplementary.R | multilevel I², unadjusted contrasts, sensitivity rows (low risk of bias, complete moderators, shared-control deduplicated, Buhmann 2016 excluded), adjusted PET slope, comparator mix by trial size | Sections 3.3, 3.5, 3.6, Tables 2 and 4, Table S11 |
| 09_missing_data_comparison.py | comparisons with vs without usable effect sizes | Section 3.1, Table S9 |
| 07b_robma.R | RoBMA-PSMA by comparator category | Section 3.6, Table 5 |
| 10_publication_figures.py | draws Figures 1, 4, 5, 6 and S1 from the outputs | Figures |
| 08_fill_placeholders.py | collects computed values; inserts the RoBMA results into the manuscript | — |
| manuscript/ | manuscript text, supplement generator and document builder | — |
