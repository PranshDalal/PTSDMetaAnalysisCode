# Analytic file: data/analytic_comparisons.csv

Written by `01_build_dataset.py` from the three repository tables in `data/raw/`; read by every analysis script.
One row per between-arm effect size (ITT, post-treatment). 564 rows, 345 trials.

| column | type | meaning |
|---|---|---|
| study_id | str | trial identifier (repository study ID) |
| es_id | int | unique row id |
| g | float | Hedges' g (repository EPC), **negative = favors arm 1 (the treatment)** |
| var_g | float | sampling variance of g (SE²) |
| comparator_type | str | `inactive`, `active` or `head_to_head` (repository arm coding) |
| comparator_detail | str | standardized name of arm 2 (waitlist, placebo, treatment as usual, …) |
| treatment_modality | str | modality of arm 1: psychotherapy, pharmacotherapy, CIH, combined, other |
| trt_label, ctl_label | str | standardized names of arm 1 and arm 2 (network nodes) |
| arm1_id, arm2_id | str | arm identifiers (shared-control detection) |
| n_arm1, n_arm2, n_total | int | randomized sample sizes |
| outcome_scale | str | CAPS, PCL, IES, … |
| analysis_population | str | `ITT` |
| timepoint | str | `post` |
| format | str | individual, group, mixed, couple |
| duration_weeks | float | planned treatment duration (leading number of the repository text) |
| pub_year | int | publication year |
| military_pct | float | 1 = veteran or active duty, 0 = community, 0.5 = mixed |
| age_mean | float | mean age |
| female_pct | float 0–1 | proportion female |
| trauma_type | str | repository trauma category |
| rob_overall | str | `low`, `some concerns`, `high` (Cochrane RoB 2, overall) |
