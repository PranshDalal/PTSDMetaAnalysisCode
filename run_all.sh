#!/usr/bin/env bash
# Reproduces every number, table and figure in the manuscript from the repository extract.
#   bash run_all.sh                    (RoBMA at 1,000 samples per chain, as reported)
#   ROBMA_SAMPLE=15000 bash run_all.sh (longer confirmation run)
# Then build the documents with: bash manuscript/make_manuscript.sh
set -euo pipefail
cd "$(dirname "$0")"
python3 01_build_dataset.py              # data/raw/ -> data/analytic_comparisons.csv (564 ES, 345 trials)
# Study 1
python3 02_study1_landscape.py           # descriptives, comparator associations, correlation structure
python3 03_study1_network.py             # evidence network, centrality, Louvain vs null (Figure 2)
python3 04_study1_tda.py                 # Mapper grid + persistent homology (Figure 3, Figure S2)
python3 05_study1_ml.py                  # trial-grouped cross-validated prediction
Rscript 06_study1_sem_interactions.R     # mediation SEM + interaction meta-regressions
# Study 2
Rscript 07_study2_meta_analysis.R        # three-level models, sensitivity, PET-PEESE, selection model
Rscript 07c_supplementary.R              # heterogeneity, low-RoB / dedup rows, adjusted PET slope, size tertiles
python3 09_missing_data_comparison.py    # comparisons with vs without usable effect sizes
Rscript 07b_robma.R                      # RoBMA-PSMA (about 20 min on 2 cores)
# Figures and collected values
python3 10_publication_figures.py        # Figures 1, 4, 5, 6 and S1
python3 08_fill_placeholders.py          # output/placeholder_values_ALL.csv
echo "Pipeline complete."
