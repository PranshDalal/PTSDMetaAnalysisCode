# Study 2: RoBMA-PSMA on sign-reversed effects (positive = benefit), one most-precise effect per trial,
# for all treatment-vs-control comparisons, inactive-control and active-control comparisons.
#   Rscript 07b_robma.R           (env: PTSD_DATA, PTSD_OUT2, ROBMA_SAMPLE, ROBMA_BURNIN)
suppressPackageStartupMessages({ library(RoBMA); library(dplyr); library(readr) })
DATA <- Sys.getenv("PTSD_DATA", "data/analytic_comparisons.csv"); OUT <- Sys.getenv("PTSD_OUT2", "output/study2")
S <- as.integer(Sys.getenv("ROBMA_SAMPLE", "1000")); B <- as.integer(Sys.getenv("ROBMA_BURNIN", "500"))
d <- read_csv(DATA, show_col_types = FALSE) %>%
  filter(analysis_population == "ITT", timepoint == "post", comparator_type %in% c("inactive", "active")) %>%
  mutate(yb = -g, se = sqrt(var_g))
one <- function(x) x %>% group_by(study_id) %>% slice_min(se, n = 1, with_ties = FALSE) %>% ungroup()
fmt <- function(x) sub("^-(0\\.0+)$", "\\1", formatC(x, format = "f", digits = 3))
col <- function(df, pat) df[[grep(pat, colnames(df), ignore.case = TRUE)[1]]]
tags <- list()
for (nm in c("all_excl_h2h", "inactive", "active")) {
  x <- one(if (nm == "all_excl_h2h") d else d[d$comparator_type == nm, ])
  t0 <- Sys.time()
  fit <- RoBMA(d = x$yb, se = x$se, model_type = "PSMA", chains = 4, sample = S, burnin = B,
               seed = 20260724, parallel = FALSE, silent = TRUE)
  s  <- summary(fit); sc <- summary(fit, conditional = TRUE)
  capture.output(print(s), print(sc), cat("\nk =", nrow(x), " runtime:", format(Sys.time() - t0), "\n"),
                 file = file.path(OUT, paste0("RoBMA_", nm, ".txt")))
  e  <- s$estimates["mu", , drop = FALSE]; ec <- sc$estimates_conditional["mu", , drop = FALSE]
  lo <- col(e, "0.025"); hi <- col(e, "0.975"); m <- col(e, "^Mean")
  loc <- col(ec, "0.025"); hic <- col(ec, "0.975"); mc <- col(ec, "^Mean")
  comp <- s$components; bf <- col(comp, "Inclusion BF|inclusion_BF")
  names(bf) <- rownames(comp)
  T <- toupper(nm)
  tags[[paste0("ROBMA_MU_", T)]]  <- sprintf("%s, 95%% CrI [%s, %s]", fmt(-m), fmt(-hi), fmt(-lo))
  tags[[paste0("ROBMA_MUC_", T)]] <- sprintf("%s, 95%% CrI [%s, %s]", fmt(-mc), fmt(-hic), fmt(-loc))
  pick <- function(p) { v <- bf[grep(p, names(bf), ignore.case = TRUE)][1]; if (v > 1000) "> 1,000" else formatC(v, format = "f", digits = 2) }
  tags[[paste0("ROBMA_BF_EFFECT_", T)]] <- pick("Effect"); tags[[paste0("ROBMA_BF_BIAS_", T)]] <- pick("Bias")
  tags[[paste0("ROBMA_BF_HET_", T)]] <- pick("Heterogeneity")
  cat(nm, "done:", tags[[paste0("ROBMA_MU_", T)]], "\n")
}
write_csv(data.frame(tag = names(tags), value = unlist(tags)), file.path(OUT, "placeholder_values_robma.csv"))
