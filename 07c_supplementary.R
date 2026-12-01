# Study 2 supplementary statistics: heterogeneity, low-RoB, deduplicated and zero-effect sensitivity rows,
# and the small-study (PET) slope after adjusting for comparator subtype and modality.
suppressPackageStartupMessages({ library(metafor); library(clubSandwich); library(dplyr); library(readr) })
DATA <- Sys.getenv("PTSD_DATA", "data/analytic_comparisons.csv"); OUT <- Sys.getenv("PTSD_OUT2", "output/study2")
d <- read_csv(DATA, show_col_types = FALSE) %>% filter(analysis_population == "ITT", timepoint == "post",
       comparator_type %in% c("inactive", "active", "head_to_head")) %>%
  mutate(comp = factor(comparator_type, levels = c("inactive", "active", "head_to_head")), sei = sqrt(var_g))
fit <- function(x, mods = ~ 1) rma.mv(g, var_g, mods = mods, random = ~ 1 | study_id / es_id, data = x, method = "REML", sparse = TRUE)
rr <- function(m, x, term) { ct <- coef_test(m, vcov = "CR2", cluster = x$study_id, test = "Satterthwaite")
  ci <- conf_int(m, vcov = "CR2", cluster = x$study_id); i <- which(rownames(m$b) == term)
  sprintf("%.3f [%.3f, %.3f]", ct$beta[i], ci$CI_L[i], ci$CI_U[i]) }
pv <- function(m, x, term) { ct <- coef_test(m, vcov = "CR2", cluster = x$study_id, test = "Satterthwaite"); p <- ct$p_Satt[rownames(m$b) == term]
  ifelse(p < .001, "< .001", sprintf("%.3f", p)) }
tags <- list()
# heterogeneity (multilevel I2, Cheung 2014)
m0 <- fit(d); W <- diag(1 / d$var_g); X <- model.matrix(m0); P <- W - W %*% X %*% solve(t(X) %*% W %*% X) %*% t(X) %*% W
I2 <- 100 * m0$sigma2 / (sum(m0$sigma2) + (m0$k - m0$p) / sum(diag(P)))
tags$Q_HET <- sprintf("Q(%d) = %.1f, p %s", m0$k - 1, m0$QE, ifelse(m0$QEp < .001, "< .001", sprintf("= %.3f", m0$QEp)))
tags$I2_TOTAL <- sprintf("%.1f%%", sum(I2)); tags$I2_BETWEEN <- sprintf("%.1f%%", I2[1]); tags$I2_WITHIN <- sprintf("%.1f%%", I2[2])
# unadjusted comparator contrasts (Table 2) and the complete-moderator-data row (Table 4)
mc <- fit(d, ~ comp)
tags$UNADJ_B_ACTIVE <- rr(mc, d, "compactive"); tags$UNADJ_B_H2H <- rr(mc, d, "comphead_to_head")
dmc <- d %>% filter(!is.na(military_pct), !is.na(rob_overall), !is.na(n_total), !is.na(pub_year))
m4 <- fit(dmc); m4c <- fit(dmc, ~ comp)
tags$COMPLETE_K <- nrow(dmc); tags$COMPLETE_S <- n_distinct(dmc$study_id)
tags$COMPLETE_G <- rr(m4, dmc, "intrcpt"); tags$COMPLETE_B <- rr(m4c, dmc, "compactive"); tags$COMPLETE_P <- pv(m4c, dmc, "compactive")
# low risk of bias
lr <- d %>% filter(rob_overall == "low")
m1 <- fit(lr); m1c <- fit(lr, ~ comp)
tags$LOWROB_K <- nrow(lr); tags$LOWROB_S <- n_distinct(lr$study_id)
tags$LOWROB_G <- rr(m1, lr, "intrcpt"); tags$LOWROB_B <- rr(m1c, lr, "compactive"); tags$LOWROB_P <- pv(m1c, lr, "compactive")
# shared-control deduplicated: keep one comparison per (study, control arm, scale), the first treatment arm
dd <- d %>% group_by(study_id, arm2_id, outcome_scale) %>% slice(1) %>% ungroup()
m2 <- fit(dd); m2c <- fit(dd, ~ comp)
tags$DEDUP_K <- nrow(dd); tags$DEDUP_S <- n_distinct(dd$study_id)
tags$DEDUP_G <- rr(m2, dd, "intrcpt"); tags$DEDUP_B <- rr(m2c, dd, "compactive"); tags$DEDUP_P <- pv(m2c, dd, "compactive")
# excluding trials with two or more comparisons all recorded as exactly g = 0 (Buhmann 2016: six comparisons, likely
# zeros entered for "no difference reported" rather than estimated effects)
zs <- d %>% group_by(study_id) %>% filter(n() >= 2, all(g == 0)) %>% pull(study_id) %>% unique()
dz <- d %>% filter(!study_id %in% zs)
m3 <- fit(dz); m3c <- fit(dz, ~ comp)
tags$ZERO_TRIALS <- paste(zs, collapse = ", "); tags$ZERO_K <- nrow(dz); tags$ZERO_S <- n_distinct(dz$study_id)
tags$ZERO_G <- rr(m3, dz, "intrcpt"); tags$ZERO_B <- rr(m3c, dz, "compactive"); tags$ZERO_P <- pv(m3c, dz, "compactive")
# small-study slope (benefit scale) after adjusting for comparator subtype and modality, treatment-vs-control only
tc <- d %>% filter(comp != "head_to_head") %>% mutate(yb = -g,
  # same subtype rules as the inactive split in 07_study2_meta_analysis.R (Table 2)
  sub = case_when(comp == "active" ~ "active",
                  grepl("wait|no.treat|delayed", comparator_detail, ignore.case = TRUE) ~ "waitlist",
                  grepl("placebo", comparator_detail, ignore.case = TRUE) ~ "placebo",
                  grepl("usual|TAU|standard", comparator_detail, ignore.case = TRUE) ~ "TAU",
                  TRUE ~ "other_inactive"))
pet0 <- rma.mv(yb, var_g, mods = ~ sei, random = ~ 1 | study_id / es_id, data = tc, method = "REML", sparse = TRUE)
pet1 <- rma.mv(yb, var_g, mods = ~ sei + sub + treatment_modality, random = ~ 1 | study_id / es_id, data = tc, method = "REML", sparse = TRUE)
tags$PET_SLOPE_UNADJ <- rr(pet0, tc, "sei"); tags$PET_SLOPE_ADJ <- rr(pet1, tc, "sei"); tags$PET_SLOPE_ADJ_P <- pv(pet1, tc, "sei")
# comparator subtype mix by sample size tertile (do small trials use waitlist more?)
tc$n_tert <- cut(tc$n_total, quantile(tc$n_total, c(0, 1/3, 2/3, 1), na.rm = TRUE), include.lowest = TRUE, labels = c("small", "medium", "large"))
mix <- round(100 * prop.table(table(tc$n_tert, tc$sub), 1), 1); write.csv(mix, file.path(OUT, "Table_S_comparator_by_size_tertile.csv"))
tags$WAITLIST_SMALL_PCT <- sprintf("%.0f%%", mix["small", "waitlist"]); tags$WAITLIST_LARGE_PCT <- sprintf("%.0f%%", mix["large", "waitlist"])
write_csv(data.frame(tag = names(tags), value = unlist(tags)), file.path(OUT, "placeholder_values_supp.csv"))
print(unlist(tags))
