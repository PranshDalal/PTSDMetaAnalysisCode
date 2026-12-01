# =============================================================================
# Study 1e: structural equation model (path analysis) and interaction meta-regression
#   Rscript 06_study1_sem_interactions.R
#
# SEM question: how much of the apparent difference between treatment modalities
# in measured effect size runs through comparator choice?  Modality, military
# sample and publication decade -> active (vs inactive) comparator -> Hedges' g,
# with direct paths and risk-of-bias / sample-size covariates on g.
# Unit = trial x comparator category (output/study1/units.csv from script 02).
# Estimated with lavaan, MLR, random-effects weights 1/(v + tau^2) as sampling
# weights, and standard errors clustered by trial. The comparator mediator is
# binary and treated as a linear probability outcome (exploratory).
#
# Interaction question: does the comparator gap differ by modality, military
# sample, or publication decade? Three-level metafor models on the comparison-
# level primary corpus (head-to-head excluded), CR2 robust Wald tests, Holm-
# adjusted across the three interaction tests.
# =============================================================================
suppressPackageStartupMessages({ library(lavaan); library(metafor); library(clubSandwich)
  library(dplyr); library(readr); library(jsonlite) })
DATA <- Sys.getenv("PTSD_DATA", "data/analytic_comparisons.csv")
OUT  <- Sys.getenv("PTSD_OUT", "output/study1")
dir.create(OUT, showWarnings = FALSE, recursive = TRUE)
tags <- list()
`%||%` <- function(a, b) if (length(a)) a else b

# ---------------------------------------------------------------- SEM ------
u <- read_csv(file.path(OUT, "units.csv"), show_col_types = FALSE) %>%
  mutate(rob_high = as.numeric(rob_overall == "high"),
         year_c = (pub_year - 2010) / 10, logn_c = log_n - mean(log_n, na.rm = TRUE),
         active = active_comparator) %>%
  filter(!is.na(military_pct), !is.na(rob_high), !is.na(year_c), !is.na(logn_c), !is.na(treatment_modality))
# modality dummies: reference = most common modality; others need >= 5 units
mt <- sort(table(u$treatment_modality), decreasing = TRUE)
ref_mod <- names(mt)[1]; dums <- names(mt)[-1][mt[-1] >= 5]
dn <- make.names(paste0("mod_", dums))
for (i in seq_along(dums)) u[[dn[i]]] <- as.numeric(u$treatment_modality == dums[i])
u <- u %>% filter(treatment_modality %in% c(ref_mod, dums))
fe  <- rma(g, var_g, data = u, method = "DL")
u$w <- 1 / (u$var_g + fe$tau2); u$w <- u$w / mean(u$w)
a_terms <- paste0("a", seq_along(dn), "*", dn); c_terms <- paste0("c", seq_along(dn), "*", dn)
sem_model <- paste0(
  "active ~ ", paste(c(a_terms, "am*military_pct", "ay*year_c"), collapse = " + "), "\n",
  "g ~ ", paste(c(c_terms, "cm*military_pct", "cy*year_c", "b*active", "rob_high", "logn_c"), collapse = " + "), "\n",
  paste0("ind_", seq_along(dn), " := a", seq_along(dn), "*b\n", "tot_", seq_along(dn), " := c", seq_along(dn), " + a", seq_along(dn), "*b\n", collapse = ""),
  "ind_military := am*b\nind_year := ay*b\n")
tags$S1_SEM_REF <- ref_mod; tags$S1_SEM_CONTRASTS <- paste(dums, collapse = ", ")
multi <- any(table(u$study_id) > 1)   # lavaan needs >= 1 cluster with > 1 unit
fit <- if (multi) sem(sem_model, data = u, estimator = "MLR", sampling.weights = "w", cluster = "study_id") else
  sem(sem_model, data = u, estimator = "MLR", sampling.weights = "w")
pe  <- parameterEstimates(fit, standardized = TRUE)
write_csv(pe, file.path(OUT, "S1e_sem_parameters.csv"))
fm <- fitMeasures(fit, c("chisq.scaled", "df", "pvalue.scaled", "cfi.robust", "tli.robust",
                         "rmsea.robust", "srmr"))
write_csv(data.frame(measure = names(fm), value = as.numeric(fm)), file.path(OUT, "S1e_sem_fit.csv"))
g1 <- function(lbl) { r <- pe[pe$label == lbl, ][1, ]
  sprintf("%.3f [%.3f, %.3f], p %s", r$est, r$ci.lower, r$ci.upper,
          ifelse(r$pvalue < .001, "< .001", sprintf("= %.3f", r$pvalue))) }
tags$S1_SEM_N    <- sprintf("%d units from %d trials", nrow(u), n_distinct(u$study_id))
tags$S1_SEM_FIT  <- sprintf("robust CFI = %.3f, TLI = %.3f, RMSEA = %.3f, SRMR = %.3f (df = %d)",
                            fm["cfi.robust"], fm["tli.robust"], fm["rmsea.robust"], fm["srmr"], as.integer(fm["df"]))
tags$S1_SEM_B <- g1("b"); tags$S1_SEM_IND_MILITARY <- g1("ind_military")
if (length(dn)) {
  # report the contrast for pharmacotherapy if present, otherwise the first modality contrast
  j <- if (any(grepl("pharm", dums, ignore.case = TRUE))) which(grepl("pharm", dums, ignore.case = TRUE))[1] else 1
  tags$S1_SEM_CONTRAST <- sprintf("%s vs %s", dums[j], ref_mod)
  tags$S1_SEM_A1 <- g1(paste0("a", j)); tags$S1_SEM_C1 <- g1(paste0("c", j))
  tags$S1_SEM_IND <- g1(paste0("ind_", j)); tags$S1_SEM_TOT <- g1(paste0("tot_", j))
}
if (length(dn)) {
  ind <- pe$est[pe$label == paste0("ind_", j)][1]; dir <- pe$est[pe$label == paste0("c", j)][1]
  tags$S1_SEM_PROP <- if (sign(ind) == sign(dir)) sprintf("%.2f", ind / (ind + dir)) else
    "not interpretable (direct and indirect effects have opposite signs)"
}

# --------------------------------------------------- interaction models ----
d <- read_csv(DATA, show_col_types = FALSE) %>%
  filter(analysis_population == "ITT", timepoint == "post", comparator_type %in% c("inactive", "active")) %>%
  mutate(comp = factor(comparator_type, levels = c("inactive", "active")),
         year_c = (pub_year - 2010) / 10)
# keep modalities with >= 5 trials in BOTH comparator categories
ok <- d %>% group_by(treatment_modality, comp) %>% summarise(s = n_distinct(study_id), .groups = "drop") %>%
  group_by(treatment_modality) %>% filter(n() == 2, all(s >= 5)) %>% pull(treatment_modality) %>% unique()
fitI <- function(data, form, pattern) {
  m <- rma.mv(g, var_g, mods = form, random = ~ 1 | study_id / es_id, data = data, method = "REML", sparse = TRUE)
  idx <- grep(pattern, rownames(m$b))
  w <- Wald_test(m, constraints = constrain_zero(idx), vcov = "CR2", cluster = data$study_id, test = "HTZ")
  ct <- coef_test(m, vcov = "CR2", cluster = data$study_id, test = "Satterthwaite")
  list(F = w$Fstat, df1 = w$df_num, df2 = w$df_denom, p = w$p_val, coefs = as.data.frame(ct), k = nrow(data),
       s = n_distinct(data$study_id))
}
dm <- if (length(ok) >= 2) d %>% filter(treatment_modality %in% ok) %>% mutate(treatment_modality = relevel(factor(treatment_modality), ref = if ("psychotherapy" %in% ok) "psychotherapy" else ok[1])) else NULL
safe <- function(expr) tryCatch(expr, error = function(e) { message("interaction skipped: ", conditionMessage(e)); NULL })
I <- list(
  modality = if (length(ok) >= 2) safe(fitI(dm, ~ comp * treatment_modality, ":")) else NULL,
  military = safe(fitI(d %>% filter(!is.na(military_pct)), ~ comp * military_pct, ":")),
  decade   = safe(fitI(d %>% filter(!is.na(year_c)), ~ comp * year_c, ":")))
I <- I[!sapply(I, is.null)]
if (!length(I)) { pr <- numeric(0) } else pr <- sapply(I, `[[`, "p")
padj <- p.adjust(pr, "holm")
if (length(I)) {
itab <- data.frame(interaction = names(I), k = sapply(I, `[[`, "k"), trials = sapply(I, `[[`, "s"),
                   F = sapply(I, `[[`, "F"), df1 = sapply(I, `[[`, "df1"), df2 = sapply(I, `[[`, "df2"),
                   p = pr, p_holm = padj)
write_csv(itab, file.path(OUT, "S1e_interaction_tests.csv"))
for (nm in names(I)) write_csv(cbind(term = rownames(I[[nm]]$coefs), I[[nm]]$coefs),
                               file.path(OUT, paste0("S1e_interaction_coefs_", nm, ".csv")))
for (i in seq_len(nrow(itab))) tags[[paste0("S1_INT_", toupper(itab$interaction[i]))]] <-
  sprintf("F(%d, %.1f) = %.2f, p = %.3f, Holm-adjusted p = %.3f", itab$df1[i], itab$df2[i], itab$F[i], itab$p[i], itab$p_holm[i])
print(itab)
}
tags$S1_INT_MODALITIES <- if (length(ok)) paste(ok, collapse = ", ") else "none (too few trials per cell)"

old <- if (file.exists(file.path(OUT, "placeholder_values_study1.json"))) fromJSON(file.path(OUT, "placeholder_values_study1.json")) else list()
write_json(modifyList(old, tags), file.path(OUT, "placeholder_values_study1.json"), auto_unbox = TRUE, pretty = TRUE)
cat("06 done\n"); print(fm)
