# =============================================================================
# 07_study2_meta_analysis.R  (Study 2; reads data/analytic_comparisons.csv, see schema.md)
# Three-level meta-analysis of comparator type, inactive-control subtypes, multivariable
# meta-regression, comparator effects within modality, vcalc sensitivity, one-scale
# hierarchy, PET-PEESE and the three-parameter selection model by comparator category.
# RoBMA is run separately by 07b_robma.R; figures are drawn by 10_publication_figures.py.
#
#   Rscript 07_study2_meta_analysis.R        outputs -> output/study2/
#
# Sign convention: NEGATIVE g favors the treatment. metafor::selmodel() (alternative =
# "greater") and RoBMA assume that selection favors POSITIVE effects, so every bias model
# is fit to yi_b = -yi (positive = benefit) and back-transformed for reporting. A fit on the
# original coding is saved as 3PSM_negative_coding_check.csv to show what misspecification
# does (Section 2.3.4).
# =============================================================================

suppressPackageStartupMessages({
  library(metafor)
  library(clubSandwich)
  library(dplyr)
  library(readr)
})
set.seed(20260724)

# ---------------------------------------------------------------- CONFIG ----
CFG <- list(
  analytic_file   = Sys.getenv("PTSD_DATA", "data/analytic_comparisons.csv"),  # canonical schema (schema.md)
  out_dir         = Sys.getenv("PTSD_OUT2", "output/study2"),
  col = list(
    study     = "study_id",
    es        = "es_id",            # unique row id
    yi        = "g",                # Hedges' g, NEGATIVE = favours treatment
    vi        = "var_g",            # sampling variance (or give sei below)
    sei       = NA,                 # set to column name if only SE is stored
    comp      = "comparator_type",  # inactive / active / head_to_head (control_control -> NA)
    comp_det  = "comparator_detail",# e.g. waitlist, TAU, pill placebo, attention control ...
    modality  = "treatment_modality", # psychotherapy / pharmacotherapy / CIH / other ...
    rob       = "rob_overall",      # low / some concerns / high
    n_total   = "n_total",
    n_trt     = "n_arm1",
    n_ctl     = "n_arm2",
    year      = "pub_year",
    ctl_arm   = "arm2_id",          # arm identifier of the comparator arm (shared-control detection)
    trt_arm   = "arm1_id",
    scale     = "outcome_scale",
    pop       = "analysis_population", # ITT / completer
    timepoint = "timepoint"            # post-treatment flag/label
  ),
  comp_levels  = c(inactive = "inactive", active = "active", head_to_head = "head_to_head"),
  itt_value    = "ITT",
  post_value   = "post",
  scale_order  = c("CAPS", "PCL", "PSS-I", "IES", "PDS", "HTQ"),  # pre-specified hierarchy
  rho_scales   = c(0.3, 0.5, 0.8)  # assumed correlation between scales within a comparison
)
dir.create(CFG$out_dir, showWarnings = FALSE, recursive = TRUE)
C <- CFG$col

PH <- list()   # placeholder registry: tag -> value
ph <- function(tag, value) { PH[[tag]] <<- value; invisible(value) }
fmt <- function(x, d = 3) formatC(x, format = "f", digits = d)
fmt_ci <- function(est, lo, hi, d = 3) sprintf("%s [%s, %s]", fmt(est, d), fmt(lo, d), fmt(hi, d))
fmt_p <- function(p) ifelse(p < .001, "< .001", sprintf("= %s", sub("^0", "", fmt(p, 3))))

# ---------------------------------------------------------- LOAD + PREP ----
raw <- read_csv(CFG$analytic_file, show_col_types = FALSE)
d <- raw %>%
  transmute(
    study = .data[[C$study]],
    es    = .data[[C$es]],
    yi    = .data[[C$yi]],
    vi    = if (!is.na(C$sei)) .data[[C$sei]]^2 else .data[[C$vi]],
    comp  = factor(.data[[C$comp]], levels = unname(CFG$comp_levels),
                   labels = names(CFG$comp_levels)),
    comp_det = .data[[C$comp_det]],
    modality = .data[[C$modality]],
    rob   = .data[[C$rob]],
    n_total = .data[[C$n_total]],
    n_trt = .data[[C$n_trt]], n_ctl = .data[[C$n_ctl]],
    year  = .data[[C$year]],
    trt_arm = .data[[C$trt_arm]], ctl_arm = .data[[C$ctl_arm]],
    scale = .data[[C$scale]],
    pop   = .data[[C$pop]],
    timepoint = .data[[C$timepoint]],
    military = if ("military_pct" %in% names(raw)) .data[["military_pct"]] else NA_real_
  ) %>%
  mutate(sei = sqrt(vi))

# Primary corpus: ITT, post-treatment, no control-vs-control rows
dc <- d %>% filter(pop == CFG$itt_value, timepoint == CFG$post_value, !is.na(comp)) %>% droplevels()
cat("Primary corpus: k =", nrow(dc), "; studies =", n_distinct(dc$study), "\n")
ph("K_PRIMARY", nrow(dc)); ph("S_PRIMARY", n_distinct(dc$study))

fit3 <- function(data, mods = ~ 1, V = NULL) {
  V <- if (is.null(V)) data$vi else V
  m <- rma.mv(yi, V, mods = mods, random = ~ 1 | study / es, data = data,
              method = "REML", sparse = TRUE)
  rob <- coef_test(m, vcov = "CR2", cluster = data$study, test = "Satterthwaite")
  list(model = m, robust = rob,
       ci = conf_int(m, vcov = "CR2", cluster = data$study))
}
robust_row <- function(f, term) {
  r  <- as.data.frame(f$robust); ci <- as.data.frame(f$ci)
  i  <- which(rownames(f$model$b) == term)
  data.frame(term = term, est = r$beta[i], lo = ci$CI_L[i], hi = ci$CI_U[i],
             df = r$df_Satt[i], p = r$p_Satt[i])
}

# ------------------------------------------------------ 1. PRIMARY MODEL ----
f0 <- fit3(dc)
r0 <- robust_row(f0, "intrcpt")
ph("G_OVERALL", fmt_ci(r0$est, r0$lo, r0$hi))
cat("Primary pooled g:", fmt_ci(r0$est, r0$lo, r0$hi), "\n")

# ------------------------------- 2. POOLED ESTIMATES BY COMPARATOR TYPE ----
# Head-to-head rows: the sign reflects arm order, so report the share negative and mean |g|
h2h <- dc %>% filter(comp == "head_to_head")
h2h_check <- data.frame(
  k = nrow(h2h), studies = n_distinct(h2h$study),
  prop_negative = mean(h2h$yi < 0), mean_abs_g = mean(abs(h2h$yi)))
write_csv(h2h_check, file.path(CFG$out_dir, "head_to_head_direction_check.csv"))
ph("H2H_ABS_G", fmt(h2h_check$mean_abs_g)); ph("H2H_PROP_NEG", sprintf("%.0f%%", 100 * h2h_check$prop_negative))

fcat <- fit3(dc, mods = ~ 0 + comp)
cat_tab <- bind_rows(lapply(rownames(fcat$model$b), function(t) robust_row(fcat, t))) %>%
  mutate(category = sub("^comp", "", term)) %>%
  left_join(dc %>% group_by(category = as.character(comp)) %>%
              summarise(k = n(), studies = n_distinct(study)), by = "category")
write_csv(cat_tab, file.path(CFG$out_dir, "Table1_category_specific_estimates.csv"))
for (cc in cat_tab$category) {
  r <- cat_tab[cat_tab$category == cc, ]
  ph(paste0("G_", toupper(cc)), fmt_ci(r$est, r$lo, r$hi))
  ph(paste0("K_", toupper(cc)), r$k); ph(paste0("S_", toupper(cc)), r$studies)
}

# Contrast model (reference = inactive), omnibus robust Wald test
fcon <- fit3(dc, mods = ~ comp)
w_con <- Wald_test(fcon$model, constraints = constrain_zero(2:nrow(fcon$model$b)), vcov = "CR2",
                   cluster = dc$study, test = "HTZ")
ph("F_COMP", sprintf("F(%d, %.1f) = %.1f, p %s", w_con$df_num, w_con$df_denom, w_con$Fstat, fmt_p(w_con$p_val)))

# ---------------------------------------------- 3. INACTIVE SUBTYPES -------
dc <- dc %>% mutate(comp4 = case_when(
  comp != "inactive" ~ as.character(comp),
  grepl("wait|no.treat|delayed", comp_det, ignore.case = TRUE) ~ "waitlist_none",
  grepl("placebo", comp_det, ignore.case = TRUE)               ~ "pill_placebo",
  grepl("usual|TAU|standard", comp_det, ignore.case = TRUE)    ~ "TAU",
  TRUE ~ "other_inactive"))
dc$comp4 <- factor(dc$comp4, levels = c("waitlist_none", "pill_placebo", "TAU",
                                        "other_inactive", "active", "head_to_head"))
dc4 <- dc %>% filter(!is.na(comp4)) %>% droplevels()
f4 <- fit3(dc4, mods = ~ 0 + comp4)
tab4 <- bind_rows(lapply(rownames(f4$model$b), function(t) robust_row(f4, t))) %>%
  mutate(category = sub("^comp4", "", term)) %>%
  left_join(dc4 %>% group_by(category = as.character(comp4)) %>%
              summarise(k = n(), studies = n_distinct(study)), by = "category")
write_csv(tab4, file.path(CFG$out_dir, "Table_S_inactive_split.csv"))
for (i in seq_len(nrow(tab4))) {
  tg <- toupper(tab4$category[i])
  ph(paste0("G4_", tg), fmt_ci(tab4$est[i], tab4$lo[i], tab4$hi[i])); ph(paste0("K4_", tg), tab4$k[i]); ph(paste0("S4_", tg), tab4$studies[i])
}
# cross-tab: which modalities use which inactive control (placebo ~ pharmacotherapy?)
write_csv(as.data.frame.matrix(table(dc4$comp4, dc4$modality)),
          file.path(CFG$out_dir, "Table_S_comparator_by_modality_counts.csv"))

# ------------------------------------- 4. MULTIVARIABLE META-REGRESSION ----
dm <- dc %>%
  mutate(logN = log(n_total), year_c = (year - 2010) / 10,
         rob = relevel(factor(rob), ref = "low"),
         modality = { f <- factor(modality); if ("psychotherapy" %in% levels(f)) relevel(f, ref = "psychotherapy") else f }) %>%
  filter(!is.na(logN), !is.na(year_c), !is.na(rob), !is.na(modality), !is.na(military)) %>%
  droplevels()
ph("K_MULTI", nrow(dm)); ph("S_MULTI", n_distinct(dm$study))
f_multi <- fit3(dm, mods = ~ comp + modality + rob + logN + year_c + military)  # military sample added on the basis of Study 1
multi_tab <- bind_rows(lapply(rownames(f_multi$model$b), function(t) robust_row(f_multi, t)))
write_csv(multi_tab, file.path(CFG$out_dir, "Table3_multivariable_metaregression.csv"))
for (i in seq_len(nrow(multi_tab))) {
  tg <- toupper(gsub("[^A-Za-z0-9]", "", multi_tab$term[i]))
  ph(paste0("MV_", tg), fmt_ci(multi_tab$est[i], multi_tab$lo[i], multi_tab$hi[i])); ph(paste0("MVP_", tg), fmt_p(multi_tab$p[i]))
}
ia <- which(rownames(f_multi$model$b) == "compactive")
r_adj <- robust_row(f_multi, "compactive")
ph("B_ACTIVE_ADJ", fmt_ci(r_adj$est, r_adj$lo, r_adj$hi)); ph("P_ACTIVE_ADJ", fmt_p(r_adj$p))
wt <- function(f, pattern, data) {
  idx <- grep(pattern, rownames(f$model$b))
  w <- Wald_test(f$model, constraints = constrain_zero(idx), vcov = "CR2",
                 cluster = data$study, test = "HTZ")
  sprintf("F(%d, %.1f) = %.2f, p %s", w$df_num, w$df_denom, w$Fstat, fmt_p(w$p_val))
}
ph("F_COMP_ADJ", wt(f_multi, "^comp", dm))
ph("F_MOD_ADJ",  wt(f_multi, "^modality", dm))
ph("F_ROB_ADJ",  wt(f_multi, "^rob", dm))
# Variance explained by each block (pseudo-R2 on summed variance components)
s2tot <- function(m) sum(m$sigma2)
f_null_m <- fit3(dm)$model
pseudoR2 <- function(form) {
  m <- rma.mv(yi, vi, mods = form, random = ~ 1 | study / es, data = dm, method = "REML", sparse = TRUE)
  max(0, 1 - s2tot(m) / s2tot(f_null_m))
}
r2 <- data.frame(block = c("comparator", "modality", "risk_of_bias", "full_model"),
                 pseudoR2 = c(pseudoR2(~ comp), pseudoR2(~ modality), pseudoR2(~ rob),
                              pseudoR2(~ comp + modality + rob + logN + year_c + military)))
write_csv(r2, file.path(CFG$out_dir, "Table_S_pseudoR2_by_block.csv"))
ph("R2_COMP", fmt(r2$pseudoR2[1], 2)); ph("R2_MOD", fmt(r2$pseudoR2[2], 2))

# ------------------------------------ 5. COMPARATOR EFFECT WITHIN MODALITY --
strat <- dc %>% filter(!is.na(modality)) %>% group_by(modality) %>%
  filter(n_distinct(study) >= 10) %>% group_split()
strat_tab <- bind_rows(lapply(strat, function(s) {
  s <- droplevels(s); out <- NULL
  for (cc in levels(s$comp)) {
    ss <- s[s$comp == cc, ]
    if (n_distinct(ss$study) < 5) next
    f <- fit3(ss); r <- robust_row(f, "intrcpt")
    out <- rbind(out, data.frame(modality = s$modality[1], comparator = cc, k = nrow(ss),
                                 studies = n_distinct(ss$study), est = r$est, lo = r$lo, hi = r$hi))
  }
  out
}))
write_csv(strat_tab, file.path(CFG$out_dir, "Table2_modality_by_comparator.csv"))

# ------------------------------- 6. SHARED CONTROL ARMS / MULTIPLE SCALES ---
shared_tab <- NULL
# vcalc needs arm sizes; where missing, approximate from 2/vi (equal arms) - affects only the weights
dc <- dc %>% mutate(n_trt = ifelse(is.na(n_trt), round(2 / vi), n_trt), n_ctl = ifelse(is.na(n_ctl), round(2 / vi), n_ctl))
for (rho in CFG$rho_scales) {
  V <- vcalc(vi, cluster = study, obs = es, grp1 = trt_arm, grp2 = ctl_arm,
             w1 = n_trt, w2 = n_ctl, rho = rho, data = dc, sparse = TRUE, nearpd = TRUE)
  fV  <- fit3(dc, mods = ~ comp, V = V)
  fV0 <- fit3(dc, V = V)
  a <- robust_row(fV, "compactive"); o <- robust_row(fV0, "intrcpt")
  shared_tab <- rbind(shared_tab, data.frame(rho = rho, pooled = fmt_ci(o$est, o$lo, o$hi),
                                             active_vs_inactive = fmt_ci(a$est, a$lo, a$hi), p = a$p))
}
write_csv(shared_tab, file.path(CFG$out_dir, "Table_S_shared_control_vcalc.csv"))
for (i in seq_len(nrow(shared_tab))) {
  tg <- sub("\\.", "", sprintf("%.1f", shared_tab$rho[i]))
  ph(paste0("VC_G_", tg), shared_tab$pooled[i]); ph(paste0("VC_B_", tg), shared_tab$active_vs_inactive[i]); ph(paste0("VC_P_", tg), fmt_p(shared_tab$p[i]))
}
ph("SHARED_RANGE", sprintf("%s to %s", shared_tab$active_vs_inactive[1],
                           shared_tab$active_vs_inactive[nrow(shared_tab)]))
# vcalc treats rows sharing a control arm as correlated via grp2 (multi-treatment design)
# and rows with the same arms but different scales via rho.

# Pre-specified scale hierarchy (one scale per comparison-timepoint)
dh <- dc %>% mutate(rank = match(toupper(scale), toupper(CFG$scale_order)),
                    rank = ifelse(is.na(rank), 99, rank)) %>%
  group_by(study, trt_arm, ctl_arm) %>% slice_min(rank, n = 1, with_ties = FALSE) %>% ungroup()
fh <- fit3(dh, mods = ~ comp); rh <- robust_row(fh, "compactive"); oh <- robust_row(fit3(dh), "intrcpt")
ph("K_HIER", nrow(dh)); ph("G_HIER", fmt_ci(oh$est, oh$lo, oh$hi)); ph("B_HIER", fmt_ci(rh$est, rh$lo, rh$hi))

# ------------------------------------------------- 7. PUBLICATION BIAS ------
# Positive = benefit for all bias models.
dc <- dc %>% mutate(yi_b = -yi)
one_per_study <- function(x) x %>% group_by(study) %>% slice_min(vi, n = 1, with_ties = FALSE) %>% ungroup()

pet_peese <- function(x) {
  pet <- rma.mv(yi_b, vi, mods = ~ sei, random = ~ 1 | study / es, data = x, method = "REML", sparse = TRUE)
  rp  <- coef_test(pet, vcov = "CR2", cluster = x$study, test = "Satterthwaite")
  use_peese <- rp$p_Satt[1] < .10 && rp$beta[1] > 0  # one-sided test in benefit direction
  m <- if (use_peese) rma.mv(yi_b, vi, mods = ~ vi, random = ~ 1 | study / es, data = x, method = "REML", sparse = TRUE) else pet
  ci <- conf_int(m, vcov = "CR2", cluster = x$study)
  data.frame(method = ifelse(use_peese, "PEESE", "PET"), est = -ci$beta[1], lo = -ci$CI_U[1], hi = -ci$CI_L[1])
}

sel3 <- function(x) {
  x1 <- one_per_study(x)
  re <- rma(yi_b, vi, data = x1, method = "ML")
  sm <- selmodel(re, type = "stepfun", steps = c(0.025), alternative = "greater")
  data.frame(method = "3PSM", k = nrow(x1), est = -sm$beta[1], lo = -sm$ci.ub[1], hi = -sm$ci.lb[1],
             weight_nonsig = sm$delta[2], weight_lo = sm$ci.lb.delta[2], weight_hi = sm$ci.ub.delta[2],
             LRT = sm$LRT, LRT_p = sm$LRTp)
}

# Misspecification check: selection model fit to the ORIGINAL (negative = benefit) coding
x_all <- dc %>% filter(comp != "head_to_head")
orig <- {
  x1 <- one_per_study(dc); re <- rma(yi, vi, data = x1, method = "ML")
  sm <- selmodel(re, type = "stepfun", steps = c(0.025))  # default alternative = "greater" on NEGATIVE coding
  data.frame(spec = "negative coding, alternative = 'greater' (misspecified)", est = sm$beta[1],
             weight_nonsig = sm$delta[2])
}
write_csv(orig, file.path(CFG$out_dir, "3PSM_negative_coding_check.csv"))

subsets <- list(
  all_excl_h2h = x_all,
  inactive     = dc %>% filter(comp == "inactive"),
  active       = dc %>% filter(comp == "active")
)
bias_tab <- NULL
for (nm in names(subsets)) {
  x <- subsets[[nm]]
  naive <- fit3(x); rn <- robust_row(naive, "intrcpt")
  if (n_distinct(x$study) < 10) { message("skipping bias models for ", nm, ": < 10 trials"); next }
  pp <- pet_peese(x)
  s3 <- tryCatch(sel3(x), error = function(e) data.frame(method = "3PSM", k = NA, est = NA, lo = NA, hi = NA,
                 weight_nonsig = NA, weight_lo = NA, weight_hi = NA, LRT = NA, LRT_p = NA))
  bias_tab <- rbind(bias_tab,
    data.frame(subset = nm, method = "naive 3-level RVE", est = rn$est, lo = rn$lo, hi = rn$hi),
    data.frame(subset = nm, method = pp$method, est = pp$est, lo = pp$lo, hi = pp$hi),
    data.frame(subset = nm, method = "3PSM (one ES/study)", est = s3$est, lo = s3$lo, hi = s3$hi))
  write_csv(s3, file.path(CFG$out_dir, paste0("3PSM_details_", nm, ".csv")))
  tagn <- toupper(nm)
  ph(paste0("NAIVE_", tagn), fmt_ci(rn$est, rn$lo, rn$hi))
  ph(paste0("PET_", tagn), sprintf("%s: %s", pp$method, fmt_ci(pp$est, pp$lo, pp$hi)))
  ph(paste0("SEL_", tagn), fmt_ci(s3$est, s3$lo, s3$hi))
  ph(paste0("SELW_", tagn), sprintf("%.2f [%.2f, %.2f]", s3$weight_nonsig, s3$weight_lo, s3$weight_hi))
}

write_csv(bias_tab, file.path(CFG$out_dir, "Table4_bias_adjusted_estimates.csv"))
for (nm in c("all_excl_h2h", "inactive", "active")) {
  bt <- bias_tab[bias_tab$subset == nm & bias_tab$method != "naive 3-level RVE", "est"]
  bt <- bt[!is.na(bt)]; if (!length(bt)) next
  ph(paste0("ADJ_RANGE_", toupper(nm)), sprintf("g = %s to %s", fmt(max(bt)), fmt(min(bt))))
}

# ------------------------------------------------------------ SAVE TAGS ----
write_csv(data.frame(tag = names(PH), value = unlist(PH)),
          file.path(CFG$out_dir, "placeholder_values.csv"))
writeLines(capture.output(sessionInfo()), file.path(CFG$out_dir, "sessionInfo.txt"))
cat("07 done\n")
