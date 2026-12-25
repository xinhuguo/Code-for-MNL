# MNL funnel diagnostics.
write_funnel_diagnostics <- function(model, effects, output) {
  stopifnot(nrow(effects) == model$k, length(model$sigma2) == 1L)
  effects <- mutate(effects, studyid = as.character(studyid), SE = sqrt(vi))
  alpha <- 0.05

  weights <- 1 / effects$vi
  trace_P <- sum(weights) - sum(weights^2) / sum(weights)
  typical_vi <- (model$k - model$p) / trace_P
  i2_components <- 100 * model$sigma2 / (sum(model$sigma2) + typical_vi)
  heterogeneity <- tibble(
    k = model$k, studies = n_distinct(effects$studyid),
    MD = unname(coef(model)[1L]), CI_low = model$ci.lb[1L],
    CI_high = model$ci.ub[1L], P_overall = model$pval[1L],
    Q = model$QE, Q_df = model$k - model$p, Q_P = model$QEp,
    I2_pct = i2_components[1L],
    variance_between_ID = model$sigma2[1L],
    typical_sampling_variance = typical_vi
  )

  egger_model <- rma.mv(yi, vi, mods = ~ SE, random = ~ 1 | studyid,
                        data = effects, method = "REML", sparse = TRUE)
  egger_cr2 <- robust(egger_model, cluster = effects$studyid, clubSandwich = TRUE)
  egger <- tibble(
    Term = "Sampling standard error", k = egger_model$k,
    studies = n_distinct(effects$studyid), Slope = unname(coef(egger_model)[2L]),
    CR2_SE = egger_cr2$se[2L], t = egger_cr2$zval[2L],
    df = egger_cr2$dfs[2L], P = egger_cr2$pval[2L],
    CI_low = egger_cr2$ci.lb[2L], CI_high = egger_cr2$ci.ub[2L],
    Model_based_P = egger_model$pval[2L]
  )

  study_estimates <- effects %>%
    mutate(w = 1 / vi) %>%
    group_by(studyid) %>%
    summarise(yi = weighted.mean(yi, w), vi = 1 / sum(w),
              effects = n(), .groups = "drop")
  study_model <- rma.uni(yi, vi, data = study_estimates, method = "REML")
  study_fsn <- if (study_model$pval[1L] < alpha) {
    fsn(study_model, type = "General", alpha = alpha)$fsnum
  } else {
    0
  }
  fail_safe <- tibble(
    Analysis = c("Fig.2b multilevel REML", "One estimate per ID, General REML"),
    Input_units = c(model$k, nrow(study_estimates)),
    Study_IDs = nrow(study_estimates), Alpha = alpha,
    Baseline_P = c(model$pval[1L], study_model$pval[1L]),
    Fail_safe_N = c(if (model$pval[1L] >= alpha) 0 else NA_real_, as.numeric(study_fsn))
  )

  loo <- bind_rows(lapply(sort(unique(effects$studyid)), function(excluded_ID) {
    retained <- filter(effects, studyid != excluded_ID)
    fit <- rma.mv(yi, vi, random = ~ 1 | studyid, method = "REML",
                  data = retained, sparse = TRUE,
                  control = list(sigma2.init = model$sigma2))
    tibble(
      Excluded_ID = excluded_ID, Effects_removed = nrow(effects) - nrow(retained),
      k = fit$k, studies = n_distinct(retained$studyid),
      MD = unname(coef(fit)[1L]), CI_low = fit$ci.lb[1L], CI_high = fit$ci.ub[1L],
      P = fit$pval[1L], MD_change = unname(coef(fit)[1L] - coef(model)[1L]),
      CI_crosses_zero = fit$ci.lb[1L] <= 0 & fit$ci.ub[1L] >= 0,
      variance_between_ID = fit$sigma2[1L]
    )
  })) %>% arrange(desc(abs(MD_change)))
  loo_summary <- tibble(
    Refit_models = nrow(loo), Min_MD = min(loo$MD), Max_MD = max(loo$MD),
    ID_at_min_MD = loo$Excluded_ID[which.min(loo$MD)],
    ID_at_max_MD = loo$Excluded_ID[which.max(loo$MD)],
    Largest_change_ID = loo$Excluded_ID[1L],
    Largest_absolute_MD_change = abs(loo$MD_change[1L]),
    CI_crosses_zero = sum(loo$CI_crosses_zero)
  )

  notes <- tibble(
    Item = c("Dataset", "I2", "Q", "Egger", "Fail-safe N", "Leave-one-ID-out"),
    Method = c(
      "Data_for_MNL.xlsx / Fig.2 Meta. Fig.2b MD and its original sampling variances. Random intercept for study ID.",
      "I2 based on the study-level variance component and typical sampling variance.",
      "Residual Cochran Q, chi-square reference with k - p degrees of freedom. Printed 0 indicates numeric underflow.",
      "Multilevel Egger-type effect-on-standard-error regression, with study-ID clustered CR2 confidence interval and p-value. Tests funnel asymmetry.",
      "If the original pooled effect is already non-significant at alpha = 0.05, no additional null studies are needed. The one-estimate-per-ID analysis is an approximation for this diagnostic.",
      "Remove all effects for one ID, refit the full REML model and compare pooled MD with Fig.2b."
    ),
    Reference = c(
      "", "https://www.metafor-project.org/doku.php/tips:i2_multilevel_multivariate",
      "https://wviechtb.github.io/metafor/reference/rma.mv.html",
      "https://wviechtb.github.io/metafor/reference/robust.html",
      "https://wviechtb.github.io/metafor/reference/fsn.html",
      "https://wviechtb.github.io/metafor/reference/leave1out.html"
    )
  )
  writexl::write_xlsx(list(
    Overall_and_heterogeneity = heterogeneity, Egger = egger, Fail_safe_N = fail_safe,
    Leave_one_ID_summary = loo_summary, Leave_one_ID_out = loo, Notes = notes
  ), output)
}
