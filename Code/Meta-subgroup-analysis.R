# Locate the submission folder when run via Rscript, source(), or from Code.
script_file <- tryCatch(sys.frame(1)$ofile, error = function(e) NULL)
if (is.null(script_file)) {
  arg <- grep("^--file=", commandArgs(FALSE), value = TRUE)
  if (length(arg)) script_file <- sub("^--file=", "", arg[1])
}
if (!is.null(script_file)) {
  setwd(dirname(dirname(normalizePath(script_file, mustWork = TRUE))))
} else if (basename(getwd()) == "Code") {
  setwd("..")
}
source("Code/Submission-data.R", local = TRUE, encoding = "UTF-8")

# Meta subgroup analysis.
library(readxl)
library(metafor)
library(dplyr)
library(purrr)

df_raw <- read_meta()
deep_only <- df_raw %>% filter(Excluded == "Yes") %>% distinct(ID)
straw_dose_cutoff <- 6

make_groups <- function(df){
  df %>%
    mutate(

      Duration_group = ifelse(Duration > 10, ">10", "<=10"),

      MAP_group = case_when(
        MAP > 800 ~ ">800",
        MAP < 400 ~ "<400",
        TRUE ~ "400-800"
      ),

      MAT_group = case_when(
        MAT > 16 ~ ">16",
        MAT < 8  ~ "<8",
        TRUE ~ "8-16"
      ),

      Tillage_group = Tillage,
      Cropnumber_group = as.character(Cropnumber),

      Depth_group = ifelse(Depth > 20, ">20", "<=20"),
      Nfert_group = case_when(
        Nfert > 400 ~ ">400",
        Nfert <= 400 ~ "<=400"
      ),
      Lat_group = case_when(
        Lats < 0  ~ "<0",
        Lats < 30 ~ "0-30",
        Lats < 60 ~ "30-60",
        TRUE ~ NA_character_
      )
    )
}

tidy_overall_mv <- function(res, outcome_name = NA_character_){
  data.frame(
    Outcome      = outcome_name,
    Subgroup     = "Overall",
    level        = "Overall",
    n            = res$k,
    estimate     = as.numeric(res$b[1, 1]),
    std.error    = res$se[1],
    statistic    = res$zval[1],
    p.value      = res$pval[1],
    conf.low     = res$ci.lb[1],
    conf.high    = res$ci.ub[1],
    k            = res$k,
    tau2         = sum(res$sigma2),
    Q_between    = NA_real_,
    Q_between_p  = NA_real_,
    stringsAsFactors = FALSE
  )
}

run_subgroup_mv <- function(df, group_var, outcome_name = NA_character_){

  df2 <- df %>%
    filter(
      !is.na(.data[[group_var]]),
      !is.na(yi),
      !is.na(vi),
      !is.na(ID)
    )

  if(nrow(df2) == 0){
    return(data.frame())
  }

  n_table <- df2 %>%
    group_by(.data[[group_var]]) %>%
    summarise(n = n(), studies = n_distinct(ID), .groups = "drop") %>%
    rename(level = all_of(group_var))

  n_level <- dplyr::n_distinct(df2[[group_var]])

  level_formula <- if (n_level > 1L) as.formula(paste0("~ factor(", group_var, ") - 1")) else ~ 1
  res <- rma.mv(
    yi,
    vi,
    mods   = level_formula,
    random = ~ 1 | ID,
    data   = df2,
    method = "REML"
  )

  # Q_between
  if(n_level > 1){
    res_mod <- rma.mv(
      yi,
      vi,
      mods   = as.formula(paste0("~ factor(", group_var, ")")),
      random = ~ 1 | ID,
      data   = df2,
      method = "REML"
    )
    Q_between_val   <- res_mod$QM
    Q_between_p_val <- res_mod$QMp
  } else {
    Q_between_val   <- NA_real_
    Q_between_p_val <- NA_real_
  }

  out <- data.frame(
    Outcome      = outcome_name,
    Subgroup     = group_var,
    term         = names(coef(res)),
    estimate     = as.numeric(coef(res)),
    std.error    = res$se,
    statistic    = res$zval,
    p.value      = res$pval,
    conf.low     = res$ci.lb,
    conf.high    = res$ci.ub,
    k            = res$k,
    tau2         = sum(res$sigma2),
    Q_between    = Q_between_val,
    Q_between_p  = Q_between_p_val,
    stringsAsFactors = FALSE
  )

  out <- out %>%
    mutate(
      level = gsub("^factor\\([^)]*\\)", "", term),
      level = gsub("^", "", level),
      level = trimws(level)
    )

  out$level <- sub("^[^)]*\\)", "", out$term)
  out$level <- trimws(out$level)

  out$level <- gsub(paste0("^factor\\(", group_var, "\\)"), "", out$level)
  out$level <- trimws(out$level)
  if (n_level == 1L) out$level <- df2[[group_var]][1L]

  out <- out %>%
    left_join(n_table, by = "level") %>%
    dplyr::select(
      Outcome, Subgroup, level, n, studies,
      estimate, std.error, statistic, p.value, conf.low, conf.high,
      k, tau2, Q_between, Q_between_p
    )

  out
}

run_meta_mv_md <- function(
    df,
    mean_T, sd_T, n_T,
    mean_CK, sd_CK, n_CK,
    outcome_name = "Outcome"
){
  d <- escalc(
    measure = "MD",
    m1i  = df[[mean_T]],
    sd1i = df[[sd_T]],
    n1i  = df[[n_T]],
    m2i  = df[[mean_CK]],
    sd2i = df[[sd_CK]],
    n2i  = df[[n_CK]],
    data = df
  ) %>%
    make_groups()

  overall <- rma.mv(
    yi,
    vi,
    random = ~ 1 | ID,
    data   = d,
    method = "REML"
  )

  cat("\n============================\n")
  cat("Outcome:", outcome_name, "\n")
  print(summary(overall))

  overall_df <- tidy_overall_mv(overall, outcome_name)

  group_vars <- c(
    "Lat_group","MAP_group", "MAT_group",  "Duration_group",
     "Tillage_group", "Depth_group", "Nfert_group", "Cropnumber_group")

  subgroup_res <- purrr::map_dfr(
    group_vars,
    function(group) {
      eligible <- if (group == "Depth_group") {
        filter(d, !as.character(ID) %in% deep_only$ID)
      } else {
        d
      }
      run_subgroup_mv(eligible, group, outcome_name)
    }
  )

  all_res <- bind_rows(overall_df, subgroup_res)

  list(
    overall  = overall,
    data_es  = d,
    subgroup = subgroup_res,
    all_res  = all_res
  )
}

res_MNL_MD <- run_meta_mv_md(
  df_raw,
  "MNL_mean_T", "MNL_sd_T", "MNL_n_T",
  "MNL_mean_CK", "MNL_sd_CK", "MNL_n_CK",
  outcome_name = "MNL_MD"
)

writexl::write_xlsx(filter(df_raw, Excluded == "Yes"), "Data/Sampling_depth_exclusions.xlsx")

dose_data <- res_MNL_MD$data_es %>%
  filter(!is.na(ID), is.finite(yi), is.finite(vi), vi > 0,
         is.finite(Straw_dose), Straw_dose > 0)

dose_test <- data.frame(
  Model = "Continuous Straw dose",
  k = nrow(dose_data),
  studies = n_distinct(dose_data$ID),
  dose_min = if (nrow(dose_data)) min(dose_data$Straw_dose) else NA_real_,
  dose_max = if (nrow(dose_data)) max(dose_data$Straw_dose) else NA_real_,
  slope = NA_real_, ci_lower = NA_real_, ci_upper = NA_real_,
  QM = NA_real_, df = NA_real_, p = NA_real_,
  cluster_F = NA_real_, cluster_df = NA_real_, cluster_p = NA_real_
)
dose_subgroups <- data.frame()
dose_labels <- character()
if (dose_test$studies >= 2L && nrow(dose_data) >= 3L &&
    n_distinct(dose_data$Straw_dose) >= 2L) {
  dose_fit <- rma.mv(
    yi, vi, mods = ~ Straw_dose, random = ~ 1 | ID,
    data = dose_data, method = "REML"
  )
  dose_test$slope <- unname(coef(dose_fit)[2L])
  dose_test$ci_lower <- dose_fit$ci.lb[2L]
  dose_test$ci_upper <- dose_fit$ci.ub[2L]
  dose_test$QM <- dose_fit$QM
  dose_test$df <- dose_fit$QMdf[1L]
  dose_test$p <- dose_fit$QMp

  if (requireNamespace("clubSandwich", quietly = TRUE)) {
    dose_cr2 <- robust(dose_fit, cluster = dose_data$ID, clubSandwich = TRUE)
    dose_test$cluster_F <- dose_cr2$QM
    dose_test$cluster_df <- dose_cr2$QMdf[2L]
    dose_test$cluster_p <- dose_cr2$QMp
  }

  cutoff <- if (is.null(straw_dose_cutoff)) median(dose_data$Straw_dose) else straw_dose_cutoff
  if (length(cutoff) != 1L || !is.finite(cutoff)) stop("The dose cutoff must be finite.")
  dose_labels <- paste0(c("<=", ">"), format(cutoff, trim = TRUE))
  dose_data <- dose_data %>%
    mutate(Straw_dose_group = if_else(Straw_dose <= cutoff, dose_labels[1L], dose_labels[2L]))
  if (n_distinct(dose_data$Straw_dose_group) == 2L) {
    dose_subgroups <- run_subgroup_mv(dose_data, "Straw_dose_group", "MNL_MD") %>%
      mutate(cutoff = cutoff,
             cutoff_method = if (is.null(straw_dose_cutoff)) "Median of eligible effects" else "Fixed")
    if (requireNamespace("clubSandwich", quietly = TRUE)) {
      split_fit <- rma.mv(yi, vi, mods = ~ factor(Straw_dose_group),
                          random = ~ 1 | ID, data = dose_data, method = "REML")
      split_cr2 <- robust(split_fit, cluster = dose_data$ID, clubSandwich = TRUE)
      dose_subgroups$cluster_F <- split_cr2$QM
      dose_subgroups$cluster_df <- split_cr2$QMdf[2L]
      dose_subgroups$cluster_p <- split_cr2$QMp
    }
  }
}
print(dose_test)
print(dose_subgroups)

straw_levels <- c("M", "W", "S", "R", "G", "O", "WM", "WR", "RR", "MS")
extra_data <- res_MNL_MD$data_es %>%
  filter(!is.na(ID), is.finite(yi), is.finite(vi), vi > 0) %>%
  mutate(
    Straw_type_group = recode(
      trimws(as.character(Straw_type)),
      "WG" = "G", "RO" = "O", "MW" = "WM"
    ),
    Straw_type_group = if_else(Straw_type_group %in% straw_levels, Straw_type_group, NA_character_),
    Straw_depth_group = case_when(
      is.finite(Straw_depth_cm) & Straw_depth_cm < 20 ~ "<20",
      is.finite(Straw_depth_cm) & Straw_depth_cm >= 20 ~ "≥20"
    )
  )

extra_groups <- c("Straw_type_group", "Straw_depth_group")
fit_extra_subgroup <- function(data, group) {
  run_subgroup_mv(data, group, "MNL_MD")
}
excluded_types <- extra_data %>%
  filter(!is.na(Straw_type), is.na(Straw_type_group)) %>%
  count(Straw_type)
if (nrow(excluded_types)) print(excluded_types)
extra_subgroups <- map_dfr(extra_groups, ~fit_extra_subgroup(extra_data, .x))
depth_field_subgroups <- fit_extra_subgroup(extra_data, "Straw_depth_group")
extra_export <- extra_data %>%
  select(ID, id, Tillage, Depth, Straw_type, Straw_depth_cm,
         all_of(extra_groups), yi, vi)

dose_export <- dose_data %>%
  select(any_of(c("ID", "id", "Tillage", "Depth", "Straw_dose_CK",
                  "Straw_dose_T", "Straw_dose", "Straw_dose_group", "yi", "vi")))

moderator_data <- extra_data %>%
  mutate(Straw_dose_group = case_when(
    is.finite(Straw_dose) & Straw_dose > 0 ~
      if_else(Straw_dose <= cutoff, dose_labels[1L], dose_labels[2L])
  ))
moderator_names <- c("Depth_group", "Duration_group", "Cropnumber_group", "Nfert_group",
                     "Straw_dose_group", "Straw_depth_group", "Tillage_group", "MAP_group",
                     "MAT_group", "Lat_group", "Straw_type_group", "Straw_dose")
moderator_tests <- map_dfr(moderator_names, function(term) {
  data <- filter(moderator_data, !is.na(.data[[term]]))
  if (term == "Depth_group") data <- filter(data, !ID %in% deep_only$ID)
  if (term == "Straw_dose") data <- filter(data, !is.na(Straw_dose_group))
  fit <- rma.mv(yi, vi, mods = reformulate(term), random = ~ 1 | ID, data = data, method = "REML")
  cr2 <- tryCatch(robust(fit, cluster = data$ID, clubSandwich = TRUE),
                  error = function(e) NULL)
  tibble(Moderator = term, n = nrow(data), Studies = n_distinct(data$ID),
         QM = fit$QM, P = fit$QMp, CR2_P = if (is.null(cr2)) NA_real_ else cr2$QMp)
})
joint_data <- filter(extra_data, !is.na(Straw_depth_group), is.finite(Straw_dose), Straw_dose > 0) %>%
  mutate(Deep_placement = as.integer(Straw_depth_cm >= 20))
joint_models <- map_dfr(c(FALSE, TRUE), function(adjust_tillage) {
  data <- if (adjust_tillage) filter(joint_data, !is.na(Tillage_group)) else joint_data
  terms <- c("Deep_placement", "Straw_dose", if (adjust_tillage) "Tillage_group")
  fit <- rma.mv(yi, vi, mods = reformulate(terms), random = ~ 1 | ID, data = data, method = "REML")
  cr2 <- robust(fit, cluster = data$ID, clubSandwich = TRUE)
  tibble(Tillage_adjusted = adjust_tillage, Term = terms[1:2], n = nrow(data),
         Studies = n_distinct(data$ID), MD = unname(coef(fit)[2:3]),
         CI_low = cr2$ci.lb[2:3], CI_high = cr2$ci.ub[2:3])
})
writexl::write_xlsx(list(Moderators = moderator_tests, Joint_models = joint_models),
                    file.path("Data", "MNL_study_ID_moderator_checks.xlsx"))
writexl::write_xlsx(list(
  MNL_MD = bind_rows(res_MNL_MD$all_res, dose_subgroups),
  Straw_dose_continuous = dose_test,
  Straw_dose_data = dose_export,
  MNL_extra_subgroups = extra_subgroups,
  MNL_extra_data = extra_export,
  MNL_depth_field = depth_field_subgroups
), file.path("Data", "3.Meta_MD.xlsx"))

library(ggplot2)

level_order <- list(
  MAP_group = c("<400", "400-800", ">800"),
  MAT_group = c("<8", "8-16", ">16"),
  Lat_group = c("<0", "0-30", "30-60"),
  Duration_group = c("<=10", ">10"),
  Depth_group = c("<=20", ">20"),
  Tillage_group = c("RT", "NT", "PT", "DR", "Subsoiling"),
  Nfert_group = c("<=400", ">400"),
  Cropnumber_group = c("1", "2"),
  Straw_depth_group = c("<20", "≥20"),
  Straw_type_group = straw_levels,
  Straw_dose_group = dose_labels
)
group_label <- c(
  MAP_group = "MAP\n(mm)",
  MAT_group = "MAT\n(°C)",
  Lat_group = "Latitude\n(°)",
  Duration_group = "Duration\n(y)",
  Depth_group = "Sampling depth\n(cm)",
  Tillage_group = "Tillage",
  Nfert_group = "Nfert\n(kg N/ha/yr)",
  Cropnumber_group = "Crop number",
  Straw_depth_group = "Straw placement\ndepth (cm)",
  Straw_type_group = "Straw type",
  Straw_dose_group = "Straw dose\n(t/ha)"
)

forest_rows <- bind_rows(res_MNL_MD$subgroup, dose_subgroups, extra_subgroups)
management_groups <- c(
  "Depth_group", "Duration_group", "Cropnumber_group", "Nfert_group",
  "Straw_dose_group", "Straw_depth_group", "Tillage_group"
)
environment_groups <- c("MAP_group", "MAT_group", "Lat_group", "Straw_type_group")

compare_levels <- function(group) {
  plotted <- filter(forest_rows, Subgroup == group) %>% arrange(desc(estimate))
  data <- filter(moderator_data, .data[[group]] %in% plotted$level)
  if (group == "Depth_group") data <- filter(data, !ID %in% deep_only$ID)
  data$comparison_group <- factor(data[[group]], levels = plotted$level)
  groups <- levels(data$comparison_group)
  counts <- as.integer(table(data$comparison_group))
  stopifnot(all(counts == plotted$n))
  if (length(groups) < 2L) return(list(
    contrasts = tibble(), letters = tibble(Subgroup = group, level = groups, letter = "")
  ))

  fit <- rma.mv(yi, vi, mods = ~ comparison_group - 1, random = ~ 1 | ID,
                data = data, method = "REML")
  stopifnot(isTRUE(all.equal(unname(coef(fit)), plotted$estimate, tolerance = 1e-5)))
  pairs <- combn(seq_along(groups), 2L)
  identity <- diag(length(groups))
  contrast <- identity[pairs[1L, ], , drop = FALSE] - identity[pairs[2L, ], , drop = FALSE]
  difference <- drop(contrast %*% coef(fit))
  se <- sqrt(diag(contrast %*% vcov(fit) %*% t(contrast)))
  p <- 2 * pnorm(-abs(difference / se))
  adjusted_p <- p.adjust(p, method = "holm")
  significant <- matrix(FALSE, length(groups), length(groups), dimnames = list(groups, groups))
  significant[t(pairs)] <- significant[t(pairs[2:1, ])] <- adjusted_p < 0.05
  letters <- multcompView::multcompLetters(significant)$Letters
  list(
    contrasts = tibble(Subgroup = group, Group_1 = groups[pairs[1L, ]], Group_2 = groups[pairs[2L, ]],
                       Difference = difference, SE = se, CI_low = difference - qnorm(.975) * se,
                       CI_high = difference + qnorm(.975) * se, P = p, P_Holm = adjusted_p),
    letters = tibble(Subgroup = group, level = names(letters), letter = unname(letters))
  )
}
comparisons <- map(c(management_groups, environment_groups), compare_levels)
pairwise_tests <- map_dfr(comparisons, "contrasts")
subgroup_letters <- map_dfr(comparisons, "letters")
writexl::write_xlsx(list(
  Pairwise_tests = pairwise_tests,
  Letters = left_join(subgroup_letters, select(forest_rows, Subgroup, level, n, studies, estimate),
                      by = c("Subgroup", "level")),
  Notes = tibble(Method = c(
    "Two-sided Wald contrasts from the REML meta-regression with a study-ID random intercept.",
    "95% confidence intervals are pointwise. P values are adjusted by Holm within each moderator.",
    "Groups sharing a letter have no detected difference at the adjusted 0.05 level."
  ))
), file.path("Data", "MNL_subgroup_pairwise_comparisons.xlsx"))
forest_rows <- left_join(forest_rows, subgroup_letters, by = c("Subgroup", "level"))

plot_subgroups <- function(groups, y_limits, y_step, heading_y, test_y) {
  plot_df <- forest_rows %>%
    filter(Subgroup %in% groups, is.finite(estimate)) %>%
    mutate(
      Subgroup = factor(Subgroup, levels = groups),
      level_rank = map2_int(as.character(Subgroup), level, function(group, label) {
        position <- match(label, level_order[[group]])
        if (is.na(position)) length(level_order[[group]]) + 1L else position
      }),
      axis_label = sub("^<=", "≤", level),
      axis_label = case_when(
        axis_label == "Subsoiling" ~ "Sub-\nsoiling",
        axis_label == "400-800" ~ "400–\n800",
        axis_label == "30-60" ~ "30–\n60",
        TRUE ~ axis_label
      ),
      direction = if_else(estimate < 0, "neg", "pos"),
      crosses_zero = conf.low <= 0 & conf.high >= 0,
      stars = case_when(
        p.value < 0.001 ~ "***",
        p.value < 0.01 ~ "**",
        p.value < 0.05 ~ "*",
        TRUE ~ ""
      )
    ) %>%
    arrange(Subgroup, level_rank, level) %>%
    mutate(x = row_number() + (dense_rank(Subgroup) - 1L) * 0.9)

  stopifnot(!anyDuplicated(plot_df$x), !anyNA(plot_df$axis_label),
            !anyNA(plot_df$studies), all(plot_df$studies <= plot_df$n))
  effect_range <- range(c(plot_df$conf.low, plot_df$conf.high, 0), na.rm = TRUE)
  effect_span <- max(diff(effect_range), 0.1)
  plot_df <- plot_df %>%
    mutate(
      below_range = conf.low < y_limits[1L],
      annotate_above = estimate >= 0 | below_range,
      star_y = if_else(annotate_above, conf.high + 0.045 * effect_span,
                       conf.low - 0.045 * effect_span),
      count_y = conf.high + if_else(annotate_above & stars != "", 0.073, 0.022) * effect_span,
      count_label = as.character(n)
    )

  format_p <- function(p) {
    ifelse(p < 0.001, "< 0.001", paste0("= ", formatC(p, digits = 3, format = "fg")))
  }

  panels <- plot_df %>%
    group_by(Subgroup) %>%
    summarise(
      xmin = min(x) - 0.49,
      xmax = max(x) + 0.49,
      center = (xmin + xmax) / 2,
      QM = first(Q_between),
      p = first(Q_between_p),
      .groups = "drop"
    ) %>%
    mutate(
      heading = unname(group_label[as.character(Subgroup)]),
      test_x = if_else(Subgroup == "Straw_type_group", xmin + 1, center),
      test_label = if_else(is.finite(QM) & is.finite(p),
                           paste0("Qm = ", sprintf("%.2f", QM), "\nP ", format_p(p)),
                           "One level")
    )

  ggplot(plot_df, aes(x = x, y = estimate)) +
    geom_rect(data = panels, aes(xmin = xmin, xmax = xmax, ymin = -Inf, ymax = Inf),
              inherit.aes = FALSE, fill = "#F3F4F4") +
    geom_hline(yintercept = 0, linetype = "dashed", linewidth = 0.3, color = "grey25") +
    geom_errorbar(aes(ymin = conf.low, ymax = conf.high, color = direction),
                  width = 0.15, linewidth = 0.35) +
    geom_segment(data = filter(plot_df, below_range),
                 aes(x = x + 0.14, xend = x + 0.14, y = y_limits[1L] + 0.07,
                     yend = y_limits[1L] + 0.004, color = direction),
                 linewidth = 0.35, arrow = grid::arrow(length = grid::unit(1.2, "mm"))) +
    geom_point(data = filter(plot_df, !crosses_zero), aes(fill = direction, color = direction),
               shape = 21, size = 2.9, stroke = 0.6) +
    geom_point(data = filter(plot_df, crosses_zero), aes(color = direction),
               shape = 1, size = 2.9, stroke = 0.6) +
    geom_text(data = filter(plot_df, stars != ""), aes(y = star_y, label = stars), size = 2.7) +
    geom_text(aes(y = count_y, label = count_label), vjust = 0, size = 2.15, lineheight = 0.9) +
    geom_text(aes(x = x + 0.20, label = letter), hjust = 0, size = 2.65, fontface = "italic") +
    geom_text(data = panels, aes(x = center, y = heading_y, label = heading),
              inherit.aes = FALSE, size = 2.9, fontface = "bold", lineheight = 0.98) +
    geom_text(data = panels, aes(x = test_x, y = test_y, label = test_label),
              inherit.aes = FALSE, size = 2.65, lineheight = 1.02) +
    scale_x_continuous(breaks = plot_df$x, labels = plot_df$axis_label,
                       expand = expansion(add = 0.64)) +
    scale_y_continuous(breaks = seq(y_limits[1L], y_limits[2L], by = y_step),
                       expand = expansion(mult = 0)) +
    coord_cartesian(ylim = y_limits) +
    scale_fill_manual(values = c(pos = "#E9DACC", neg = "#CCE2DE"), guide = "none") +
    scale_color_manual(values = c(pos = "#A66D35", neg = "#338D7B"), guide = "none") +
    labs(x = NULL, y = "ΔMNL") +
    theme_classic(base_size = 10) +
    theme(
      axis.text.x = element_text(size = 8, hjust = 0.5, vjust = 1,
                                 lineheight = 0.95, margin = margin(t = 4)),
      axis.text.y = element_text(size = 9),
      axis.ticks.length = grid::unit(1.5, "mm"),
      axis.ticks = element_line(linewidth = 0.3),
      axis.line = element_line(linewidth = 0.3)
    )

}

p_management <- plot_subgroups(management_groups, c(-0.6, 0.6), 0.3,
                               heading_y = 0.51, test_y = -0.465)
p_environment <- plot_subgroups(environment_groups, c(-1.2, 1.2), 0.6,
                                heading_y = 0.8, test_y = -0.48)
if (interactive()) {
  print(p_management)
  print(p_environment)
}
dir.create("Fig", showWarnings = FALSE)
forest_width_mm <- 230
ggsave("Fig/Fig.2c.pdf", p_management, device = cairo_pdf, width = forest_width_mm, height = 81, units = "mm")
ggsave("Fig/Fig.2c.png", p_management, width = forest_width_mm, height = 81, units = "mm", dpi = 300)
ggsave("Fig/Fig.S_tree plot.pdf", p_environment, device = cairo_pdf, width = forest_width_mm, height = 90, units = "mm")
ggsave("Fig/Fig.S_tree plot.png", p_environment, width = forest_width_mm, height = 90, units = "mm", dpi = 300)
ggsave("Fig/Fig.1b_straw_exp.png", p_environment, width = forest_width_mm, height = 90, units = "mm", dpi = 300)
