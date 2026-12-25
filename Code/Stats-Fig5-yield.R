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

library(readxl)
library(dplyr)
library(tidyr)
library(purrr)
library(lme4)
library(lmerTest)
library(emmeans)
library(multcomp)
library(openxlsx)

keys <- c("Years","Tillage","Ntop","Rep")
data <- join_measurements(
  read_block("Fig.5","M1:S37",c(keys,"Tillernumber","SS","Yield")),
  read_block("Fig.S10","A1:G37",c(keys,"AGN","SLS","QLZ")), keys)
data <- data %>%
  mutate(
    Years = factor(Years),
    Tillage = factor(Tillage, levels = c("RT", "DB")),
    Ntop = factor(Ntop, levels = c("N55", "N64", "N73")),
    Rep = factor(Rep)
  )

traits <- names(data)[!names(data) %in% c("Years", "Tillage", "Ntop", "Rep")]

cat("Trait columns: ", paste(traits, collapse = ", "), "\n")

get_sig <- function(p){
  ifelse(p < 0.001, "***",
         ifelse(p < 0.01, "**",
                ifelse(p < 0.05, "*", "ns")
         )
  )
}

run_LMM <- function(df, trait){
  df <- df %>% filter(!is.na(.data[[trait]]))
  if(nrow(df) == 0 || n_distinct(df$Tillage) < 2 || n_distinct(df$Ntop) < 2){
    return(NULL)
  }
  model <- tryCatch(
    lmer(as.formula(paste0("`", trait, "` ~ Tillage * Ntop + (1|Rep) + (1|Years)")), data = df),
    error = function(e) NULL
  )
  if(is.null(model)) return(NULL)
  res <- anova(model)
  data.frame(
    Trait = trait,
    Effect = row.names(res),
    NumDF = res$NumDF,
    DenDF = res$DenDF,
    F_value = round(res$`F value`, 3),
    P_value = round(res$`Pr(>F)`, 4),
    Significance = get_sig(res$`Pr(>F)`)
  )
}

LMM_results <- map_dfr(traits, function(tr){
  run_LMM(data, tr)
})

run_Tukey <- function(df, trait){
  df <- df %>% filter(!is.na(.data[[trait]]))
  if(nrow(df) == 0 || n_distinct(df$Tillage) < 2 || n_distinct(df$Ntop) < 2){
    return(NULL)
  }
  model <- tryCatch(
    lmer(as.formula(paste0("`", trait, "` ~ Tillage * Ntop + (1|Rep) + (1|Years)")), data = df),
    error = function(e) NULL
  )
  if(is.null(model)) return(NULL)

  emm <- emmeans(model, ~ Tillage * Ntop)
  out <- tryCatch(
    multcomp::cld(emm, Letters = letters, adjust = "tukey"),
    error = function(e) NULL
  )
  if(is.null(out)) return(NULL)

  out <- as.data.frame(out)
  out$Trait <- trait
  out <- out %>%
    rename(Mean = emmean, Letters = .group) %>%
    mutate(
      Tillage = factor(Tillage, levels = c("RT", "DB")),
      Ntop = factor(Ntop, levels = c("N55", "N64", "N73"))
    )
  if("lower.CL" %in% names(out)){
    out <- out %>% rename(Lower_CI = lower.CL)
  } else {
    out$Lower_CI <- NA
  }
  if("upper.CL" %in% names(out)){
    out <- out %>% rename(Upper_CI = upper.CL)
  } else {
    out$Upper_CI <- NA
  }
  out <- out %>%
    dplyr::select(Trait, Tillage, Ntop, Mean, SE, df, Lower_CI, Upper_CI, Letters) %>%
    arrange(Tillage, Ntop)
  return(out)
}

Tukey_results <- map_dfr(traits, function(tr){
  run_Tukey(data, tr)
}) %>%
  arrange(Trait, Tillage, Ntop)

run_Tillage_main_effect <- function(df, trait) {
  df <- df %>% filter(!is.na(.data[[trait]]))
  if(n_distinct(df$Tillage) < 2) return(NULL)

  model <- tryCatch(
    lmer(as.formula(paste0("`", trait, "` ~ Tillage * Ntop + (1|Rep) + (1|Years)")), data = df),
    error = function(e) NULL
  )
  if(is.null(model)) return(NULL)

  emm <- emmeans(model, ~ Tillage | Ntop)
  contrast_result <- contrast(emm, method = "pairwise", adjust = "tukey")
  result <- as.data.frame(contrast_result)

  result <- result %>%
    separate(contrast, into = c("Tillage1", "Tillage2"), sep = " - ") %>%
    mutate(
      Trait = trait,
      Tillage1 = gsub(" ", "", Tillage1),
      Tillage2 = gsub(" ", "", Tillage2)
    ) %>%
    filter((Tillage1 == "RT" & Tillage2 == "DB") | (Tillage1 == "DB" & Tillage2 == "RT")) %>%
    mutate(Comparison = "RT vs DB") %>%
    rename(Estimate = estimate, P_value = p.value) %>%
    mutate(Significance = get_sig(P_value)) %>%
    dplyr::select(Trait, Ntop, Comparison, Estimate, SE, df, t.ratio, P_value, Significance)

  return(result)
}

Tillage_main_results <- map_dfr(traits, function(tr){ 
  run_Tillage_main_effect(data, tr) 
}) %>%
  mutate(Trait = factor(Trait, levels = traits),
         Ntop = factor(Ntop, levels = c("N55", "N64", "N73"))) %>%
  arrange(Trait, Ntop)

run_Ntop_main_effect <- function(df, trait) {
  df <- df %>% filter(!is.na(.data[[trait]]))
  if(n_distinct(df$Ntop) < 2) return(NULL)

  model <- tryCatch(
    lmer(as.formula(paste0("`", trait, "` ~ Tillage * Ntop + (1|Rep) + (1|Years)")), data = df),
    error = function(e) NULL
  )
  if(is.null(model)) return(NULL)

  emm <- emmeans(model, ~ Ntop | Tillage)
  contrast_result <- contrast(emm, method = "pairwise", adjust = "tukey")
  result <- as.data.frame(contrast_result)

  result <- result %>%
    separate(contrast, into = c("Ntop1", "Ntop2"), sep = " - ") %>%
    mutate(
      Trait = trait,
      Ntop1 = gsub(" ", "", Ntop1),
      Ntop2 = gsub(" ", "", Ntop2)
    ) %>%
    rename(Estimate = estimate, P_value = p.value) %>%
    mutate(Significance = get_sig(P_value)) %>%
    dplyr::select(Trait, Tillage, Ntop1, Ntop2, Estimate, SE, df, t.ratio, P_value, Significance)

  return(result)
}

Ntop_main_results <- map_dfr(traits, function(tr){ 
  run_Ntop_main_effect(data, tr) 
}) %>%
  mutate(Trait = factor(Trait, levels = traits),
         Tillage = factor(Tillage, levels = c("RT", "DB"))) %>%
  arrange(Trait, Tillage, Ntop1, Ntop2)

run_Ntop_letters <- function(df, trait) {
  df <- df %>% filter(!is.na(.data[[trait]]))
  if(n_distinct(df$Ntop) < 2) return(NULL)

  model <- tryCatch(
    lmer(as.formula(paste0("`", trait, "` ~ Tillage * Ntop + (1|Rep) + (1|Years)")), data = df),
    error = function(e) NULL
  )
  if(is.null(model)) return(NULL)

  emm <- emmeans(model, ~ Ntop)
  out <- tryCatch(
    multcomp::cld(emm, Letters = letters, adjust = "tukey"),
    error = function(e) NULL
  )
  if(is.null(out)) return(NULL)

  out <- as.data.frame(out)
  out$Trait <- trait
  out <- out %>%
    rename(Mean = emmean, Letters = .group) %>%
    mutate(Ntop = factor(Ntop, levels = c("N55", "N64", "N73")))
  if("lower.CL" %in% names(out)){
    out <- out %>% rename(Lower_CI = lower.CL)
  } else {
    out$Lower_CI <- NA
  }
  if("upper.CL" %in% names(out)){
    out <- out %>% rename(Upper_CI = upper.CL)
  } else {
    out$Upper_CI <- NA
  }
  out <- out %>%
    dplyr::select(Trait, Ntop, Mean, SE, df, Lower_CI, Upper_CI, Letters) %>%
    arrange(Ntop)
  return(out)
}

Ntop_letters_results <- map_dfr(traits, function(tr){ 
  run_Ntop_letters(data, tr) 
}) %>%
  mutate(Trait = factor(Trait, levels = traits),
         Ntop = factor(Ntop, levels = c("N55", "N64", "N73"))) %>%
  arrange(Trait, Ntop)

Summary <- data %>%
  group_by(Years, Tillage, Ntop) %>%
  summarise(n = n(), .groups = "drop")

wb <- createWorkbook()

write_sheet_styled <- function(sheet_name, df){
  addWorksheet(wb, sheet_name)
  if(is.null(df) || nrow(df) == 0){
    writeData(wb, sheet_name, data.frame(Note = "No result"))
    setColWidths(wb, sheet_name, cols = 1, widths = 30)
    return()
  }
  writeData(wb, sheet_name, df)

  headerStyle <- createStyle(
    textDecoration = "bold",
    halign = "center",
    valign = "center",
    fgFill = "#4472C4",
    fontColour = "white",
    border = "TopBottomLeftRight"
  )
  addStyle(wb, sheet_name, headerStyle, rows = 1, cols = 1:ncol(df))

  if("Trait" %in% colnames(df)){
    colors <- c("#D6E4F0", "#F2DCDB", "#D5E8D4", "#FFF2CC")
    col_idx <- 1
    unique_traits <- unique(df$Trait)
    for(tr in unique_traits){
      rows <- which(df$Trait == tr) + 1
      if(length(rows) > 0){
        fillStyle <- createStyle(fgFill = colors[[(col_idx - 1) %% length(colors) + 1]])
        addStyle(wb, sheet_name, fillStyle, rows = rows, cols = 1:ncol(df), gridExpand = TRUE)
        col_idx <- col_idx + 1
      }
    }
  }
  setColWidths(wb, sheet_name, cols = 1:ncol(df), widths = "auto")
  freezePane(wb, sheet_name, firstRow = TRUE)
}

write_sheet_styled("LMM_ANOVA", LMM_results)
write_sheet_styled("Tukey_abc", Tukey_results)
write_sheet_styled("Tillage_Main_Effect", Tillage_main_results)
write_sheet_styled("Ntop_Comparison", Ntop_main_results)
write_sheet_styled("Ntop_Letters", Ntop_letters_results)
write_sheet_styled("Summary", Summary)

saveWorkbook(wb, file.path(project_dir, "Data/Fig5-yield-statistics.xlsx"), overwrite = TRUE)

cat("\n============================\n",
    "Analysis complete\n",
    "Output: Fig5-yield-statistics.xlsx\n",
    "Traits: ", paste(traits, collapse = ", "), "\n",
    "Fixed effects: Tillage, Ntop\n",
    "Random effects: Rep, Years\n",
    "============================\n")
