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

keys <- c("Tillage","Depth","Ntop","Rep")
data_combined <- join_measurements(
  read_block("Fig.5","A1:J37",c(keys,"MGR","GNM","NUE","B","F","F_B")),
  read_block("Fig.S9","A1:H37",c(keys,"NO","NH","MBN","MBC_N")), keys)
numeric_traits <- c("MGR", "GNM", "NUE", "B", "F", "F_B", 
                    "MBN", "NO", "NH", "MBC_N")

data_combined <- data_combined %>%
  mutate(across(all_of(numeric_traits), ~ as.numeric(as.character(.))))

glimpse(data_combined)

data <- data_combined %>%
  mutate(
    Tillage = factor(Tillage, levels=c("RT","DB")),
    Depth = factor(Depth, levels=c("20","40")),
    Ntop = factor(Ntop, levels=c("N55","N64","N73")),
    Rep = factor(Rep)
  )

traits <- c("MGR", "GNM", "NUE", "B", "F", "F_B", "MBN", "NO", "NH", "MBC_N")

get_sig <- function(p){
  case_when(p<0.001 ~ "***", p<0.01 ~ "**", p<0.05 ~ "*", TRUE ~ "ns")
}

run_LMM <- function(df, trait){
  model <- lmer(as.formula(paste0("`", trait, "` ~ Tillage*Ntop*Depth + (1|Rep)")), data=df)
  res <- anova(model)
  data.frame(Trait=trait, Effect=rownames(res), NumDF=res$NumDF, DenDF=res$DenDF,
             F_value=res$`F value`, P_value=res$`Pr(>F)`) %>%
    mutate(Significance=get_sig(P_value))
}

LMM_results <- map_dfr(traits, function(tr){
  run_LMM(data, tr)
})

run_Tukey <- function(df, trait, depth_level){
  df_subset <- df %>% filter(Depth == depth_level)
  model <- lmer(as.formula(paste0("`", trait, "` ~ Tillage*Ntop + (1|Rep)")), data=df_subset)
  emm <- emmeans(model, ~Tillage*Ntop)
  letters <- cld(emm, Letters=letters, adjust="tukey")
  letters <- as.data.frame(letters)
  letters <- letters %>%
    mutate(Trait=trait,
           Depth = depth_level,
           Tillage=factor(Tillage, levels=c("RT","DB")),
           Ntop=factor(Ntop, levels=c("N55","N64","N73")))
  return(letters)
}

Tukey_results <- map_dfr(traits, function(tr){
  map_dfr(levels(data$Depth), function(dp){
    run_Tukey(data, tr, dp)
  })
})

run_Tillage_main_effect <- function(df, trait) {
  model <- lmer(as.formula(paste0("`", trait, "` ~ Tillage*Ntop*Depth + (1|Rep)")), data=df)

  emm <- emmeans(model, ~Tillage | Depth*Ntop)
  contrast_result <- contrast(emm, method="pairwise", adjust="tukey")
  result <- as.data.frame(contrast_result)

  col_names <- colnames(result)
  estimate_col <- ifelse("estimate" %in% col_names, "estimate", ifelse("Estimate" %in% col_names, "Estimate", NA))
  SE_col <- ifelse("SE" %in% col_names, "SE", ifelse("se" %in% col_names, "se", NA))
  df_col <- ifelse("df" %in% col_names, "df", ifelse("DF" %in% col_names, "DF", NA))
  t_col <- ifelse("t.ratio" %in% col_names, "t.ratio", ifelse("t" %in% col_names, "t", NA))
  p_col <- ifelse("p.value" %in% col_names, "p.value", ifelse("p" %in% col_names, "p", NA))

  result <- result %>%
    separate(contrast, into=c("Tillage1","Tillage2"), sep=" - ") %>%
    mutate(Trait=trait, 
           Tillage1=gsub(" ", "", Tillage1), 
           Tillage2=gsub(" ", "", Tillage2)) %>%
    filter((Tillage1=="RT" & Tillage2=="DB") | (Tillage1=="DB" & Tillage2=="RT")) %>%
    mutate(Comparison="RT vs DB", 
           Direction=ifelse(Tillage1=="RT", "RT - DB", "DB - RT"))

  result <- result %>%
    rename(Estimate=!!sym(estimate_col), SE=!!sym(SE_col), df=!!sym(df_col),
           t.ratio=!!sym(t_col), p.value=!!sym(p_col)) %>%
    dplyr::select(Trait, Depth, Ntop, Comparison, Direction, Estimate, SE, df, t.ratio, p.value) %>%
    mutate(Significance=get_sig(p.value))

  return(result)
}

Tillage_main_results <- map_dfr(traits, function(tr){ 
  run_Tillage_main_effect(data, tr) 
}) %>%
  mutate(Trait=factor(Trait, levels=traits),
         Depth=factor(Depth, levels=c("20","40")),
         Ntop=factor(Ntop, levels=c("N55","N64","N73"))) %>%
  arrange(Trait, Depth, Ntop)

run_Ntop_main_effect <- function(df, trait) {
  model <- lmer(as.formula(paste0("`", trait, "` ~ Tillage*Ntop*Depth + (1|Rep)")), data=df)

  emm <- emmeans(model, ~Ntop | Depth)

  letters <- cld(emm, Letters=letters, adjust="tukey")
  letters <- as.data.frame(letters)

  letters <- letters %>%
    mutate(Trait = trait,
           Depth = factor(Depth, levels=c("20","40")),
           Ntop = factor(Ntop, levels=c("N55","N64","N73"))) %>%
    dplyr::select(Trait, Depth, Ntop, emmean, SE, df, lower.CL, upper.CL, .group) %>%
    rename(Mean = emmean,
           Lower_CI = lower.CL,
           Upper_CI = upper.CL,
           Letters = .group)

  return(letters)
}

Ntop_main_results <- map_dfr(traits, function(tr){ 
  run_Ntop_main_effect(data, tr) 
}) %>%
  mutate(Trait = factor(Trait, levels=traits),
         Depth = factor(Depth, levels=c("20","40"))) %>%
  arrange(Trait, Depth, Ntop)

Tukey_results <- Tukey_results %>%
  mutate(Trait=factor(Trait, levels=traits),
         Depth=factor(Depth, levels=c("20","40")),
         Tillage=factor(Tillage, levels=c("RT","DB")), 
         Ntop=factor(Ntop, levels=c("N55","N64","N73"))) %>%
  arrange(Trait, Depth, Ntop, Tillage)

write_trait_sheet <- function(wb, sheet_name, df){
  if("Trait" %in% colnames(df)) { df <- df %>% dplyr::select(Trait, everything()) }
  addWorksheet(wb, sheet_name)
  writeData(wb, sheet_name, df)

  headerStyle <- createStyle(textDecoration="bold", halign="center", border="Bottom")
  addStyle(wb, sheet_name, headerStyle, rows=1, cols=1:ncol(df))

  grayStyle <- createStyle(fgFill="#E7E6E6")
  if("Trait" %in% colnames(df)) {
    trait_order <- unique(df$Trait)
    for(i in seq_along(trait_order)){
      if(i %% 2 == 0){
        rows <- which(df$Trait == trait_order[i]) + 1
        addStyle(wb, sheet_name, grayStyle, rows=rows, cols=1:ncol(df), gridExpand=TRUE)
      }
    }
  }

  depth20_style <- createStyle(fontColour="#0070C0", textDecoration="bold")
  depth40_style <- createStyle(fontColour="#C00000", textDecoration="bold")
  if("Depth" %in% colnames(df)){
    rows_20 <- which(df$Depth=="20") + 1
    if(length(rows_20)>0){ addStyle(wb, sheet_name, depth20_style, rows=rows_20, cols=1:ncol(df), gridExpand=TRUE, stack=TRUE) }
    rows_40 <- which(df$Depth=="40") + 1
    if(length(rows_40)>0){ addStyle(wb, sheet_name, depth40_style, rows=rows_40, cols=1:ncol(df), gridExpand=TRUE, stack=TRUE) }
  }

  setColWidths(wb, sheet_name, cols=1:ncol(df), widths="auto")
}

wb <- createWorkbook()
write_trait_sheet(wb, "LMM_ANOVA", LMM_results)
write_trait_sheet(wb, "Tukey_abc", Tukey_results)
write_trait_sheet(wb, "Tillage_Main_Effect", Tillage_main_results)
write_trait_sheet(wb, "Ntop_Main_Effect", Ntop_main_results)
saveWorkbook(wb, file.path(project_dir, "Data/Fig5-soil-and-microbe-statistics.xlsx"), overwrite=TRUE)

message("Saved: Fig5-soil-and-microbe-statistics.xlsx")

