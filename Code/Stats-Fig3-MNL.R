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

keys <- c("Years","Depth","Tillage","Straw","Rep")
data <- join_measurements(
  read_block("Fig.3","A1:F109",c(keys,"MNL")),
  read_block("Fig.S6","A1:G109",c(keys,"BG","Nacq")), keys)
data <- data %>%
  mutate(
    Years = factor(Years),
    Depth = factor(Depth, levels=c("20","40")),
    Tillage = factor(Tillage, levels=c("RT","DB")),
    Straw = factor(Straw, levels=c("NS","S")),

    Rep = factor(Rep)
  )

data %>% 
  group_by(Years) %>% 
  summarise(Depth_levels = paste(unique(Depth), collapse=", "))

traits <- c("BG", "MNL","Nacq")

get_sig <- function(p){
  case_when(p<0.001 ~ "***", p<0.01 ~ "**", p<0.05 ~ "*", TRUE ~ "ns")
}

run_LMM <- function(df, trait){

  model <- lmer(as.formula(paste0("`", trait, "` ~ Tillage*Straw*Depth + (1|Rep/Years)")), data=df)
  res <- anova(model)
  data.frame(Trait=trait, Effect=rownames(res), NumDF=res$NumDF, DenDF=res$DenDF,
             F_value=res$`F value`, P_value=res$`Pr(>F)`) %>%
    mutate(Significance=get_sig(P_value))
}

LMM_results <- map_dfr(traits, function(tr){
  run_LMM(data, tr)
})

run_Tukey <- function(df, trait){
  model <- lmer(as.formula(paste0("`", trait, "` ~ Tillage*Straw*Depth + (1|Rep/Years)")), data=df)
  emm <- emmeans(model, ~Tillage*Straw*Depth)
  letters <- cld(emm, Letters=letters, adjust="tukey")
  letters <- as.data.frame(letters)
  letters <- letters %>%
    mutate(Trait=trait, 
           Tillage=factor(Tillage, levels=c("RT","DB")),
           Straw=factor(Straw, levels=c("NS","S")),
           Depth=factor(Depth, levels=c("20","40")))
  return(letters)
}

Tukey_results <- map_dfr(traits, function(tr){
  run_Tukey(data, tr)
})

run_Tillage_main_effect <- function(df, trait) {
  model <- lmer(as.formula(paste0("`", trait, "` ~ Tillage*Straw*Depth + (1|Rep/Years)")), data=df)

  emm <- emmeans(model, ~Tillage | Depth*Straw)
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
    dplyr::select(Trait, Depth, Straw, Comparison, Direction, Estimate, SE, df, t.ratio, p.value) %>%
    mutate(Significance=get_sig(p.value))

  return(result)
}

Tillage_main_results <- map_dfr(traits, function(tr){ 
  run_Tillage_main_effect(data, tr) 
}) %>%
  mutate(Trait=factor(Trait, levels=traits),
         Depth=factor(Depth, levels=c("20","40")),
         Straw=factor(Straw, levels=c("NS","S"))) %>%
  arrange(Trait, Depth, Straw)

run_Straw_main_effect <- function(df, trait) {
  model <- lmer(as.formula(paste0("`", trait, "` ~ Tillage*Straw*Depth + (1|Rep/Years)")), data=df)

  emm <- emmeans(model, ~Straw | Depth)
  contrast_result <- contrast(emm, method="pairwise", adjust="tukey")
  result <- as.data.frame(contrast_result)

  col_names <- colnames(result)
  estimate_col <- ifelse("estimate" %in% col_names, "estimate", ifelse("Estimate" %in% col_names, "Estimate", NA))
  SE_col <- ifelse("SE" %in% col_names, "SE", ifelse("se" %in% col_names, "se", NA))
  df_col <- ifelse("df" %in% col_names, "df", ifelse("DF" %in% col_names, "DF", NA))
  t_col <- ifelse("t.ratio" %in% col_names, "t.ratio", ifelse("t" %in% col_names, "t", NA))
  p_col <- ifelse("p.value" %in% col_names, "p.value", ifelse("p" %in% col_names, "p", NA))

  result <- result %>%
    separate(contrast, into=c("Straw1","Straw2"), sep=" - ") %>%
    mutate(Trait=trait, 
           Straw1=gsub(" ", "", Straw1), 
           Straw2=gsub(" ", "", Straw2),
           Comparison=paste0(Straw1, " vs ", Straw2))

  result <- result %>%
    rename(Estimate=!!sym(estimate_col), SE=!!sym(SE_col), df=!!sym(df_col),
           t.ratio=!!sym(t_col), p.value=!!sym(p_col)) %>%
    dplyr::select(Trait, Depth, Comparison, Estimate, SE, df, t.ratio, p.value) %>%
    mutate(Significance=get_sig(p.value))

  return(result)
}

Straw_main_results <- map_dfr(traits, function(tr){ 
  run_Straw_main_effect(data, tr) 
}) %>%
  mutate(Trait=factor(Trait, levels=traits),
         Depth=factor(Depth, levels=c("20","40"))) %>%
  arrange(Trait, Depth, Comparison)

Tukey_results <- Tukey_results %>%
  mutate(Trait=factor(Trait, levels=traits),
         Depth=factor(Depth, levels=c("20","40")),
         Tillage=factor(Tillage, levels=c("RT","DB")), 
         Straw=factor(Straw, levels=c("NS","S"))) %>%
  arrange(Trait, Depth, Straw, Tillage)

write_trait_sheet <- function(wb, sheet_name, df){
  if(is.null(df) || nrow(df)==0) {
    df <- data.frame(Message="No data available for this analysis")
    addWorksheet(wb, sheet_name)
    writeData(wb, sheet_name, df)
    setColWidths(wb, sheet_name, cols=1, widths="auto")
    return()
  }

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
write_trait_sheet(wb, "Straw_Main_Effect", Straw_main_results)
saveWorkbook(wb, file.path(project_dir, "Data/Fig3-MNL-statistics.xlsx"), overwrite=TRUE)

message("Saved: Fig3-MNL-statistics.xlsx")
