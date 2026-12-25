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

keys <- c("Time","Tillage","Ntop","Rep")
data <- join_measurements(
  read_block("Fig.4","A1:G37",c(keys,"Plant_R","Microbiomass_R","NCI")),
  read_block("Fig.S7","A1:G37",c(keys,"BG","Nacq","MNL")), keys)
data <- join_measurements(data, read_block("Fig.S8","A1:J37",
  c(keys,"Shoot_biomass","Root_biomass","Shoot_N","Root_N","AGN","Tillernumber_plot")), keys)
data <- data %>%
  mutate(
    Time=factor(Time, levels=c("GS22","GS25")),
    Tillage=factor(Tillage, levels=c("RT","DB")),
    Ntop=factor(Ntop, levels=c("N55","N64","N73")),
    Rep=factor(Rep)
  )

traits <- c("Shoot_biomass","Root_biomass","Shoot_N","Root_N","AGN","Plant_R",
            "Microbiomass_R","NCI","Tillernumber_plot","BG","MNL","Nacq")

get_sig <- function(p){
  case_when(p<0.001 ~ "***", p<0.01 ~ "**", p<0.05 ~ "*", TRUE ~ "ns")
}

run_LMM_time <- function(df, trait){
  model <- lmer(as.formula(paste0("`", trait, "` ~ Tillage*Ntop +(1|Rep)")), data=df)
  res <- anova(model)
  data.frame(Trait=trait, Effect=rownames(res), NumDF=res$NumDF, DenDF=res$DenDF,
             F_value=res$`F value`, P_value=res$`Pr(>F)`) %>%
    mutate(Significance=get_sig(P_value))
}

LMM_time_results <- map_dfr(traits, function(tr){
  map_dfr(levels(data$Time), function(tm){
    tmp <- run_LMM_time(data %>% filter(Time==tm), tr)
    tmp$Time <- tm
    tmp
  })
})

Time_compare <- LMM_time_results %>%
  filter(Effect %in% c("Tillage","Ntop","Tillage:Ntop")) %>%
  dplyr::select(Trait, Effect, Time, P_value) %>%
  pivot_wider(names_from=Time, values_from=P_value) %>%
  mutate(Both_sig=GS22<0.05 & GS25<0.05)

run_combined <- function(df, trait){
  model <- lmer(as.formula(paste0("`", trait, "` ~ Tillage*Ntop*Time +(1|Rep)")), data=df)
  res <- anova(model)
  data.frame(Trait=trait, Effect=rownames(res), NumDF=res$NumDF, DenDF=res$DenDF,
             F_value=res$`F value`, P_value=res$`Pr(>F)`) %>%
    mutate(Significance=get_sig(P_value))
}

both_traits <- Time_compare %>% filter(Both_sig) %>% pull(Trait) %>% unique()
combined_results <- map_dfr(both_traits, function(tr){ run_combined(data, tr) })

run_Tukey <- function(df, trait){
  model <- lmer(as.formula(paste0("`", trait, "` ~ Tillage*Ntop +(1|Rep)")), data=df)
  emm <- emmeans(model, ~Tillage*Ntop)
  letters <- cld(emm, Letters=letters, adjust="tukey")
  letters <- as.data.frame(letters)
  letters <- letters %>%
    mutate(Trait=trait, Tillage=factor(Tillage, levels=c("RT","DB")),
           Ntop=factor(Ntop, levels=c("N55","N64","N73")))
  return(letters)
}

Tukey_results <- map_dfr(traits, function(tr){
  map_dfr(levels(data$Time), function(tm){
    tmp <- run_Tukey(data %>% filter(Time==tm), tr)
    tmp$Time <- tm
    tmp
  })
})

run_Tillage_main_effect <- function(df, trait) {
  model <- tryCatch({
    lmer(as.formula(paste0("`", trait, "` ~ Tillage*Ntop*Time +(1|Rep)")), data=df)
  }, warning=function(w){
    return(suppressWarnings(lmer(as.formula(paste0("`", trait, "` ~ Tillage*Ntop*Time +(1|Rep)")), data=df)))
  })
  emm <- emmeans(model, ~Tillage | Time*Ntop)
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
    mutate(Trait=trait, Tillage1=gsub(" ", "", Tillage1), Tillage2=gsub(" ", "", Tillage2)) %>%
    filter((Tillage1=="RT" & Tillage2=="DB") | (Tillage1=="DB" & Tillage2=="RT")) %>%
    mutate(Comparison="RT vs DB", Direction=ifelse(Tillage1=="RT", "RT - DB", "DB - RT"))
  result <- result %>%
    rename(Estimate=!!sym(estimate_col), SE=!!sym(SE_col), df=!!sym(df_col),
           t.ratio=!!sym(t_col), p.value=!!sym(p_col)) %>%
    dplyr::select(Trait, Time, Ntop, Comparison, Direction, Estimate, SE, df, t.ratio, p.value) %>%
    mutate(Significance=get_sig(p.value))
  return(result)
}

Tillage_main_results <- map_dfr(traits, function(tr){ run_Tillage_main_effect(data, tr) }) %>%
  mutate(Trait=factor(Trait, levels=traits), Time=factor(Time, levels=c("GS22","GS25")),
         Ntop=factor(Ntop, levels=c("N55","N64","N73"))) %>%
  arrange(Trait, Time, Ntop)

run_Ntop_main_effect <- function(df, trait) {
  model <- tryCatch({
    lmer(as.formula(paste0("`", trait, "` ~ Tillage*Ntop*Time +(1|Rep)")), data=df)
  }, warning=function(w){
    return(suppressWarnings(lmer(as.formula(paste0("`", trait, "` ~ Tillage*Ntop*Time +(1|Rep)")), data=df)))
  })

  emm <- emmeans(model, ~Ntop | Time)

  letters <- cld(emm, Letters=letters, adjust="tukey")
  letters <- as.data.frame(letters)

  letters <- letters %>%
    mutate(Trait = trait,
           Time = factor(Time, levels=c("GS22","GS25")),
           Ntop = factor(Ntop, levels=c("N55","N64","N73"))) %>%
    dplyr::select(Trait, Time, Ntop, emmean, SE, df, lower.CL, upper.CL, .group) %>%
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
         Time = factor(Time, levels=c("GS22","GS25"))) %>%
  arrange(Trait, Time, Ntop)

Tukey_results <- Tukey_results %>%
  mutate(Trait=factor(Trait, levels=traits), Time=factor(Time, levels=c("GS22","GS25")),
         Tillage=factor(Tillage, levels=c("RT","DB")), Ntop=factor(Ntop, levels=c("N55","N64","N73"))) %>%
  arrange(Trait, Time, Ntop, Tillage)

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

  GS22_style <- createStyle(fontColour="#0070C0", textDecoration="bold")
  GS25_style <- createStyle(fontColour="#C00000", textDecoration="bold")
  if("Time" %in% colnames(df)){
    rows_GS22 <- which(df$Time=="GS22") + 1
    if(length(rows_GS22)>0){ addStyle(wb, sheet_name, GS22_style, rows=rows_GS22, cols=1:ncol(df), gridExpand=TRUE, stack=TRUE) }
    rows_GS25 <- which(df$Time=="GS25") + 1
    if(length(rows_GS25)>0){ addStyle(wb, sheet_name, GS25_style, rows=rows_GS25, cols=1:ncol(df), gridExpand=TRUE, stack=TRUE) }
  }

  setColWidths(wb, sheet_name, cols=1:ncol(df), widths="auto")
}

wb <- createWorkbook()
write_trait_sheet(wb, "LMM_ANOVA", LMM_time_results)
write_trait_sheet(wb, "Time_compare", Time_compare)
write_trait_sheet(wb, "Combined_Time", combined_results)
write_trait_sheet(wb, "Tukey_abc", Tukey_results)
write_trait_sheet(wb, "Tillage_Main_Effect", Tillage_main_results)
write_trait_sheet(wb, "Ntop_Main_Effect", Ntop_main_results)
output_file <- file.path(project_dir, "Data", "Fig4_NCI.xlsx")
if (!saveWorkbook(wb, output_file, overwrite = TRUE, returnValue = TRUE)) {
  stop("Cannot save statistical results: ", output_file,
       ". If the workbook is open in Excel, close it and retry.", call. = FALSE)
}

message("Saved: Fig4_NCI.xlsx")
