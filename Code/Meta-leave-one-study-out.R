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

# Meta leave one study out.
library(readxl)
library(dplyr)
library(ggplot2)

source_file <- file.path(project_dir, "Data", "Funnel_diagnostics_China_field.xlsx")
if (!file.exists(source_file)) {
  stop("Missing leave-one-study-out workbook: ", source_file,
       ". Run Code/Meta-overall-effect-and-funnel.R to create it.", call. = FALSE)
}
loo <- read_excel(source_file, sheet = "Leave_one_ID_out") %>%
  arrange(MD, Excluded_ID)
overall <- read_excel(source_file, sheet = "Overall_and_heterogeneity")
stopifnot(nrow(overall) == 1L, nrow(loo) == overall$studies,
          !anyDuplicated(loo$Excluded_ID),
          all(loo$Effects_removed + loo$k == overall$k),
          all(loo$CI_low <= loo$MD & loo$MD <= loo$CI_high))
write.csv(loo, file.path(project_dir, "Data", "Leave_one_ID_out.csv"), row.names = FALSE,
          fileEncoding = "UTF-8")

plot_data <- mutate(loo, Omitted = factor(Excluded_ID, levels = Excluded_ID))
p <- ggplot(plot_data, aes(x = Omitted, y = MD)) +
  geom_hline(yintercept = 0, color = "grey45", linetype = "dotted", linewidth = 0.35) +
  geom_hline(yintercept = overall$MD, color = "#A66836", linetype = "dashed", linewidth = 0.5) +
  geom_errorbar(aes(ymin = CI_low, ymax = CI_high),
                width = 0, linewidth = 0.25, color = "#56716C") +
  geom_point(size = 1.25, color = "#236E61") +
  labs(
    title = "Leave-one-study-out analysis of MNL",
    x = "Omitted study", y = "Pooled ΔMNL (95% CI)"
  ) +
  scale_y_continuous(limits = c(-0.1, 0.1), breaks = seq(-0.1, 0.1, by = 0.05),
                     expand = c(0, 0)) +
  theme_classic(base_size = 10) +
  theme(axis.text.x = element_blank(),
        axis.ticks.x = element_blank())

width_mm <- 210
name <- file.path(project_dir, "Fig", "Fig.S_leave_one_ID_out")
ggsave(paste0(name, ".pdf"), p, device = cairo_pdf, width = width_mm, height = 70, units = "mm")
ggsave(paste0(name, ".png"), p, width = width_mm, height = 70, units = "mm", dpi = 240)

