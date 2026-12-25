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

library(metafor)
library(dplyr)
library(readxl)

dir.create("Fig", showWarnings = FALSE)
data <- read_meta() %>% mutate(studyid = ID)

dat <- escalc(

  measure = "MD",

  m1i = MNL_mean_T,
  sd1i = MNL_sd_T,
  n1i = MNL_n_T,

  m2i = MNL_mean_CK,
  sd2i = MNL_sd_CK,
  n2i = MNL_n_CK,

  data = data,

  append = TRUE

)

dat <- dat %>%
  filter(
    !is.na(studyid), is.finite(yi), is.finite(vi), vi > 0
  ) %>%
  mutate(

    significant = abs(yi) > qnorm(0.975) * sqrt(vi),
    forest_color = case_when(
      !significant ~ "grey70",
      yi >= 0 ~ "#A66C34",
      TRUE ~ "#328D7A"
    ),
    funnel_color = if_else(significant, "#E07E3D", "grey70")
  )

# 4. Multilevel random-effect model
m1 <- rma.mv(

  yi,
  vi,

  random = ~1 | studyid,

  method = "REML",

  data = dat,
  sparse = TRUE
)

summary(m1)

# 5. Sort effect sizes

dat2 <- dat %>%
  arrange(desc(yi))

# 6. Cumulative effect plot
overall <- predict(m1, level = 95)
summary_row <- -0.7
summary_label_row <- 22

draw_effect_forest <- function() {
  par(
    mar=c(4.4,4,2,2),
    xaxs = "i", yaxs = "i"
  )

  forest( x = dat2$yi, vi = dat2$vi, slab = rep("", nrow(dat2)),
          annotate = FALSE, header = FALSE, xlab = "Mean difference in MNL",
          pch = 19, cex = 0.8, psize = 1, efac = 0,
          xlim = c(-4,4), ylim = c(-2.6, nrow(dat2) + 3.5), at = seq(-4,4,by=2),
          textpos = c(NA,NA), refline = NA,
          col = dat2$forest_color )

  #====================================================
  # 7. Add pooled effect
  #====================================================
  addpoly(

    m1,

    row = summary_row,
    efac = 0.55,

    mlab = "",

    annotate = FALSE,

    col = "#E85549"
  )
  #====================================================
  # 8. Overall effect line
  #====================================================

  abline(
    v = coef(m1),

    lty = "dashed",

    col = "#E85549",

    lwd = 1.8

  )

  abline(
    v=0,
    lty="dotted",
    col="gray25",
    lwd=1.8
  )

  #====================================================
  # 9. Add individual points
  #====================================================
  points(

    dat2$yi,

    rev(seq_along(dat2$yi)),

    pch = 19,

    cex = 0.3,

    col = dat2$forest_color
  )

  text(
    x = -3.8,
    y = summary_label_row,
    labels = sprintf(
      "Overall effect: %.2f\n95%% CI: [%.2f, %.2f]",
      overall$pred, overall$ci.lb, overall$ci.ub
    ),
    adj = c(0, 0.5),
    cex = 0.8
  )
}

pdf(
  file.path("Fig", "Fig.2b.pdf"),
  width = 5,
  height = 8.3304)
draw_effect_forest()
dev.off()

png(file.path("Fig", "Fig.2b.png"), width = 5, height = 8.3304, units = "in", res = 300)
draw_effect_forest()
dev.off()

# 6. Funnel Plot

draw_funnel <- function() {

  par(xaxs = "i")
  funnel_breaks <- seq(-3, 3, by = 1.5)
  funnel(
    m1,
    main = "Funnel Plot - Mean Difference",
    xlim = c(-3, 3),
    at = numeric(0),
    level = c(90, 95, 99),
    shade = c("white", "gray", "darkgray"),
    col = "#262626",
    pch = 21,
    bg = dat$funnel_color,
    cex = 1.2,
    lwd = 1.5 ,
    ylim = c(0.64, 0)
  )

  axis(1, at = funnel_breaks)

  abline(v = 0, lty = 2, col = "black", lwd = 1.5)

  # abline(h = 0, lty = 2, col = "gray")

  legend(
    "topright",
    legend = c("90% CI", "95% CI", "99% CI"),
    fill = c("white", "gray", "darkgray"),
    border = "black",
    cex = 0.8
  )

  box()
}

pdf(file.path("Fig", "Fig.S_funnel_plot.pdf"),
    width = 8,
    height = 8,
    pointsize = 12)
draw_funnel()
dev.off()

png(file.path("Fig", "Fig.S_funnel_plot.png"), width = 8, height = 8, units = "in", res = 300, pointsize = 12)
draw_funnel()
dev.off()

cat("Fig/Fig.S_funnel_plot.pdf\n")

source(file.path("Code", "MNL-funnel-diagnostics.R"), encoding = "UTF-8", local = TRUE)
write_funnel_diagnostics(m1, dat, file.path("Data", "Funnel_diagnostics_China_field.xlsx"))
