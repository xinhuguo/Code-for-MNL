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

# Estimate the MNL normalization constant (n0) from C- and N-acquiring enzymes.
library(ggplot2)
library(lmodel2)
library(dplyr)

dir.create("Fig", showWarnings = FALSE)

data_CN <- readxl::read_excel(input_file, sheet = "Fig.S2") %>%
  filter(is.finite(C_mean), is.finite(N_mean), C_mean > 0, N_mean > 0) %>%
  mutate(
    lnC = log(C_mean),
    lnN = log(N_mean)
  )

reg_CN <- lmodel2(lnC ~ lnN, data = data_CN, nperm = 0)
sma_CN <- subset(reg_CN$regression.results, Method == "SMA")
intercept_CN <- sma_CN$Intercept

n0 <- exp(intercept_CN)
cat("MNL normalization: n =", nrow(data_CN), ", n0 =", n0, "\n")
cor_test <- cor.test(data_CN$lnN, data_CN$lnC)

r_val <- cor_test$estimate
p_val <- cor_test$p.value

formatted_p <- format.pval(p_val, digits = 2)
p_label <- if (startsWith(formatted_p, "<")) {
  paste("p <", sub("^<", "", formatted_p))
} else {
  paste("p =", formatted_p)
}
label_text <- paste0("r = ", round(r_val, 2), "\n", p_label)

y_min <- -4
y_max <- 12
y_breaks <- seq(y_min, y_max, by = 4)
x_min <- min(-4, floor(min(data_CN$lnN) / 4) * 4)
x_max <- max(12, ceiling(max(data_CN$lnN) / 4) * 4)

my_theme <- theme_classic(base_size = 12) +
  theme(
    axis.ticks.length = unit(0.2, "cm"),
    axis.ticks = element_line(linewidth = 0.4),
    axis.line = element_line(linewidth = 0.4),
    legend.position = "none",
    strip.background = element_blank(),
    strip.text = element_text(size = 12)
  )
p1 <- ggplot(data_CN, aes(x = lnN, y = lnC)) +
  geom_point(size = 3,shape=21) +

  geom_abline(intercept = intercept_CN,
              slope = sma_CN$Slope,
              color = "blue", linewidth = 0.8) +

  geom_abline(intercept = 0, slope = 1, linetype = "dashed", color = "black") +

  scale_x_continuous(limits = c(x_min, x_max), breaks = seq(x_min, x_max, by = 4),expand = c(0, 0)) +
  scale_y_continuous(limits = c(y_min, y_max), breaks = y_breaks,expand = c(0, 0)) +
  labs(title = paste0("n0 = ", round(n0, 2)),
       x = "ln(NAG+LAP)", y = "ln(BG)") +
  my_theme+
  annotate(
    "text",
    x = x_min + 0.5,
    y = y_max - 0.5,
    label = label_text,
    hjust = 0,
    vjust = 1,
    size = 4
  )

p1
ggsave("Fig/Fig.S_N0.pdf",  p1,  width = 4,  height = 4)
ggsave("Fig/Fig.S_N0.png", p1, width = 4, height = 4, dpi = 300)
ggsave("Fig/Fig.N0.png",  p1,  width = 4,  height = 4)
