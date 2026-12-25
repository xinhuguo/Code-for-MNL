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

library(ggplot2)
library(maps)
library(scales)
library(dplyr)
library(readxl)
library(metafor)

# 1. Read data

dir.create("Fig", showWarnings = FALSE)
data <- read_meta() %>% mutate(studyid = ID)

sites <- data %>% filter(is.finite(Lons), is.finite(Lats)) %>% distinct(Lons, Lats)

source(file.path("Code", "Tianditu-basemap.R"), encoding = "UTF-8", local = TRUE)

base_map <- ggplot(sites) +
  geom_sf(data = china_outline, inherit.aes = FALSE,
          fill = "#DCDCDC", colour = NA) +
  geom_sf(data = east_sea_segment, inherit.aes = FALSE,
          colour = "#323232", linewidth = 0.38) +
  coord_sf(xlim = c(72, 136), ylim = c(17, 54.5),
           default_crs = sf::st_crs(4326), datum = NA, expand = FALSE) +
  theme_bw()

site_map <- base_map +
  geom_point(aes(Lons, Lats), size = 2.0, colour = "grey25") +
  theme(panel.grid = element_blank(), axis.text = element_blank(),
        axis.title = element_blank(), axis.ticks = element_blank(),
        panel.border = element_blank())

south_china_sea_inset <- function(china_outline) {
  inset_coasts <- ggplot2::map_data(
    "world", region = c("Vietnam", "Philippines", "Malaysia", "Brunei",
                        "Indonesia", "Cambodia", "Thailand", "Singapore")
  )
  ggplot() +
    geom_polygon(data = inset_coasts, aes(long, lat, group = group),
                 fill = "#EFEFEF", colour = NA) +
    geom_sf(data = china_outline, fill = "#DCDCDC", colour = NA) +
    geom_sf(data = south_sea_dashes, colour = "#323232", linewidth = 0.38) +
    coord_sf(xlim = c(104, 123.5), ylim = c(1, 23.6),
             default_crs = sf::st_crs(4326), datum = NA, expand = FALSE) +
    labs(title = "South China Sea Islands") +
    theme_void(base_size = 7) +
    theme(
      plot.title = element_text(hjust = 0.5, margin = margin(b = 2))
    )

}
south_sea_map <- south_china_sea_inset(china_outline)

map_with_inset <- patchwork::wrap_plots(
  A = site_map, B = patchwork::plot_spacer(), C = south_sea_map,
  design = "AB\nAC", widths = c(4.1, 1.05), heights = c(1.62, 1)
)
if (interactive()) print(map_with_inset)
ggsave(file.path("Fig", "Fig.1map.pdf"), map_with_inset, device = cairo_pdf,
       width = 7.2, height = 4)
ggsave(file.path("Fig", "Fig.1map.png"), map_with_inset, width = 7.2, height = 4, dpi = 300)
