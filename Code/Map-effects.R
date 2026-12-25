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

# 2. Calculate MD effect size

dat1 <- escalc(

  measure="MD",

  m1i=MNL_mean_T,
  sd1i=MNL_sd_T,
  n1i = MNL_n_T,

  m2i=MNL_mean_CK,
  sd2i=MNL_sd_CK,
  n2i = MNL_n_CK,

  data=data,

  append=TRUE

)

dat1 <- dat1 %>%
  filter(is.finite(yi), is.finite(vi), vi > 0) %>%
  mutate(
    Change_MNL = yi,
    point_alpha = if_else(yi == 0, 1, 0.75)
  )

summary(dat1$Change_MNL)

# 3. Set color break positions

min_value <- min(
  dat1$Change_MNL,
  na.rm=TRUE
)

max_value <- max(
  dat1$Change_MNL,
  na.rm=TRUE
)

max_abs <- max(
  abs(min_value),
  abs(max_value)
)

color_breaks <- c(
  -max_abs,
  -max_abs/2,
  0,
  max_abs/2,
  max_abs
)

color_values <- scales::rescale(
  color_breaks
)

# 4. China map

source(file.path("Code", "Tianditu-basemap.R"), encoding = "UTF-8", local = TRUE)

base_map <- ggplot(dat1) +
  geom_sf(data = china_provinces, inherit.aes = FALSE,
          fill = "#DCDCDC", colour = "grey60", linewidth = 0.26 * 0.6) +
  geom_sf(data = china_outline, inherit.aes = FALSE,
          fill = NA, colour = "#9B9B9B", linewidth = 0.26) +
  geom_sf(data = east_sea_segment, inherit.aes = FALSE,
          colour = "#323232", linewidth = 0.38) +
  coord_sf(xlim = c(72, 136), ylim = c(17, 54.5),
           default_crs = sf::st_crs(4326), datum = NA, expand = FALSE) +
  theme_bw()

# 5. Plot MNL spatial distribution

mp_MNL <- base_map+

  geom_point(

    aes(
      x=Lons,
      y=Lats,
      size=abs(Change_MNL),
      fill=Change_MNL,
      alpha=point_alpha
    ),

    shape=21,
    colour="grey40",
    stroke=0.3

  )+

  scale_fill_gradientn(

    colors=c(
      "#1B5E50",
      "#358978",
      "#FFFFFF",
      "#B77A43",
      "#75451F"
    ),

    values=color_values,
    limits=c(-max_abs, max_abs),

    name="MD of MNL",
    guide=guide_colourbar(barheight=grid::unit(20, "mm"))

  )+

  scale_alpha_identity()+
  scale_size(

    name="Magnitude\nof MD",

    range=c(
      1,
      8
    )

  )+

  scale_x_continuous(
    breaks=NULL,
    expand=c(0,0)
  )+

  scale_y_continuous(
    breaks=NULL,
    expand=c(0,0)
  )+

  labs(
    x=NULL,
    y=NULL
  )+

  theme(

    panel.grid=element_blank(),

    panel.background=
      element_rect(
        fill="#FFFFFF",
        colour=NA
      ),

    legend.background=
      element_blank(),

    legend.key=
      element_blank(),

   legend.position="right",
   legend.justification.right="top",
   legend.spacing.y=grid::unit(2, "pt"),
   legend.key.height=grid::unit(9, "pt"),
   legend.margin=margin(2, 2, 2, 2),
   legend.title=element_text(size=9),
   legend.text=element_text(size=8),

    axis.text=
      element_blank(),

    axis.title=
      element_blank(),

    axis.ticks=
      element_blank(),

    panel.border = element_blank()

  )
south_china_sea_inset <- function(china_provinces, china_outline,
                                  boundary_color = "#9B9B9B", boundary_width = 0.2) {
  inset_coasts <- ggplot2::map_data(
    "world", region = c("Vietnam", "Philippines", "Malaysia", "Brunei",
                        "Indonesia", "Cambodia", "Thailand", "Singapore")
  )
  ggplot() +
    geom_polygon(data = inset_coasts, aes(long, lat, group = group),
                 fill = "#EFEFEF", colour = "#C2C2C2", linewidth = 0.2) +
    geom_sf(data = china_provinces, fill = "#DCDCDC", colour = boundary_color,
            linewidth = boundary_width) +
    geom_sf(data = china_outline, fill = NA, colour = "#9B9B9B", linewidth = 0.2) +
    geom_sf(data = south_sea_dashes, colour = "#323232", linewidth = 0.38) +
    coord_sf(xlim = c(104, 123.5), ylim = c(1, 23.6),
             default_crs = sf::st_crs(4326), datum = NA, expand = FALSE) +
    labs(title = "South China Sea Islands") +
    theme_void(base_size = 7) +
    theme(
      plot.title = element_text(hjust = 0.5, margin = margin(b = 2)),
      panel.border = element_rect(colour = "#737373", fill = NA, linewidth = 0.3)
    )

}
south_sea_map <- south_china_sea_inset(china_provinces, china_outline,
                                      boundary_color = "grey60", boundary_width = 0.2 * 0.6)

map_with_inset <- patchwork::wrap_plots(
  A = mp_MNL, B = patchwork::guide_area(), C = south_sea_map,
  design = "AB\nAC", widths = c(4.1, 1.05), heights = c(1.62, 1),
  guides = "collect"
)
if (interactive()) print(map_with_inset)
ggsave(file.path("Fig", "Fig.2map.pdf"), map_with_inset, device = cairo_pdf,
       width = 7.2, height = 4)
ggsave(file.path("Fig", "Fig.2map.png"), map_with_inset, width = 7.2, height = 4, dpi = 300)

##==================================================

