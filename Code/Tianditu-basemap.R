# Tianditu basemap.

basemap_path <- list.files(pattern = "[.]geojson$", ignore.case = TRUE)
if (length(basemap_path) != 1L) stop("Place one Tianditu provincial GeoJSON beside Code.")
basemap <- sf::st_read(basemap_path, quiet = TRUE)
geometry_type <- sf::st_geometry_type(basemap)
china_provinces <- basemap[geometry_type %in% c("POLYGON", "MULTIPOLYGON"), ]
china_provinces <- sf::st_transform(china_provinces, 4326)
stopifnot(nrow(china_provinces) == 34L)

boundary_lines <- sf::st_geometry(basemap[geometry_type == "MULTILINESTRING", ])
sea_boundary <- boundary_lines[lengths(boundary_lines) == 10L]
stopifnot(length(sea_boundary) == 1L)
sea_segments <- sf::st_cast(sf::st_transform(sea_boundary, 4326), "LINESTRING")
south_sea_dashes <- sea_segments[vapply(sea_segments, function(line) max(line[, 2L]) < 23, logical(1))]
east_sea_segment <- sea_segments[vapply(sea_segments, function(line) min(line[, 2L]) > 23, logical(1))]
stopifnot(length(south_sea_dashes) == 9L, length(east_sea_segment) == 1L)

china_outline <- sf::st_geometry(china_provinces) |>
  sf::st_transform(3857) |>
  sf::st_make_valid() |>
  sf::st_union() |>
  sf::st_cast("POLYGON")
china_outline <- sf::st_sfc(
  lapply(china_outline, function(part) sf::st_polygon(list(part[[1L]]))),
  crs = sf::st_crs(china_outline)
) |> sf::st_transform(4326)
