# Shared input and output locations for the submission.
project_dir <- getwd()
input_file <- file.path(project_dir, "Data_for_MNL.xlsx")
if (!file.exists(input_file)) stop("Place Data_for_MNL.xlsx beside the Code folder.")
dir.create("Data", showWarnings = FALSE)
dir.create("Fig", showWarnings = FALSE)
if (!interactive()) options(device = function(...) grDevices::pdf(file = NULL, ...))

# Use explicit ranges to keep the two side-by-side Fig.5 tables separate.
read_block <- function(sheet, range, columns) {
  block <- readxl::read_excel(input_file, sheet = sheet, range = range)
  stopifnot(ncol(block) == length(columns), all(complete.cases(block)))
  names(block) <- columns
  block
}

join_measurements <- function(left, right, keys) {
  stopifnot(!anyDuplicated(left[keys]), !anyDuplicated(right[keys]),
            nrow(left) == nrow(right))
  result <- dplyr::inner_join(left, right, by = keys)
  stopifnot(nrow(result) == nrow(left))
  result
}

read_meta <- function() {
  raw <- readxl::read_excel(input_file, sheet = "Fig.2 Meta")
  stopifnot(!anyDuplicated(raw$id), !anyNA(raw$Studyid))
  # Check the reported effects against both arms before fitting any models.
  md <- raw$MNL_mean_T - raw$MNL_mean_CK
  variance <- raw$MNL_sd_T^2 / raw$MNL_n_T + raw$MNL_sd_CK^2 / raw$MNL_n_CK
  stopifnot(all(abs(md - raw$yi) < 1e-8), all(abs(variance - raw$vi) < 1e-8),
            all(variance > 0))
  dplyr::rename(raw, ID = Studyid, Depth = `Sampleing depth`,
                Straw_dose = Straw_return_rate, Straw_depth_cm = Straw_return_depth_cm,
                Cropnumber = `Cropping system`, Excluded = `Sampling depth_excluded`)
}
