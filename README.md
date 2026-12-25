# Reproducing the MNL analyses

Place the Code directory and Data_for_MNL.xlsx in the same folder. Keep the workbook sheet names, column order, and cached formula values. Use a fresh R session for each analysis. The commands below run from the folder containing the workbook. Each script locates its own directory when invoked by Rscript.

## Packages

Tested with R 4.4.3. Install the required packages once.

```r
install.packages(c("readxl", "openxlsx", "writexl", "dplyr", "tidyr", "purrr",
                   "ggplot2", "scales", "lmodel2", "metafor", "clubSandwich",
                   "multcompView", "lme4", "lmerTest", "emmeans", "multcomp", "plspm"))
```

## Analyses using the workbook

```sh
Rscript Code/Estimate-enzyme-normalization.R
Rscript Code/Meta-overall-effect-and-funnel.R
Rscript Code/Meta-leave-one-study-out.R
Rscript Code/Meta-subgroup-analysis.R
Rscript Code/Stats-Fig3-MNL.R
Rscript Code/Stats-Fig4-NCI.R
Rscript Code/Stats-Fig5-soil-and-microbes.R
Rscript Code/Stats-Fig5-yield.R
Rscript Code/SEM-field-bootstrap.R
Rscript Code/SEM-pot-bootstrap.R
```

The scripts write result tables to Data and plots to Fig. Run the overall model before plotting leave-one-study-out results, including after any workbook update. The overall script generates the diagnostics workbook used by the leave-one-study-out plot. Submission-data.R, MNL-funnel-diagnostics.R and Tianditu-basemap.R are sourced by analysis scripts.

| Analysis                        | Workbook source       | Details                                                                                                                                                                              |
| ------------------------------- | --------------------- | ------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------ |
| Normalization                   | Fig.S2                | Standardized major axis regression, exponentiated intercept                                                                                                                          |
| Meta-analysis                   | Fig.2 Meta            | One comparison per row. Studyid identifies the publication. Check MD and its sampling variance against the two arms. Apply the depth exclusion flag only to sampling depth analyses. |
| Field MNL                       | Fig.3, Fig.S6         | Match year, depth, tillage, straw treatment and replicate. Use the supplied combined N-acquiring activity.                                                                           |
| Pot measurements                | Fig.4, Fig.S7, Fig.S8 | Match stage, tillage, N treatment and replicate. Use the supplied plant and microbial recovery percentages and NCI.                                                                  |
| Field soil and microbial traits | Fig.5 A:J, Fig.S9     | Match tillage, depth, N treatment and replicate.                                                                                                                                     |
| Yield and plant traits          | Fig.5 M:S, Fig.S10    | Match year, tillage, N treatment and replicate.                                                                                                                                      |
| PLS path models                 | Fig.6Field, Fig.6Plot | Separate models with 5,000 case bootstrap samples each.                                                                                                                              |

The workflow starts with the published comparison and experimental tables. The experimental analyses cover the reported variables. Original laboratory calculations, additional soil nutrient measurements and individual LAP and NAG measurements require upstream data.

## Optional maps

Place the Tianditu provincial boundary file (GS 2024 0650) as the only .geojson file beside the workbook. Install maps, sf and patchwork. The scripts read study coordinates and effects from Fig.2 Meta.

```sh
Rscript Code/Map-study-sites.R
Rscript Code/Map-effects.R
```
