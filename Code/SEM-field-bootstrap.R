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

library(plspm)
library(openxlsx)
data <- as.data.frame(read_block("Fig.6Field", "A1:I19",
  c("Bacteria","Fungi","GNM","NO","NH","AGN","Tillernumber","SS","Yield")))

inner_model <- matrix(c(
  0,	0,	0,	0,	0,	0,
  1,	0,	0,	0,	0,	0,
  0,	1,	0,	0,	0,	0,
  0,	0,	1,	0,	0,	0,
  0,	0,	0,	1,	0,	0,
  0,	0,	0,	0,	1,	0
)
  ,nrow = 6, ncol=6, byrow = TRUE)
colnames(inner_model)<-rownames(inner_model)<-c("A", "B", "C", "D", "E" ,"F")
outer_model=list(1:2,3,4:5,6:7,8,9)
modes<-c("A","A","A","A","A","A")
constructs <- c("Microbial abundance","GNM","Inorganic N","Seedling growth","Spike number","Yield")
stopifnot(all(complete.cases(data)), nrow(data)==18)
set.seed(7301)
# Exploratory case bootstrap. Each draw resamples whole rows within this model.
pls_model <- plspm(data,inner_model,outer_model,modes,boot.val=TRUE,br=5000)
boot_paths <- pls_model$boot$paths
stopifnot(nrow(boot_paths)==length(constructs)-1L, all(is.finite(as.matrix(boot_paths))))
rownames(boot_paths) <- paste(head(constructs,-1), "->", tail(constructs,-1))
print(boot_paths)

plot(pls_model,what="loadings",arr.width=0.1,lcol='gray')
summary(pls_model)

plot(pls_model,what="weight",
     arr.width=0.1,
     colpos="firebrick1",
     colneg="darkgreen",
     lcol="black")

pls_model$path_coefs
pls_model$inner_model
pls_model$gof
pls_model$inner_summary

inner_model_df <- do.call(rbind, lapply(names(pls_model$inner_model), function(nm) {
  x <- pls_model$inner_model[[nm]]
  x <- as.data.frame(x)
  x$Response <- nm
  x
}))

path_coefs <- as.data.frame(pls_model$path_coefs)
gof        <- data.frame(GOF = pls_model$gof)
inner_sum  <- as.data.frame(pls_model$inner_summary)

write.xlsx(
  list(
    Path_Coefficients = path_coefs,
    Bootstrap_paths = boot_paths,
    Bootstrap_total = pls_model$boot$total.efs,
    Bootstrap_R2 = pls_model$boot$rsq,
    Bootstrap_loadings = pls_model$boot$loadings,
    Constructs = data.frame(Code=rownames(inner_model), Construct=constructs),
    Inner_Model       = inner_model_df,
    GOF               = gof,
    Inner_Summary     = inner_sum
  ),
  file = file.path(project_dir, "Data/Fig.6_PLS-PM_Field.xlsx"),
  overwrite = TRUE,
  rowNames = TRUE
)
