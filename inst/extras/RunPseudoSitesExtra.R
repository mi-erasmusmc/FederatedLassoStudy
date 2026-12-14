# Runs runPseudoSiteAnalysis() on intermediate pseudo-site sizes (1000, 500,
# 250, and 50 expected outcomes per site; phenotype predictors, all tasks and
# held-out databases) to complement RunPseudoSites.R (whole DB, 100, 30, 10)
# without rerunning the natural-site splits.
# From the study's working directory (the one holding data/ and results/), in R:
#
#   source(system.file("extras", "RunPseudoSitesExtra.R", package = "FederatedLassoStudy"))
#
# (Or source(".../FederatedLassoStudy/inst/extras/RunPseudoSitesExtra.R") directly
# without reinstalling the package, since R/ is unchanged.)
#
# Writes results/pseudoSitesExtra/export and pseudoSitesExtra.tar.gz.
# Set `sites`, `dataRoot`, `cores`, or `outcomesPerSite` before sourcing to change them.

library(FederatedLassoStudy)
if (!exists("sites", inherits = FALSE)) sites <- c("MDCD", "MDCR", "CCAE", "JMDC", "OPTUMEHR")
if (!exists("dataRoot", inherits = FALSE)) dataRoot <- "data"
if (!exists("cores", inherits = FALSE)) cores <- 4L
if (!exists("outcomesPerSite", inherits = FALSE)) outcomesPerSite <- c(1000, 500, 250, 50)

started <- Sys.time()
tables <- runPseudoSiteAnalysis(
  dataRoot,
  sites,
  Sys.glob("results/final/*"),
  "results/pseudoSitesExtra",
  outcomesPerSite = outcomesPerSite,
  cores = cores,
  siteLabelDirectory = NULL
)
bundle <- Sys.glob("results/pseudoSitesExtra/export/*.csv")
utils::tar("pseudoSitesExtra.tar.gz", files = bundle, compression = "gzip", tar = "internal")
checks <- tables$pseudoSites$check
message(sprintf(
  "\n%s  Wrote pseudoSitesExtra.tar.gz (%d files) after %.1f h. Largest check difference %.2g (should be near 0).",
  format(Sys.time(), "%H:%M"),
  length(bundle),
  as.numeric(difftime(Sys.time(), started, units = "hours")),
  max(checks, na.rm = TRUE)
))
