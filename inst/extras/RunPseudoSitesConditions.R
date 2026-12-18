# Runs runPseudoSiteAnalysis() on condition predictors (all tasks, all 5 held-out
# databases, full 8-level grid: whole DBs + 1000, 500, 250, 100, 50, 30, and 10
# expected outcomes per site) with per-fold checkpointing and a clean progress log.
#
# From the study's working directory (the one holding data/ and results/), in R:
#
#   source(system.file("extras", "RunPseudoSitesConditions.R", package = "FederatedLassoStudy"))
#
# Progress can be checked cleanly at any time via:
#   readLines("results/pseudoSitesConditions/progress.log")
#
# Writes results/pseudoSitesConditions/export/{pseudoSites,pseudoSiteCounts}.csv
# and pseudoSitesConditions.tar.gz.
# Set `sites`, `dataRoot`, `cores`, `outcomesPerSite`, or `siteLabelDirectory`
# before sourcing to override defaults.

library(FederatedLassoStudy)
if (!exists("sites", inherits = FALSE)) sites <- c("MDCD", "MDCR", "CCAE", "JMDC", "OPTUMEHR")
if (!exists("dataRoot", inherits = FALSE)) dataRoot <- "data"
if (!exists("cores", inherits = FALSE)) cores <- 4L
if (!exists("outcomesPerSite", inherits = FALSE)) outcomesPerSite <- c(1000, 500, 250, 100, 50, 30, 10)
if (!exists("siteLabelDirectory", inherits = FALSE)) siteLabelDirectory <- NULL

outRoot <- "results/pseudoSitesConditions"
foldsRoot <- file.path(outRoot, "folds")
exportDir <- file.path(outRoot, "export")
logFile <- file.path(outRoot, "progress.log")
dir.create(foldsRoot, recursive = TRUE, showWarnings = FALSE)
dir.create(exportDir, recursive = TRUE, showWarnings = FALSE)

tasks <- names(studyTasks())
mainDirs <- Sys.glob("results/final/*")
jobs <- expand.grid(holdout = sites, task = tasks, stringsAsFactors = FALSE)
totalJobs <- nrow(jobs)

logLine <- function(msg) {
  line <- paste0(format(Sys.time(), "%Y-%m-%d %H:%M:%S"), "  ", msg)
  cat(line, "\n", file = logFile, append = TRUE)
  message(line)
}

started <- Sys.time()
logLine(sprintf(
  "Starting condition pseudo-sites (%d folds; cores=%d; outcomesPerSite=%s)",
  totalJobs, cores, paste(outcomesPerSite, collapse = ",")
))

psList <- vector("list", totalJobs)
ctList <- vector("list", totalJobs)
ranCount <- 0L
ranSeconds <- 0

for (idx in seq_len(totalJobs)) {
  task <- jobs$task[[idx]]
  holdout <- jobs$holdout[[idx]]
  foldDir <- file.path(foldsRoot, paste0(task, "_", holdout))
  psFile <- file.path(foldDir, "export", "pseudoSites.csv")
  ctFile <- file.path(foldDir, "export", "pseudoSiteCounts.csv")

  if (file.exists(psFile) && file.exists(ctFile)) {
    logLine(sprintf("[%02d/%02d] SKIP %s / %s (already completed)", idx, totalJobs, task, holdout))
    psList[[idx]] <- utils::read.csv(psFile, stringsAsFactors = FALSE)
    ctList[[idx]] <- utils::read.csv(ctFile, stringsAsFactors = FALSE)
    next
  }

  logLine(sprintf("[%02d/%02d] RUN  %s / %s ...", idx, totalJobs, task, holdout))
  t0 <- Sys.time()
  res <- runPseudoSiteAnalysis(
    dataRoot = dataRoot,
    siteIds = sites,
    mainDirectories = mainDirs,
    outputDirectory = foldDir,
    outcomesPerSite = outcomesPerSite,
    tasks = task,
    featureSet = "ageSexConditions",
    holdouts = holdout,
    cores = cores,
    siteLabelDirectory = siteLabelDirectory
  )
  dtMin <- as.numeric(difftime(Sys.time(), t0, units = "mins"))
  ranCount <- ranCount + 1L
  ranSeconds <- ranSeconds + dtMin * 60
  rem <- totalJobs - idx
  etaH <- (ranSeconds / ranCount) * rem / 3600
  chk <- max(res$pseudoSites$check, na.rm = TRUE)
  logLine(sprintf(
    "[%02d/%02d] DONE %s / %s in %.1f min (check=%.2g; est remaining %.1f h)",
    idx, totalJobs, task, holdout, dtMin, chk, etaH
  ))
  psList[[idx]] <- res$pseudoSites
  ctList[[idx]] <- res$pseudoSiteCounts
}

pseudoSites <- do.call(rbind, psList)
pseudoSiteCounts <- do.call(rbind, ctList)
utils::write.csv(pseudoSites, file.path(exportDir, "pseudoSites.csv"), row.names = FALSE)
utils::write.csv(pseudoSiteCounts, file.path(exportDir, "pseudoSiteCounts.csv"), row.names = FALSE)

bundle <- Sys.glob(file.path(exportDir, "*.csv"))
utils::tar("pseudoSitesConditions.tar.gz", files = bundle, compression = "gzip", tar = "internal")

checks <- pseudoSites$check
logLine(sprintf(
  "FINISHED: Wrote pseudoSitesConditions.tar.gz (%d files) after %.2f h total. Largest check difference %.2g (should be near 0).",
  length(bundle),
  as.numeric(difftime(Sys.time(), started, units = "hours")),
  max(checks, na.rm = TRUE)
))
