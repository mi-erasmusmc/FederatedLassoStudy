# Read-only total CDM person count check across configured databases.
#
# From the production directory holding extras/fetchTaskData.R and
# private/fetch_data_sources.yml, run in R:
#
#   source("FederatedLassoStudy/inst/extras/CountDatabasePersons.R")
#
# Or if FederatedLassoStudy is cloned in a sibling folder, adjust the path.
# Reads @cdm.person and @cdm.cdm_source only; writes nothing to the database.

if (!exists("fetchScript", inherits = FALSE)) fetchScript <- "extras/fetchTaskData.R"
if (!exists("dataSourcesFile", inherits = FALSE)) dataSourcesFile <- "private/fetch_data_sources.yml"

source(fetchScript, local = (helpers <- new.env()))
config <- yaml::read_yaml(dataSourcesFile)

rows <- lapply(names(config$dataSources), function(name) {
  ds <- config$dataSources[[name]]
  tryCatch({
    con <- DatabaseConnector::connect(helpers$makeConnectionDetails(ds, config$connectionProfiles))
    on.exit(DatabaseConnector::disconnect(con), add = TRUE)
    nRes <- DatabaseConnector::renderTranslateQuerySql(
      con,
      "SELECT COUNT(*) AS n_persons FROM @cdm.person;",
      cdm = ds$cdmDatabaseSchema,
      snakeCaseToCamelCase = FALSE
    )
    names(nRes) <- tolower(names(nRes))
    relRes <- DatabaseConnector::renderTranslateQuerySql(
      con,
      "SELECT cdm_release_date, source_release_date FROM @cdm.cdm_source;",
      cdm = ds$cdmDatabaseSchema,
      snakeCaseToCamelCase = FALSE
    )
    names(relRes) <- tolower(names(relRes))
    nVal <- as.numeric(nRes$n_persons[[1]])
    cdmRel <- if (nrow(relRes) >= 1L) as.character(relRes$cdm_release_date[[1]]) else NA_character_
    srcRel <- if (nrow(relRes) >= 1L) as.character(relRes$source_release_date[[1]]) else NA_character_
    cat(sprintf("%-10s  persons = %15s  cdm_release = %-10s  source_release = %s\n",
      name, format(nVal, big.mark = ",", scientific = FALSE), cdmRel, srcRel))
    data.frame(database = name, persons = nVal, cdmReleaseDate = cdmRel, sourceReleaseDate = srcRel,
      stringsAsFactors = FALSE)
  }, error = function(e) {
    cat(sprintf("%-10s  ERROR: %s\n", name, conditionMessage(e)))
    data.frame(database = name, persons = NA_real_, cdmReleaseDate = NA_character_,
      sourceReleaseDate = NA_character_, stringsAsFactors = FALSE)
  })
})

personCounts <- do.call(rbind, rows)
invisible(personCounts)
