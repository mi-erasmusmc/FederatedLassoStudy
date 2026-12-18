#' Study report figures
#'
#' Draws the main manuscript figures from the tables of [writeStudyReport()]:
#' - `discrimination`: each workflow's AUC difference from pooled lasso in
#'   every task and held-out database, with the median, by predictor set.
#'   Flagged fits are drawn hollow;
#' - `localBaselines`: the AUC difference from pooled lasso of coefficient
#'   averaging, probability ensembling and the best, largest and worst
#'   single-database model, per task and held-out database, by predictor set;
#' - `calibration`, with `calibrationCurveDirectory`: smoothed calibration
#'   curves of pooled lasso, DualAvg, ADAP2 and coefficient averaging in every
#'   task and held-out database, with phenotype predictors;
#' - `calibrationMeasures`, for the supplement: (A) each workflow's
#'   calibration-in-the-large and slope in every task and held-out database,
#'   and (B) the curves of pooled lasso, DualAvg and ODAL1 for bleeding after
#'   warfarin, both with phenotype predictors.
#'
#' With `productionChecksDirectory`, the main-analysis rows of its `auc` table
#' add:
#' - `fidelity`: each workflow's AUC difference from pooled lasso against (A)
#'   the correlation of its linear predictor with pooled lasso's, with the
#'   median difference of unflagged fits within bands of that correlation, and
#'   (B) the share of pooled lasso's top 1% of predicted risk it also places
#'   there. The lasso developed in the held-out database is left out;
#' - `validity`: per task and held-out database, pooled lasso's observed AUC
#'   beside its model-based AUC (expected from case mix alone) and the AUC of
#'   the lasso developed in the held-out database;
#' - `cost`: per workflow, the median bytes and exchanges of one evaluation
#'   (DualAvg with and without penalty tuning) beside median top 1% overlap
#'   and AUC difference from pooled lasso, with interquartile ranges;
#' - `aucIntervals_<featureSet>`: every paired AUC difference from pooled
#'   lasso with its DeLong 95% interval, one panel per workflow.
#'
#' Each figure is written as PDF and PNG. Requires ggplot2.
#'
#' @param reportDirectory Output of [writeStudyReport()].
#' @param outputDirectory Directory for the figures; defaults to `reportDirectory`.
#' @param calibrationCurveDirectory Output of [runCalibrationCurveExport()], or
#'   `NULL` to skip the calibration figure.
#' @param productionChecksDirectory Output of [runProductionChecks()] (holding
#'   `export/auc.csv`), or `NULL` to skip the figures that need it.
#' @return The figure paths, invisibly.
#' @export
writeStudyFigures <- function(reportDirectory, outputDirectory = reportDirectory,
                              calibrationCurveDirectory = NULL, productionChecksDirectory = NULL) {
  if (!requireNamespace("ggplot2", quietly = TRUE)) {
    stop("writeStudyFigures() needs the ggplot2 package", call. = FALSE)
  }
  evaluations <- utils::read.csv(file.path(reportDirectory, "evaluations.csv"), stringsAsFactors = FALSE)
  local <- utils::read.csv(file.path(reportDirectory, "localBaselines.csv"), stringsAsFactors = FALSE)
  dir.create(outputDirectory, recursive = TRUE, showWarnings = FALSE)
  figures <- list(
    discrimination = list(plot = discriminationFigure(evaluations), width = 7.5, height = 5.8),
    localBaselines = list(plot = singleDatabaseFigure(evaluations), width = 7.5, height = 4.2)
  )
  if (!is.null(calibrationCurveDirectory)) {
    curves <- utils::read.csv(file.path(calibrationCurveDirectory, "export", "calibrationCurves.csv"),
      stringsAsFactors = FALSE)
    figures$calibration <- list(plot = calibrationGridFigure(curves), width = 7.5, height = 6.4)
    # Calibration-in-the-large and slope, with the warfarin curves, for the supplement.
    figures$calibrationMeasures <- list(plot = calibrationSummaryFigure(evaluations, curves), width = 7.5, height = 10)
  }
  if (!is.null(productionChecksDirectory)) {
    auc <- mainAnalysisChecks(utils::read.csv(file.path(productionChecksDirectory, "export", "auc.csv"),
      stringsAsFactors = FALSE), evaluations)
    communication <- utils::read.csv(file.path(reportDirectory, "communication.csv"), stringsAsFactors = FALSE)
    figures$fidelity <- list(plot = fidelityFigure(auc), width = 7.5, height = 4)
    figures$validity <- list(plot = validityFigure(auc), width = 7.5, height = 6.5)
    figures$cost <- list(plot = costFigure(communication, auc), width = 7.5, height = 3.8)
    for (featureSet in intersect(names(figureLabels$featureSet), auc$featureSet)) {
      figures[[paste0("aucIntervals_", featureSet)]] <- list(plot = aucIntervalFigure(auc, featureSet),
        width = 7.5, height = 8.5)
    }
  }
  paths <- character()
  for (name in names(figures)) {
    for (extension in c("pdf", "png")) {
      path <- file.path(outputDirectory, paste0(name, ".", extension))
      ggplot2::ggsave(path, figures[[name]]$plot, width = figures[[name]]$width,
        height = figures[[name]]$height, dpi = 300, bg = "white")
      paths <- c(paths, path)
    }
  }
  invisible(paths)
}

# Validated categorical slots 1-3 (all pairs, light surface); shapes carry
# the same identity for print and colour-vision deficiency.
figureTaskColors <- c("#2a78d6", "#eb6834", "#1baf7a")
figureTaskShapes <- c(16, 17, 15)
figureTaskShapesHollow <- c(1, 2, 0)
figureInk <- c(primary = "#0b0b0b", secondary = "#52514e", muted = "#8a8984", grid = "#e6e5e1")

figureLabels <- list(
  task = c(DvtTetraplegia = "DVT, tetraplegia", BleedTetraPlegia = "Bleeding, tetraplegia",
    BleedWarfarin = "Bleeding, warfarin"),
  featureSet = c(ageSexPhenotypes = "Phenotype predictors", ageSexConditions = "Condition predictors"),
  method = c(DualAvg = "DualAvg", ODAL2 = "ODAL2", ADAP2 = "ADAP2", ODAL1 = "ODAL1", ADAP1 = "ADAP1",
    LocalAvgLasso = "Coefficient average", LocalEnsembleLasso = "Probability ensemble",
    BiggestSiteLasso = "Largest database"),
  database = c(OPTUMEHR = "Optum\u00ae EHR"),
  target = "Target-database lasso"
)

# Held-out databases as a factor of display names, ordered by database code
# (reversed for rows read from the top).
databaseFactor <- function(database, reverse = FALSE) {
  label <- function(x) {
    out <- figureLabels$database[x]
    ifelse(is.na(out), x, out)
  }
  codes <- sort(unique(database), decreasing = reverse)
  factor(unname(label(database)), levels = unname(label(codes)))
}

# The main-analysis rows of the production checks, with the report's flags.
mainAnalysisChecks <- function(auc, evaluations) {
  auc <- auc[startsWith(auc$resultsDirectory, paste0(auc$task, "_")), , drop = FALSE]
  key <- function(x) paste(x$task, x$featureSet, x$heldOutDatabase, x$method)
  auc$flagged <- key(auc) %in% key(evaluations[evaluations$flagged, , drop = FALSE])
  auc
}

signedNumber <- function(x, digits = 3) {
  ifelse(x > 0, sprintf("+%.*f", digits, x), sprintf("%.*f", digits, x))
}

# Places plots side by side with their panels aligned on the heights of the first.
alignedPlots <- function(plots) {
  grobs <- lapply(plots, ggplot2::ggplotGrob)
  do.call(cbind, c(grobs, size = "first"))
}

# A figure assembled from several plots. ggplot2 measures text when a plot is
# converted to a grob, so the conversion waits until the figure is drawn, on
# the device that draws it; otherwise labels measured with one device's fonts
# are clipped on another's.
deferredFigure <- function(build) {
  grid::gTree(build = build, cl = "deferredFigure")
}

#' @exportS3Method grid::makeContent
makeContent.deferredFigure <- function(x) {
  grid::setChildren(x, grid::gList(x$build()))
}

figureTheme <- function() {
  ggplot2::theme_minimal(base_size = 11) +
    ggplot2::theme(
      text = ggplot2::element_text(colour = figureInk[["primary"]]),
      axis.text = ggplot2::element_text(colour = figureInk[["secondary"]]),
      panel.grid.major.y = ggplot2::element_blank(),
      panel.grid.minor = ggplot2::element_blank(),
      panel.grid.major.x = ggplot2::element_line(colour = figureInk[["grid"]], linewidth = 0.3),
      strip.text = ggplot2::element_text(face = "bold", hjust = 0),
      legend.position = "top", legend.justification = "left",
      legend.title = ggplot2::element_blank(),
      panel.spacing = ggplot2::unit(12, "pt"),
      plot.margin = ggplot2::margin(5, 16, 5, 5),
      plot.caption.position = "plot"
    )
}

discriminationFigure <- function(evaluations) {
  .data <- ggplot2::.data
  methods <- names(figureLabels$method)
  federated <- c("DualAvg", "ODAL2", "ADAP2", "ODAL1", "ADAP1")
  groups <- c("Federated", "Local-model baselines")
  rows <- evaluations[evaluations$method %in% methods & is.finite(evaluations$aucDifference), , drop = FALSE]
  rows$group <- factor(ifelse(rows$method %in% federated, groups[[1]], groups[[2]]), levels = groups)
  rows$method <- factor(figureLabels$method[rows$method], levels = rev(figureLabels$method))
  # Each task keeps its colour and shape when others are absent.
  rows$task <- droplevels(factor(figureLabels$task[rows$task], levels = figureLabels$task))
  taskSlot <- match(levels(rows$task), figureLabels$task)
  rows$featureSet <- factor(figureLabels$featureSet[rows$featureSet], levels = figureLabels$featureSet)
  rows$shape <- interaction(rows$task, rows$flagged)
  # Medians, so that a single held-out database does not move the summary.
  medians <- stats::aggregate(aucDifference ~ method + featureSet + group, rows, stats::median)
  # Methods fitted for one predictor set only are labelled in the other panel.
  fitted <- unique(rows[c("method", "featureSet", "group")])
  missing <- merge(unique(rows[c("method", "group")]), data.frame(featureSet = levels(rows$featureSet)))
  missing <- missing[!paste(missing$method, missing$featureSet) %in% paste(fitted$method, fitted$featureSet), ]
  missing$featureSet <- factor(missing$featureSet, levels = levels(rows$featureSet))
  shapes <- stats::setNames(c(figureTaskShapes[taskSlot], figureTaskShapesHollow[taskSlot]),
    c(paste(levels(rows$task), "FALSE", sep = "."), paste(levels(rows$task), "TRUE", sep = ".")))
  signed <- function(x) ifelse(x > 0, sprintf("+%.3f", x), sprintf("%.3f", x))
  ggplot2::ggplot(rows, ggplot2::aes(x = .data$aucDifference, y = .data$method)) +
    ggplot2::geom_vline(xintercept = 0, colour = figureInk[["muted"]], linewidth = 0.4) +
    ggplot2::geom_point(ggplot2::aes(colour = .data$task, shape = .data$shape), size = 1.8,
      position = ggplot2::position_jitter(height = 0.18, width = 0, seed = 1), stroke = 0.6) +
    ggplot2::geom_point(data = medians, shape = 124, size = 5, colour = figureInk[["primary"]]) +
    ggplot2::geom_text(data = missing, ggplot2::aes(x = 0, label = "Not fitted"), size = 3.2,
      colour = figureInk[["secondary"]], fontface = "italic") +
    ggplot2::facet_grid(group ~ featureSet, scales = "free_y", space = "free_y", switch = "y") +
    ggplot2::scale_colour_manual(values = stats::setNames(figureTaskColors[taskSlot], levels(rows$task))) +
    ggplot2::scale_shape_manual(values = shapes, guide = "none") +
    ggplot2::scale_x_continuous(labels = signed) +
    ggplot2::guides(colour = ggplot2::guide_legend(override.aes = list(shape = figureTaskShapes[taskSlot], size = 2.2))) +
    ggplot2::labs(x = "AUC difference from pooled lasso in the held-out database", y = NULL) +
    figureTheme() +
    ggplot2::theme(strip.placement = "outside", strip.text.y.left = ggplot2::element_text(angle = 90))
}

#' Calibration curve figures
#'
#' Draws the curves of [runCalibrationCurveExport()], one figure per task and
#' predictor set: a row per held-out database and a column per workflow, each
#' curve with its pointwise 95% interval over pooled lasso and the diagonal of
#' ideal calibration. Both axes are logarithmic and shared within a figure;
#' a panel notes the curve points beyond the axes. Single-database models are
#' left out. Each figure is written as PDF and PNG. Requires ggplot2.
#'
#' @param calibrationCurveDirectory Output of [runCalibrationCurveExport()].
#' @param outputDirectory Directory for the figures.
#' @return The figure paths, invisibly.
#' @export
writeCalibrationFigures <- function(calibrationCurveDirectory, outputDirectory) {
  if (!requireNamespace("ggplot2", quietly = TRUE)) {
    stop("writeCalibrationFigures() needs the ggplot2 package", call. = FALSE)
  }
  curves <- utils::read.csv(file.path(calibrationCurveDirectory, "export", "calibrationCurves.csv"),
    stringsAsFactors = FALSE)
  curves <- curves[curves$method %in% c("PooledLasso", names(figureLabels$method)), , drop = FALSE]
  dir.create(outputDirectory, recursive = TRUE, showWarnings = FALSE)
  paths <- character()
  groups <- unique(curves[c("task", "featureSet")])
  for (i in seq_len(nrow(groups))) {
    rows <- curves[curves$task == groups$task[[i]] & curves$featureSet == groups$featureSet[[i]], , drop = FALSE]
    plot <- calibrationFigure(rows)
    for (extension in c("pdf", "png")) {
      path <- file.path(outputDirectory,
        paste0("calibration_", groups$task[[i]], "_", groups$featureSet[[i]], ".", extension))
      ggplot2::ggsave(path, plot, width = 10, height = 6.5, dpi = 300, bg = "white")
      paths <- c(paths, path)
    }
  }
  invisible(paths)
}

# Main calibration figure, phenotype predictors: the per-evaluation measures
# show that held-out databases differ more than workflows, and the warfarin
# curves show DualAvg against ODAL1 beside pooled lasso.
# Calibration curves from FederatedLearning c273791 on are evaluated at the 1st-99th percentiles of
# the linear predictor plus 100 evenly spaced values out to the 10th most extreme entry at each end.
# Splits each curve (one per combination of `keys`) into its core, between the 1st and 99th
# percentiles, and its two tails beyond them; the boundary points belong to both, so the parts join.
# Curves without the evenly spaced grid (older exports) are all core.
curveParts <- function(curve, keys) {
  if (!nrow(curve)) return(cbind(curve, part = character(0)))
  parts <- lapply(split(curve, curve[keys], drop = TRUE), function(d) {
    lp <- stats::qlogis(d$predicted)
    whole <- cbind(d, part = "core", stringsAsFactors = FALSE)
    if (nrow(d) <= 60L || any(!is.finite(lp))) return(whole)
    grid <- seq(min(lp), max(lp), length.out = 100L)
    onGrid <- vapply(lp, function(v) any(abs(v - grid) <= 1e-7 * max(1, abs(v))), logical(1))
    if (sum(!onGrid) < 2L) return(whole)
    ends <- range(lp[!onGrid])
    rbind(cbind(d[lp >= ends[[1]] & lp <= ends[[2]], , drop = FALSE], part = "core", stringsAsFactors = FALSE),
      cbind(d[lp <= ends[[1]], , drop = FALSE], part = "low", stringsAsFactors = FALSE),
      cbind(d[lp >= ends[[2]], , drop = FALSE], part = "high", stringsAsFactors = FALSE))
  })
  out <- do.call(rbind, parts)
  rownames(out) <- NULL
  out
}

calibrationSummaryFigure <- function(evaluations, curves, featureSet = "ageSexPhenotypes",
                                     curveTask = "BleedWarfarin", curveScale = c("observed", "ratio")) {
  curveScale <- match.arg(curveScale)
  .data <- ggplot2::.data
  highlighted <- c(PooledLasso = "Pooled lasso", DualAvg = "DualAvg", ODAL1 = "ODAL1")
  background <- c(federated = "Other federated pipelines", local = "Local-model baselines")
  groups <- c(highlighted, background)
  colours <- stats::setNames(c(figureInk[["primary"]], figureTaskColors[1:2], rep(figureInk[["muted"]], 2)), groups)
  localMethods <- c("LocalAvgLasso", "LocalEnsembleLasso", "BiggestSiteLasso")
  groupOf <- function(method) {
    factor(ifelse(method %in% names(highlighted), highlighted[method],
      ifelse(method %in% localMethods, background[["local"]], background[["federated"]])), levels = groups)
  }
  methods <- c("PooledLasso", names(figureLabels$method))
  rows <- evaluations[evaluations$featureSet == featureSet & evaluations$method %in% methods, , drop = FALSE]
  rows$group <- groupOf(rows$method)
  rows$task <- factor(figureLabels$task[rows$task], levels = figureLabels$task)
  rows$database <- databaseFactor(rows$heldOutDatabase, reverse = TRUE)
  measures <- c("Calibration-in-the-large", "Calibration slope")
  long <- rbind(
    data.frame(rows[c("task", "database", "group", "flagged")], measure = measures[[1]],
      value = rows$calibrationInTheLarge, ideal = 0),
    data.frame(rows[c("task", "database", "group", "flagged")], measure = measures[[2]],
      value = rows$calibrationSlope, ideal = 1))
  long <- long[is.finite(long$value), , drop = FALSE]
  long$measure <- factor(long$measure, levels = measures)
  long$shape <- paste(long$group, long$flagged)
  # Values beyond the axis are drawn at its edge as an arrowhead and named in the caption.
  axisLimits <- list(`Calibration-in-the-large` = c(-1.5, 1.5), `Calibration slope` = c(0.25, 2))
  low <- mapply(function(m, v) v < axisLimits[[m]][[1]], as.character(long$measure), long$value)
  high <- mapply(function(m, v) v > axisLimits[[m]][[2]], as.character(long$measure), long$value)
  beyond <- long[low | high, , drop = FALSE]
  # One entry per fit, naming each of its measures beyond the axis.
  beyondFits <- unique(beyond[c("group", "task", "database")])
  beyondNote <- if (nrow(beyond)) paste0("\nArrowheads: beyond the axis (",
    paste(vapply(seq_len(nrow(beyondFits)), function(i) {
      f <- beyond[beyond$group == beyondFits$group[[i]] & beyond$task == beyondFits$task[[i]] &
        beyond$database == beyondFits$database[[i]], , drop = FALSE]
      sprintf("%s, %s, %s: %s", f$group[[1]], tolower(as.character(f$task[[1]])), f$database[[1]],
        paste(sprintf("%s %.2f", sub("calibration slope", "slope", tolower(as.character(f$measure))), f$value),
          collapse = ", "))
    }, character(1)), collapse = "; "), ").") else ""
  long$value[low] <- vapply(as.character(long$measure[low]), function(m) axisLimits[[m]][[1]], numeric(1))
  long$value[high] <- vapply(as.character(long$measure[high]), function(m) axisLimits[[m]][[2]], numeric(1))
  long$shape[low] <- "beyond low"
  long$shape[high] <- "beyond high"
  long$beyond <- low | high
  # Highlighted workflows sit above and below the row, the others on it.
  long$y <- as.numeric(long$database) + c(0, 0.22, -0.22, 0, 0)[as.integer(long$group)]
  long <- long[order(!long$group %in% background), ]
  # Filled markers, hollow when flagged; the local-model baselines are never flagged.
  shapeValues <- c(stats::setNames(c(3, 3, 16, 1, 17, 2, 15, 0, 4, 4), paste(rep(groups, each = 2), c(FALSE, TRUE))),
    `beyond low` = 60, `beyond high` = 62)
  ideal <- unique(long[c("measure", "ideal")])
  levels <- levels(long$database)
  measuresPlot <- ggplot2::ggplot(long, ggplot2::aes(x = .data$value, y = .data$y)) +
    ggplot2::geom_vline(data = ideal, ggplot2::aes(xintercept = .data$ideal), colour = figureInk[["muted"]],
      linewidth = 0.4) +
    ggplot2::geom_point(data = long[!long$beyond, , drop = FALSE],
      ggplot2::aes(colour = .data$group, shape = .data$shape), size = 1.7, stroke = 0.6) +
    ggplot2::geom_point(data = long[long$beyond, , drop = FALSE],
      ggplot2::aes(colour = .data$group, shape = .data$shape), size = 4.5, show.legend = FALSE) +
    ggplot2::facet_grid(task ~ measure, scales = "free_x", switch = "y") +
    ggplot2::scale_y_continuous(breaks = seq_along(levels), labels = levels) +
    ggplot2::scale_colour_manual(values = colours, drop = FALSE) +
    ggplot2::scale_shape_manual(values = shapeValues, guide = "none") +
    ggplot2::guides(colour = ggplot2::guide_legend(nrow = 2,
      override.aes = list(shape = c(3, 16, 17, 15, 4), size = 2.2))) +
    ggplot2::labs(x = NULL, y = NULL, tag = "A") +
    figureTheme() +
    ggplot2::theme(strip.placement = "outside", strip.text.y.left = ggplot2::element_text(angle = 90))

  curve <- curves[curves$featureSet == featureSet & curves$task == curveTask &
    curves$method %in% names(highlighted), , drop = FALSE]
  curve$group <- groupOf(curve$method)
  curve$database <- databaseFactor(curve$heldOutDatabase)
  # Only the 1st to 99th percentile is drawn: beyond it the smoothed curves rest on few entries and
  # their intervals understate the uncertainty (the per-task figures show the tails dotted).
  curve <- curveParts(curve, c("database", "group"))
  curve <- curve[curve$part == "core", , drop = FALSE]
  # The axes cover every curve point below 50% risk; points above are noted.
  shown <- curve$predicted <= 0.5 & curve$observed <= 0.5
  limits <- c(min(curve$predicted, curve$observed) / 1.15,
    max(curve$predicted[shown], curve$observed[shown]) * 1.15)
  outside <- !shown
  offScale <- stats::aggregate(list(points = outside), curve[c("database", "group")], sum)
  offScale <- offScale[offScale$points > 0, , drop = FALSE]
  offScale$label <- sprintf("%s: %d curve %s\nat %s\npredicted risk", offScale$group, offScale$points,
    ifelse(offScale$points == 1, "point", "points"),
    vapply(seq_len(nrow(offScale)), function(i) {
      at <- curve$predicted[outside & curve$database == offScale$database[[i]] & curve$group == offScale$group[[i]]]
      at <- unique(formatC(100 * range(at), format = "f", digits = 1))
      paste0(paste(at, collapse = "-"), "%")
    }, character(1)))
  breaks <- c(0.001, 0.002, 0.005, 0.01, 0.02, 0.05, 0.1, 0.2, 0.5)
  percent <- function(x) paste0(formatC(100 * x, format = "fg", digits = 2), "%")
  if (curveScale == "ratio") {
    curvePlot <- calibrationRatioPlot(curve[shown, , drop = FALSE], offScale, colours, highlighted, breaks, percent,
      curveTask)
    return(deferredFigure(function() grid::grobTree(
      grid::grobTree(ggplot2::ggplotGrob(measuresPlot), vp = grid::viewport(y = 1, height = 0.68, just = "top")),
      grid::grobTree(ggplot2::ggplotGrob(curvePlot), vp = grid::viewport(y = 0, height = 0.32, just = "bottom")))))
  }
  curvePlot <- ggplot2::ggplot(curve, ggplot2::aes(x = .data$predicted, y = .data$observed, colour = .data$group)) +
    ggplot2::geom_abline(colour = figureInk[["muted"]], linewidth = 0.3, linetype = "22") +
    # Pointwise 95% intervals, where the curve export holds them.
    (if (all(c("lower", "upper") %in% names(curve))) {
      ggplot2::geom_ribbon(ggplot2::aes(ymin = .data$lower, ymax = .data$upper, fill = .data$group), colour = NA,
        alpha = 0.15, show.legend = FALSE)
    }) +
    ggplot2::geom_line(linewidth = 0.55) +
    ggplot2::geom_text(data = offScale, ggplot2::aes(label = .data$label), x = -Inf, y = Inf, hjust = -0.04,
      vjust = 1.4, size = 2.6, colour = figureInk[["secondary"]], inherit.aes = FALSE) +
    ggplot2::facet_grid(. ~ database) +
    ggplot2::scale_colour_manual(values = colours, breaks = unname(highlighted), name = NULL) +
    ggplot2::scale_fill_manual(values = colours, guide = "none") +
    ggplot2::scale_x_log10(breaks = breaks, labels = percent) +
    ggplot2::scale_y_log10(breaks = breaks, labels = percent) +
    ggplot2::coord_cartesian(xlim = limits, ylim = limits, expand = FALSE) +
    ggplot2::labs(x = "Predicted risk", y = "Observed risk (smoothed)", tag = "B",
      title = paste0(figureLabels$task[[curveTask]], ": calibration curves by held-out database")) +
    figureTheme() +
    ggplot2::theme(panel.border = ggplot2::element_rect(fill = NA, colour = figureInk[["grid"]]),
      panel.grid.major.y = ggplot2::element_line(colour = figureInk[["grid"]], linewidth = 0.3),
      panel.spacing = ggplot2::unit(6, "pt"), plot.title = ggplot2::element_text(size = 11),
      strip.text = ggplot2::element_text(face = "bold", hjust = 0.5),
      axis.text.x = ggplot2::element_text(angle = 90, vjust = 0.5, hjust = 1))
  deferredFigure(function() grid::grobTree(
    grid::grobTree(ggplot2::ggplotGrob(measuresPlot), vp = grid::viewport(y = 1, height = 0.68, just = "top")),
    grid::grobTree(ggplot2::ggplotGrob(curvePlot), vp = grid::viewport(y = 0, height = 0.32, just = "bottom"))))
}

# Figure 4B on a relative scale: the smoothed observed risk divided by the predicted risk, so that
# ideal calibration is a flat line at 1 and differences between workflows are not compressed
# against the diagonal of a log-log plot.
calibrationRatioPlot <- function(curve, offScale, colours, highlighted, breaks, percent, curveTask) {
  .data <- ggplot2::.data
  curve$ratio <- curve$observed / curve$predicted
  hasBand <- all(c("lower", "upper") %in% names(curve))
  if (hasBand) {
    curve$ratioLower <- curve$lower / curve$predicted
    curve$ratioUpper <- curve$upper / curve$predicted
  }
  ratioBreaks <- c(0.25, 0.5, 1, 2, 4)
  # Points beyond 50% predicted risk are named in the caption rather than over the curves.
  offNote <- if (nrow(offScale)) paste0("\nNot shown: ", paste(sub("\n", " ", gsub("\n", " ", offScale$label)),
    "in", offScale$database, collapse = "; "), ".") else ""
  ylim <- range(curve$ratio, na.rm = TRUE)
  ylim <- c(max(1 / 8, min(ylim[[1]], 1) / 1.15), min(8, max(ylim[[2]], 1) * 1.15))
  xlim <- range(curve$predicted) * c(1 / 1.15, 1.15)
  ggplot2::ggplot(curve, ggplot2::aes(x = .data$predicted, y = .data$ratio, colour = .data$group)) +
    ggplot2::geom_hline(yintercept = 1, colour = figureInk[["muted"]], linewidth = 0.3, linetype = "22") +
    (if (hasBand) {
      ggplot2::geom_ribbon(ggplot2::aes(ymin = .data$ratioLower, ymax = .data$ratioUpper, fill = .data$group),
        colour = NA, alpha = 0.15, show.legend = FALSE)
    }) +
    ggplot2::geom_line(linewidth = 0.55) +
    ggplot2::facet_grid(. ~ database) +
    ggplot2::scale_colour_manual(values = colours, breaks = unname(highlighted), name = NULL) +
    ggplot2::scale_fill_manual(values = colours, guide = "none") +
    ggplot2::scale_x_log10(breaks = breaks, labels = percent) +
    ggplot2::scale_y_log10(breaks = ratioBreaks, labels = function(x) formatC(x, format = "fg", digits = 2)) +
    ggplot2::coord_cartesian(xlim = xlim, ylim = ylim, expand = FALSE) +
    ggplot2::labs(x = "Predicted risk", y = "Observed / predicted risk", tag = "B",
      title = paste0(figureLabels$task[[curveTask]], ": calibration curves by held-out database"),
      caption = paste("Smoothed observed risk divided by predicted risk, 1st to 99th percentile of predicted risk.",
        "\nAbove 1: risk underestimated; below 1: overestimated. Dashed: ideal. Shaded: pointwise 95% interval.",
        "\nLogarithmic axes.", offNote)) +
    figureTheme() +
    ggplot2::theme(panel.border = ggplot2::element_rect(fill = NA, colour = figureInk[["grid"]]),
      panel.grid.major.y = ggplot2::element_line(colour = figureInk[["grid"]], linewidth = 0.3),
      panel.spacing = ggplot2::unit(6, "pt"), plot.title = ggplot2::element_text(size = 11),
      strip.text = ggplot2::element_text(face = "bold", hjust = 0.5),
      axis.text.x = ggplot2::element_text(angle = 90, vjust = 0.5, hjust = 1),
      plot.caption = ggplot2::element_text(colour = figureInk[["secondary"]], hjust = 0))
}

# Figure 4: smoothed calibration curves of selected workflows in every task (rows) and held-out
# database (columns), over the 1st to 99th percentile of predicted risk, with pooled lasso's
# pointwise 95% interval.
calibrationGridFigure <- function(curves, featureSet = "ageSexPhenotypes",
                                  methods = c(PooledLasso = "Pooled lasso", DualAvg = "DualAvg", ADAP2 = "ADAP2",
                                    LocalAvgLasso = "Coefficient average")) {
  .data <- ggplot2::.data
  curve <- curves[curves$featureSet == featureSet & curves$method %in% names(methods), , drop = FALSE]
  curve$workflow <- factor(methods[curve$method], levels = methods)
  curve$database <- databaseFactor(curve$heldOutDatabase)
  curve <- curveParts(curve, c("task", "database", "workflow"))
  curve <- curve[curve$part == "core", , drop = FALSE]
  curve$task <- factor(figureLabels$task[curve$task], levels = figureLabels$task)
  # The axes cover the curves below 50% risk; a curve point above it is counted in the caption.
  shown <- curve$predicted <= 0.5 & curve$observed <= 0.5
  hidden <- sum(!shown)
  curve <- curve[shown, , drop = FALSE]
  colours <- stats::setNames(c(figureInk[["primary"]], figureTaskColors[seq_len(length(methods) - 1L)]), methods)
  percent <- function(x) paste0(formatC(100 * x, format = "fg", digits = 2), "%")
  tasks <- levels(droplevels(curve$task))
  caption <- paste0("Curves cover the 1st to 99th percentile of predicted risk in the held-out database. ",
    "\nShaded: pooled lasso's pointwise 95% interval. Dashed: ideal calibration; below it, risk is overestimated.",
    "\nLogarithmic axes; each row has its own range.",
    if (hidden) sprintf(" %d curve points above 50%% risk not shown.", hidden) else "")
  # One plot per task, each with axes fitted to that task's curves, stacked with their panels aligned.
  rowPlot <- function(task, first, last) {
    rows <- curve[curve$task == task, , drop = FALSE]
    limits <- c(min(rows$predicted, rows$observed) / 1.15, max(rows$predicted, rows$observed) * 1.15)
    breaks <- c(0.001, 0.002, 0.005, 0.01, 0.02, 0.05, 0.1, 0.2, 0.5)
    # Keep labels off the panel edges, where they would run into the next panel's.
    span <- diff(log(limits))
    breaks <- breaks[log(breaks) > log(limits[[1]]) + 0.08 * span & log(breaks) < log(limits[[2]]) - 0.08 * span]
    if (length(breaks) > 4L) breaks <- breaks[seq(1L, length(breaks), by = 2L)]
    reference <- rows[rows$workflow == methods[[1]], , drop = FALSE]
    ggplot2::ggplot(rows, ggplot2::aes(x = .data$predicted, y = .data$observed, colour = .data$workflow)) +
      ggplot2::geom_abline(colour = figureInk[["muted"]], linewidth = 0.3, linetype = "22") +
      (if (all(c("lower", "upper") %in% names(reference))) {
        ggplot2::geom_ribbon(data = reference, ggplot2::aes(ymin = .data$lower, ymax = .data$upper),
          fill = figureInk[["muted"]], colour = NA, alpha = 0.25, show.legend = FALSE)
      }) +
      ggplot2::geom_line(ggplot2::aes(linewidth = .data$workflow)) +
      ggplot2::facet_grid(task ~ database, switch = "y") +
      ggplot2::scale_colour_manual(values = colours, name = NULL, drop = FALSE) +
      ggplot2::scale_linewidth_manual(values = stats::setNames(c(0.8, rep(0.5, length(methods) - 1L)), methods),
        guide = "none") +
      ggplot2::scale_x_log10(breaks = breaks, labels = percent) +
      ggplot2::scale_y_log10(breaks = breaks, labels = percent) +
      ggplot2::coord_cartesian(xlim = limits, ylim = limits, expand = FALSE) +
      ggplot2::labs(x = if (last) "Predicted risk" else NULL, y = NULL) +
      figureTheme() +
      ggplot2::theme(legend.position = if (first) "top" else "none",
        legend.margin = ggplot2::margin(0, 0, 0, 0), legend.box.spacing = ggplot2::unit(2, "pt"),
        strip.placement = "outside", strip.text.y.left = ggplot2::element_text(angle = 90, face = "bold"),
        strip.text.x = if (first) ggplot2::element_text(face = "bold") else ggplot2::element_blank(),
        panel.border = ggplot2::element_rect(fill = NA, colour = figureInk[["grid"]]),
        panel.grid.major.y = ggplot2::element_line(colour = figureInk[["grid"]], linewidth = 0.3),
        panel.spacing = ggplot2::unit(8, "pt"),
        axis.text = ggplot2::element_text(size = 8),
        plot.margin = ggplot2::margin(if (first) 4 else 1, 4, if (last) 4 else 1, 18),
        plot.caption = ggplot2::element_text(colour = figureInk[["secondary"]], hjust = 0))
  }
  plots <- lapply(seq_along(tasks), function(i) rowPlot(tasks[[i]], i == 1L, i == length(tasks)))
  deferredFigure(function() {
    stacked <- do.call(rbind, c(lapply(plots, ggplot2::ggplotGrob), list(size = "max")))
    grid::grobTree(stacked, grid::textGrob("Observed risk (smoothed)", x = grid::unit(5, "pt"), rot = 90,
      gp = grid::gpar(fontsize = 11, col = figureInk[["primary"]])))
  })
}

calibrationFigure <- function(rows) {
  .data <- ggplot2::.data
  labels <- c(PooledLasso = "Pooled lasso", figureLabels$method)
  labels <- labels[names(labels) %in% rows$method]
  rows$panel <- factor(labels[rows$method], levels = labels)
  rows$database <- databaseFactor(rows$heldOutDatabase)
  rows$series <- "Workflow"
  # Pooled lasso is drawn in every panel as the reference.
  pooled <- rows[rows$method == "PooledLasso", setdiff(names(rows), "panel"), drop = FALSE]
  pooled <- merge(pooled, data.frame(panel = factor(labels, levels = labels)))
  pooled$series <- "Pooled lasso"
  rows$series[rows$method == "PooledLasso"] <- "Pooled lasso"
  rows$fill <- rows$series
  # Only the 1st to 99th percentile of predicted risk is drawn, as in Figure 4: beyond it a few
  # hundred entries are spread over a wide range of risk and the spline is poorly determined.
  rows <- curveParts(rows, c("panel", "database", "series"))
  rows <- rows[rows$part == "core", , drop = FALSE]
  pooled <- curveParts(pooled, c("panel", "database"))
  pooled <- pooled[pooled$part == "core", , drop = FALSE]
  # Axes cover nearly all curve points; the rest are counted in their panel,
  # by the side of the plotting area they lie beyond.
  range <- stats::quantile(c(rows$predicted, rows$observed), c(0.005, 0.995), names = FALSE)
  limits <- c(range[[1]] / 1.3, min(1, range[[2]] * 1.3))
  sides <- data.frame(above = rows$observed > limits[[2]], below = rows$observed < limits[[1]],
    right = rows$predicted > limits[[2]], left = rows$predicted < limits[[1]])
  offScale <- stats::aggregate(sides, rows[c("panel", "database")], sum)
  offScale <- offScale[rowSums(offScale[names(sides)]) > 0, , drop = FALSE]
  offScale$label <- vapply(seq_len(nrow(offScale)), function(i) {
    counts <- unlist(offScale[i, names(sides)])
    paste0("Beyond the axes:\n", paste(counts[counts > 0], ifelse(counts[counts > 0] == 1, "point", "points"),
      names(counts)[counts > 0], collapse = ", "))
  }, character(1))
  breaks <- c(0.001, 0.002, 0.005, 0.01, 0.02, 0.05, 0.1, 0.2, 0.5)
  percent <- function(x) paste0(formatC(100 * x, format = "fg", digits = 2), "%")
  # Pooled lasso is drawn last and thinner, so it stays visible where a
  # workflow's curve lies on top of it.
  ggplot2::ggplot(rows, ggplot2::aes(x = .data$predicted, y = .data$observed)) +
    ggplot2::geom_abline(colour = figureInk[["muted"]], linewidth = 0.3, linetype = "22") +
    ggplot2::geom_ribbon(ggplot2::aes(ymin = .data$lower, ymax = .data$upper, fill = .data$fill), alpha = 0.18) +
    ggplot2::geom_line(ggplot2::aes(colour = .data$series), linewidth = 0.8) +
    ggplot2::geom_line(data = pooled, ggplot2::aes(colour = .data$series), linewidth = 0.3) +
    ggplot2::geom_text(data = offScale, ggplot2::aes(label = .data$label), x = -Inf, y = Inf,
      hjust = -0.05, vjust = 1.4, size = 2.6, colour = figureInk[["secondary"]], inherit.aes = FALSE) +
    # Long workflow names wrap onto two lines rather than run past their column.
    ggplot2::facet_grid(database ~ panel, switch = "y",
      labeller = ggplot2::labeller(panel = ggplot2::label_wrap_gen(width = 12))) +
    ggplot2::scale_colour_manual(values = c(Workflow = figureTaskColors[[1]], `Pooled lasso` = figureInk[["primary"]]),
      breaks = c("Workflow", "Pooled lasso")) +
    ggplot2::scale_fill_manual(values = c(Workflow = figureTaskColors[[1]], `Pooled lasso` = figureInk[["muted"]]),
      guide = "none") +
    ggplot2::scale_x_log10(breaks = breaks, labels = percent) +
    ggplot2::scale_y_log10(breaks = breaks, labels = percent) +
    ggplot2::coord_cartesian(xlim = limits, ylim = limits, expand = FALSE) +
    ggplot2::labs(x = "Predicted risk", y = "Observed risk (smoothed)",
      title = paste0(figureLabels$task[[rows$task[[1]]]], ", ", tolower(figureLabels$featureSet[[rows$featureSet[[1]]]])),
      caption = paste("Curves cover the 1st to 99th percentile of predicted risk, with pointwise 95% interval.",
        "Dashed: ideal calibration. Logarithmic axes. Curve points beyond the axes are counted in their panel.")) +
    figureTheme() +
    ggplot2::theme(text = ggplot2::element_text(size = 9, colour = figureInk[["primary"]]),
      strip.placement = "outside", strip.text.y.left = ggplot2::element_text(angle = 90),
      strip.text.x = ggplot2::element_text(hjust = 0.5),
      panel.border = ggplot2::element_rect(fill = NA, colour = figureInk[["grid"]]),
      panel.grid.major.y = ggplot2::element_line(colour = figureInk[["grid"]], linewidth = 0.3),
      panel.spacing = ggplot2::unit(4, "pt"),
      axis.text.x = ggplot2::element_text(angle = 90, vjust = 0.5, hjust = 1),
      plot.caption = ggplot2::element_text(colour = figureInk[["secondary"]], hjust = 0))
}

# Figure 2 in the format of Figure 1: each combination and single-database model as its AUC difference
# from pooled lasso, one marker per task and held-out database, with the median as a tick. The best,
# largest and worst of the four single-database models are shown per evaluation.
singleDatabaseFigure <- function(evaluations) {
  .data <- ggplot2::.data
  ev <- evaluations[evaluations$available & is.finite(evaluations$aucDifference), , drop = FALSE]
  key <- paste(ev$task, ev$featureSet, ev$heldOutDatabase)
  sources <- ev[ev$method == "LocalSiteLasso", , drop = FALSE]
  sourceKey <- key[ev$method == "LocalSiteLasso"]
  pick <- function(f) do.call(rbind, lapply(split(sources, sourceKey), function(d) d[f(d$aucDifference), , drop = FALSE]))
  best <- pick(which.max); worst <- pick(which.min)
  rows <- rbind(
    cbind(ev[ev$method == "LocalAvgLasso", c("task", "featureSet", "aucDifference")], model = "Coefficient average"),
    cbind(ev[ev$method == "LocalEnsembleLasso", c("task", "featureSet", "aucDifference")], model = "Probability ensemble"),
    cbind(best[c("task", "featureSet", "aucDifference")], model = "Best single database"),
    cbind(ev[ev$method == "BiggestSiteLasso", c("task", "featureSet", "aucDifference")], model = "Largest database"),
    cbind(worst[c("task", "featureSet", "aucDifference")], model = "Worst single database"))
  models <- c("Coefficient average", "Probability ensemble", "Best single database", "Largest database",
    "Worst single database")
  rows$model <- factor(rows$model, levels = rev(models))
  rows$task <- droplevels(factor(figureLabels$task[rows$task], levels = figureLabels$task))
  taskSlot <- match(levels(rows$task), figureLabels$task)
  rows$featureSet <- factor(figureLabels$featureSet[rows$featureSet], levels = figureLabels$featureSet)
  medians <- stats::aggregate(aucDifference ~ model + featureSet, rows, stats::median)
  signed <- function(x) ifelse(x > 0, sprintf("+%.2f", x), sprintf("%.2f", x))
  ggplot2::ggplot(rows, ggplot2::aes(x = .data$aucDifference, y = .data$model)) +
    ggplot2::geom_vline(xintercept = 0, colour = figureInk[["muted"]], linewidth = 0.4) +
    ggplot2::geom_point(ggplot2::aes(colour = .data$task, shape = .data$task), size = 1.8,
      position = ggplot2::position_jitter(height = 0.18, width = 0, seed = 1)) +
    ggplot2::geom_point(data = medians, shape = 124, size = 5, colour = figureInk[["primary"]]) +
    ggplot2::facet_grid(. ~ featureSet) +
    ggplot2::scale_colour_manual(values = stats::setNames(figureTaskColors[taskSlot], levels(rows$task))) +
    ggplot2::scale_shape_manual(values = stats::setNames(figureTaskShapes[taskSlot], levels(rows$task))) +
    ggplot2::scale_x_continuous(labels = signed) +
    ggplot2::labs(x = "AUC difference from pooled lasso in the held-out database", y = NULL, colour = NULL,
      shape = NULL) +
    figureTheme()
}

localBaselineFigure <- function(local, evaluations) {
  .data <- ggplot2::.data
  local$task <- factor(figureLabels$task[local$task], levels = figureLabels$task)
  local$featureSet <- factor(figureLabels$featureSet[local$featureSet], levels = figureLabels$featureSet)
  local$row <- databaseFactor(local$heldOutDatabase, reverse = TRUE)
  sources <- evaluations[evaluations$method == "LocalSiteLasso" & evaluations$available, , drop = FALSE]
  sources$task <- factor(figureLabels$task[sources$task], levels = figureLabels$task)
  sources$featureSet <- factor(figureLabels$featureSet[sources$featureSet], levels = figureLabels$featureSet)
  sources$row <- factor(databaseFactor(sources$heldOutDatabase), levels = levels(local$row))
  models <- c("Coefficient average", "Probability ensemble", "Pooled lasso", "Largest training database")
  aggregates <- rbind(
    data.frame(local[c("task", "featureSet", "row")], model = models[[1]], auc = local$coefficientAverageAuc),
    data.frame(local[c("task", "featureSet", "row")], model = models[[2]], auc = local$probabilityEnsembleAuc),
    data.frame(local[c("task", "featureSet", "row")], model = models[[3]], auc = local$pooledAuc),
    data.frame(local[c("task", "featureSet", "row")], model = models[[4]], auc = local$largestSiteAuc))
  aggregates <- aggregates[is.finite(aggregates$auc), , drop = FALSE]
  aggregates$model <- factor(aggregates$model, levels = models)
  # Coefficient average above and probability ensemble below the row, so
  # near-equal AUCs stay visible; the largest database's model is ringed on the row.
  aggregates$nudge <- c(0.2, -0.2, 0, 0)[as.integer(aggregates$model)]
  ggplot2::ggplot(local, ggplot2::aes(y = .data$row)) +
    ggplot2::geom_segment(ggplot2::aes(x = .data$minSourceAuc, xend = .data$maxSourceAuc, yend = .data$row),
      colour = figureInk[["grid"]], linewidth = 2.2, lineend = "round") +
    ggplot2::geom_point(data = sources, ggplot2::aes(x = .data$auc), colour = figureInk[["muted"]], size = 1.1) +
    ggplot2::geom_point(data = aggregates, ggplot2::aes(x = .data$auc, y = as.numeric(.data$row) + .data$nudge,
      colour = .data$model, shape = .data$model, size = .data$model), stroke = 0.7) +
    ggplot2::facet_grid(task ~ featureSet, scales = "free_y", space = "free_y", switch = "y") +
    ggplot2::scale_colour_manual(values = stats::setNames(c(figureTaskColors[1:2], figureInk[["primary"]],
      figureInk[["secondary"]]), models)) +
    ggplot2::scale_shape_manual(values = stats::setNames(c(16, 17, 3, 1), models)) +
    ggplot2::scale_size_manual(values = stats::setNames(c(2, 2, 2, 2.8), models)) +
    ggplot2::guides(colour = ggplot2::guide_legend(nrow = 2)) +
    ggplot2::labs(x = "AUC in the held-out database", y = NULL,
      caption = paste("Grey: models fitted in one training database (range and each model).",
        "Ring: the model of the largest training database.")) +
    figureTheme() +
    ggplot2::theme(strip.placement = "outside", strip.text.y.left = ggplot2::element_text(angle = 0, hjust = 0),
      plot.caption = ggplot2::element_text(colour = figureInk[["secondary"]], hjust = 0))
}

# A caption under a combined figure, in the style of the single-plot captions.
withCaption <- function(grob, caption) {
  lines <- length(strsplit(caption, "\n", fixed = TRUE)[[1]])
  space <- grid::unit(lines * 9 + 8, "pt")
  grid::grobTree(
    grid::grobTree(grob, vp = grid::viewport(y = 1, height = grid::unit(1, "npc") - space, just = "top")),
    grid::textGrob(caption, x = grid::unit(5, "pt"), y = grid::unit(4, "pt"), just = c("left", "bottom"),
      gp = grid::gpar(fontsize = 8.8, col = figureInk[["secondary"]], lineheight = 1.1)))
}

# Fidelity against performance: does a workflow that reproduces pooled lasso
# more closely also do better in the held-out database?
fidelityFigure <- function(auc) {
  .data <- ggplot2::.data
  rows <- auc[auc$method %in% names(figureLabels$method) & is.finite(auc$aucDifference) &
    is.finite(auc$linearPredictorPearson), , drop = FALSE]
  # Colour by family; the local-model baselines also by symbol, since they differ in agreement.
  groupLabels <- c("DualAvg, ADAP2, ODAL2", "ODAL1, ADAP1", "Coefficient average", "Probability ensemble",
    "Largest database")
  slot <- c(DualAvg = 1L, ADAP2 = 1L, ODAL2 = 1L, ODAL1 = 2L, ADAP1 = 2L, LocalAvgLasso = 3L,
    LocalEnsembleLasso = 4L, BiggestSiteLasso = 5L)[rows$method]
  rows$family <- factor(groupLabels[slot], levels = groupLabels)
  rows$shape <- paste(slot, rows$flagged)
  shapes <- c(`1 FALSE` = 16, `1 TRUE` = 1, `2 FALSE` = 17, `2 TRUE` = 2, `3 FALSE` = 15, `3 TRUE` = 0,
    `4 FALSE` = 18, `4 TRUE` = 5, `5 FALSE` = 4, `5 TRUE` = 4)
  # Closeness is -log10(1 - correlation), so each step to the right is one more 9.
  rows$closeness <- -log10(pmax(1 - rows$linearPredictorPearson, 1e-6))
  cuts <- c(0.90, 0.95, 0.98, 0.995)
  unflagged <- rows[!rows$flagged, , drop = FALSE]
  band <- cut(unflagged$linearPredictorPearson, c(-Inf, cuts, Inf))
  edges <- -log10(1 - cuts)
  medians <- data.frame(median = as.numeric(tapply(unflagged$aucDifference, band, stats::median)),
    fits = as.numeric(table(band)), from = c(min(unflagged$closeness), edges),
    to = c(edges, max(unflagged$closeness)))
  medians <- medians[medians$fits > 0, , drop = FALSE]
  limits <- range(rows$aucDifference)
  breaks <- 1:5
  points <- list(
    ggplot2::geom_hline(yintercept = 0, colour = figureInk[["muted"]], linewidth = 0.4),
    ggplot2::geom_point(ggplot2::aes(colour = .data$family, shape = .data$shape), size = 1.5, stroke = 0.55,
      alpha = 0.85),
    ggplot2::scale_colour_manual(values = stats::setNames(figureTaskColors[c(1, 2, 3, 3, 3)], levels(rows$family)),
      drop = FALSE),
    ggplot2::scale_shape_manual(values = shapes, guide = "none"),
    ggplot2::scale_y_continuous(labels = signedNumber),
    ggplot2::coord_cartesian(ylim = limits),
    figureTheme(),
    ggplot2::theme(panel.grid.major.y = ggplot2::element_line(colour = figureInk[["grid"]], linewidth = 0.3),
      plot.tag = ggplot2::element_text(face = "bold")))
  closeness <- ggplot2::ggplot(rows, ggplot2::aes(x = .data$closeness, y = .data$aucDifference)) +
    points +
    ggplot2::geom_segment(data = medians, ggplot2::aes(x = .data$from, xend = .data$to, y = .data$median,
      yend = .data$median), colour = figureInk[["primary"]], linewidth = 0.9, inherit.aes = FALSE) +
    ggplot2::scale_x_continuous(breaks = breaks, labels = as.character(1 - 10^-breaks)) +
    ggplot2::guides(colour = ggplot2::guide_legend(nrow = 2, override.aes = list(shape = c(16, 17, 15, 18, 4),
      size = 2.2, alpha = 1))) +
    ggplot2::labs(x = "Correlation with pooled lasso's\nlinear predictor", y = "AUC difference from pooled lasso",
      tag = "A")
  overlap <- ggplot2::ggplot(rows[is.finite(rows$top1Overlap), , drop = FALSE],
    ggplot2::aes(x = .data$top1Overlap, y = .data$aucDifference)) +
    points +
    ggplot2::scale_x_continuous(breaks = c(0.6, 0.8, 1), labels = function(x) paste0(round(100 * x), "%")) +
    ggplot2::labs(x = "Overlap with pooled lasso's top 1%\nof predicted risk", y = NULL,
      tag = "B") +
    ggplot2::theme(axis.text.y = ggplot2::element_blank(), legend.position = "none")
  deferredFigure(function() alignedPlots(list(closeness, overlap)))
}

# Case mix against validity: pooled lasso's model-based AUC (what its risks
# would give if they were correct in the held-out database) beside its
# observed AUC, and the AUC of a lasso developed in that database.
validityFigure <- function(auc) {
  .data <- ggplot2::.data
  models <- c("Pooled lasso, expected from case mix", "Pooled lasso, observed", figureLabels$target)
  keys <- c("task", "featureSet", "heldOutDatabase")
  pooled <- auc[auc$method == "PooledLasso", , drop = FALSE]
  target <- auc[auc$method == "TargetLasso" & is.finite(auc$auc), , drop = FALSE]
  levels <- levels(databaseFactor(pooled$heldOutDatabase, reverse = TRUE))
  labelled <- function(x) {
    x$task <- factor(figureLabels$task[x$task], levels = figureLabels$task)
    x$featureSet <- factor(figureLabels$featureSet[x$featureSet], levels = figureLabels$featureSet)
    x$row <- match(as.character(databaseFactor(x$heldOutDatabase)), levels)
    x
  }
  points <- labelled(rbind(
    data.frame(pooled[keys], model = models[[1]], auc = pooled$modelBasedAuc),
    data.frame(pooled[keys], model = models[[2]], auc = pooled$auc),
    data.frame(target[keys], model = models[[3]], auc = target$auc)))
  points$model <- factor(points$model, levels = models)
  # The target-database lasso sits below the row, so near-equal AUCs stay visible.
  points$y <- points$row + c(0, 0, -0.24)[as.integer(points$model)]
  gaps <- labelled(data.frame(pooled[keys], expected = pooled$modelBasedAuc, observed = pooled$auc))
  ggplot2::ggplot(points, ggplot2::aes(x = .data$auc, y = .data$y)) +
    ggplot2::geom_segment(data = gaps, ggplot2::aes(x = .data$expected, xend = .data$observed, y = .data$row,
      yend = .data$row), colour = figureInk[["muted"]], linewidth = 0.6, inherit.aes = FALSE) +
    ggplot2::geom_point(ggplot2::aes(colour = .data$model, shape = .data$model), size = 2, stroke = 0.7) +
    ggplot2::facet_grid(task ~ featureSet, switch = "y") +
    ggplot2::scale_y_continuous(breaks = seq_along(levels), labels = levels) +
    ggplot2::scale_colour_manual(values = stats::setNames(c(figureTaskColors[[1]], figureInk[["primary"]],
      figureTaskColors[[2]]), models)) +
    ggplot2::scale_shape_manual(values = stats::setNames(c(1, 3, 17), models)) +
    ggplot2::labs(x = "AUC in the held-out database", y = NULL) +
    ggplot2::guides(colour = ggplot2::guide_legend(nrow = 2), shape = ggplot2::guide_legend(nrow = 2)) +
    figureTheme() +
    ggplot2::theme(strip.placement = "outside", strip.text.y.left = ggplot2::element_text(angle = 0, hjust = 0))
}

# Paired AUC differences from pooled lasso with their DeLong 95% intervals,
# one panel per workflow, rows grouped by task.
aucIntervalFigure <- function(auc, featureSet, limits = c(-0.11, 0.085)) {
  .data <- ggplot2::.data
  labels <- c(figureLabels$method, TargetLasso = figureLabels$target)
  rows <- auc[auc$featureSet == featureSet & auc$method %in% names(labels) & is.finite(auc$aucDifference), ,
    drop = FALSE]
  rows$panel <- factor(labels[rows$method], levels = labels[names(labels) %in% rows$method])
  databases <- sort(unique(auc$heldOutDatabase))
  step <- length(databases) + 1
  rows$y <- -((match(rows$task, names(figureLabels$task)) - 1) * step + match(rows$heldOutDatabase, databases))
  breaks <- -(rep((seq_along(figureLabels$task) - 1) * step, each = length(databases)) + seq_along(databases))
  rows$task <- factor(figureLabels$task[rows$task], levels = figureLabels$task)
  rows$shape <- paste(as.integer(rows$task), rows$flagged)
  shapes <- stats::setNames(c(figureTaskShapes, figureTaskShapesHollow),
    paste(seq_along(figureTaskShapes), rep(c(FALSE, TRUE), each = length(figureTaskShapes))))
  off <- rows$aucDifference < limits[[1]] | rows$aucDifference > limits[[2]]
  beyond <- rows[off, , drop = FALSE]
  beyond$direction <- sign(beyond$aucDifference)
  beyond$edge <- ifelse(beyond$direction < 0, limits[[1]], limits[[2]])
  beyond$hjust <- ifelse(beyond$direction < 0, 0, 1)
  shown <- rows[!off, , drop = FALSE]
  ggplot2::ggplot(shown, ggplot2::aes(y = .data$y, colour = .data$task)) +
    ggplot2::geom_vline(xintercept = 0, colour = figureInk[["muted"]], linewidth = 0.4) +
    ggplot2::geom_segment(ggplot2::aes(x = .data$differenceLower, xend = .data$differenceUpper, yend = .data$y),
      linewidth = 0.45) +
    ggplot2::geom_point(ggplot2::aes(x = .data$aucDifference, shape = .data$shape), size = 1.4, stroke = 0.5,
      fill = "white") +
    ggplot2::geom_segment(data = beyond, ggplot2::aes(x = .data$edge - .data$direction * 0.014, xend = .data$edge,
      yend = .data$y), linewidth = 0.45, arrow = grid::arrow(length = grid::unit(3, "pt"), type = "closed"),
      show.legend = FALSE) +
    ggplot2::geom_text(data = beyond, ggplot2::aes(x = .data$edge - .data$direction * 0.017,
      label = signedNumber(.data$aucDifference, 2), hjust = .data$hjust), size = 2.7,
      colour = figureInk[["secondary"]], show.legend = FALSE) +
    ggplot2::facet_wrap(~ panel, ncol = 3) +
    ggplot2::scale_y_continuous(breaks = breaks,
      labels = rep(levels(databaseFactor(databases)), length(figureLabels$task))) +
    ggplot2::scale_x_continuous(labels = function(x) signedNumber(x, 2)) +
    ggplot2::scale_colour_manual(values = stats::setNames(figureTaskColors, figureLabels$task), drop = FALSE) +
    ggplot2::scale_shape_manual(values = shapes, guide = "none") +
    ggplot2::guides(colour = ggplot2::guide_legend(override.aes = list(shape = figureTaskShapes, size = 2.2,
      linetype = 0))) +
    ggplot2::coord_cartesian(xlim = limits) +
    ggplot2::labs(x = "AUC difference from pooled lasso in the held-out database, with 95% CI", y = NULL) +
    figureTheme() +
    ggplot2::theme(panel.border = ggplot2::element_rect(fill = NA, colour = figureInk[["grid"]]),
      axis.text.y = ggplot2::element_text(size = 8))
}

# Communication cost against agreement and performance, one row per workflow.
costFigure <- function(communication, auc) {
  .data <- ggplot2::.data
  methods <- figureLabels$method
  sets <- figureLabels$featureSet
  positioned <- function(x) {
    x$row <- factor(methods[x$method], levels = rev(methods))
    x$featureSet <- factor(sets[x$featureSet], levels = sets)
    x$y <- as.numeric(x$row) + c(0.16, -0.16)[as.integer(x$featureSet)]
    x
  }
  zero <- function(x) ifelse(is.na(x), 0, x)
  cost <- positioned(communication[communication$method %in% names(methods), , drop = FALSE])
  cost$bytes <- cost$medianBytes + zero(cost$medianTuningBytes)
  cost$exchanges <- cost$medianExchanges + zero(cost$medianTuningExchanges)
  tuned <- cost[cost$bytes > cost$medianBytes, , drop = FALSE]
  rows <- auc[auc$method %in% names(methods), , drop = FALSE]
  summarised <- function(column) {
    groups <- split(rows[[column]], list(rows$method, rows$featureSet), drop = TRUE, sep = "|")
    groups <- lapply(groups, function(v) v[is.finite(v)])
    parts <- do.call(rbind, strsplit(names(groups), "|", fixed = TRUE))
    positioned(data.frame(method = parts[, 1], featureSet = parts[, 2],
      median = vapply(groups, stats::median, numeric(1)),
      lower = vapply(groups, stats::quantile, numeric(1), 0.25, names = FALSE),
      upper = vapply(groups, stats::quantile, numeric(1), 0.75, names = FALSE), stringsAsFactors = FALSE))
  }
  colours <- stats::setNames(figureTaskColors[1:2], sets)
  shapes <- stats::setNames(c(16, 17), sets)
  levels <- levels(cost$row)
  panel <- function(data, title, first = FALSE) {
    ggplot2::ggplot(data, ggplot2::aes(y = .data$y, colour = .data$featureSet, shape = .data$featureSet)) +
      ggplot2::scale_y_continuous(breaks = seq_along(levels), labels = levels, limits = c(0.6, length(levels) + 0.4)) +
      ggplot2::scale_colour_manual(values = colours, drop = FALSE) +
      ggplot2::scale_shape_manual(values = shapes, drop = FALSE) +
      ggplot2::labs(x = NULL, y = NULL, title = title) +
      figureTheme() +
      ggplot2::theme(plot.title = ggplot2::element_text(size = 10, face = "bold"),
        panel.grid.major.y = ggplot2::element_line(colour = figureInk[["grid"]], linewidth = 0.3),
        axis.text.y = if (first) ggplot2::element_text(colour = figureInk[["secondary"]]) else ggplot2::element_blank(),
        # A frame around each panel shows that the four have their own axes.
        panel.border = ggplot2::element_rect(fill = NA, colour = figureInk[["muted"]], linewidth = 0.4),
        legend.position = "none", plot.margin = ggplot2::margin(5, 10, 5, 4))
  }
  logLabels <- function(units) function(x) {
    out <- character(length(x))
    for (i in seq_along(x)) {
      if (is.na(x[[i]])) next
      unit <- max(which(units <= x[[i]] * (1 + 1e-9)), 1)
      out[[i]] <- paste0(format(x[[i]] / units[[unit]], big.mark = ",", scientific = FALSE, trim = TRUE),
        names(units)[[unit]])
    }
    out
  }
  bytes <- panel(cost, "Data exchanged", first = TRUE) +
    ggplot2::geom_segment(data = tuned, ggplot2::aes(x = .data$medianBytes, xend = .data$bytes, yend = .data$y),
      linewidth = 0.4, show.legend = FALSE) +
    ggplot2::geom_point(data = tuned, ggplot2::aes(x = .data$medianBytes), shape = 1, size = 1.8, stroke = 0.6,
      show.legend = FALSE) +
    ggplot2::geom_point(ggplot2::aes(x = .data$bytes), size = 1.8) +
    ggplot2::scale_x_log10(breaks = 10^c(3, 6, 9),
      labels = logLabels(c(` B` = 1, ` kB` = 1e3, ` MB` = 1e6, ` GB` = 1e9)))
  exchanges <- panel(cost, "Exchanges") +
    ggplot2::geom_segment(data = tuned, ggplot2::aes(x = .data$medianExchanges, xend = .data$exchanges,
      yend = .data$y), linewidth = 0.4) +
    ggplot2::geom_point(data = tuned, ggplot2::aes(x = .data$medianExchanges), shape = 1, size = 1.8,
      stroke = 0.6) +
    ggplot2::geom_point(ggplot2::aes(x = .data$exchanges), size = 1.8) +
    ggplot2::scale_x_log10(breaks = 10^c(0, 2, 4), labels = c("1", "100", "10,000"))
  interval <- function(data, title) {
    panel(data, title) +
      ggplot2::geom_segment(ggplot2::aes(x = .data$lower, xend = .data$upper, yend = .data$y), linewidth = 0.45) +
      ggplot2::geom_point(ggplot2::aes(x = .data$median), size = 1.8)
  }
  overlap <- interval(summarised("top1Overlap"), "Top 1% overlap") +
    ggplot2::scale_x_continuous(breaks = c(0.6, 0.8, 1), labels = function(x) paste0(round(100 * x), "%"))
  difference <- interval(summarised("aucDifference"), "AUC difference") +
    ggplot2::geom_vline(xintercept = 0, colour = figureInk[["muted"]], linewidth = 0.4) +
    ggplot2::scale_x_continuous(breaks = seq(-0.1, 0.1, by = 0.01), labels = function(x) signedNumber(x, 2))
  deferredFigure(function() {
    legPlot <- bytes + ggplot2::theme(legend.position = "top", legend.justification = "center",
      legend.margin = ggplot2::margin(2, 0, 2, 0), legend.box.margin = ggplot2::margin(0, 0, 4, 0))
    legGrob <- ggplot2::ggplotGrob(legPlot)
    legIdx <- which(legGrob$layout$name %in% c("guide-box-top", "guide-box"))
    leg <- legGrob$grobs[[legIdx[[1]]]]
    panels <- alignedPlots(list(bytes, exchanges, overlap, difference))
    legHeight <- grid::unit(sum(grid::convertHeight(leg$heights, "pt", valueOnly = TRUE)), "pt")
    gt <- gtable::gtable(widths = grid::unit(1, "npc"),
      heights = grid::unit.c(legHeight, grid::unit(1, "null")))
    gt <- gtable::gtable_add_grob(gt, leg, t = 1, l = 1)
    gt <- gtable::gtable_add_grob(gt, panels, t = 2, l = 1)
    gt
  })
}

# Stacks plots vertically with their panel left/right edges aligned.
stackedPlots <- function(plots, heights = NULL) {
  grobs <- lapply(plots, ggplot2::ggplotGrob)
  widths <- do.call(grid::unit.pmax, lapply(grobs, function(g) g$widths))
  for (i in seq_along(grobs)) grobs[[i]]$widths <- widths
  if (is.null(heights)) heights <- rep(1, length(grobs))
  gt <- gtable::gtable(widths = grid::unit(1, "npc"), heights = grid::unit(heights, "null"))
  for (i in seq_along(grobs)) {
    gt <- gtable::gtable_add_grob(gt, grobs[[i]], t = i, l = 1)
  }
  gt
}

#' Small-site dose-response figure
#'
#' Draws a three-panel figure across expected outcomes per training site
#' (10, 30, 50, 100, 250, 500, 1,000, with whole databases offset on the right):
#' (A) held-out AUC difference from pooled lasso, (B) logistic calibration slope
#' on a log scale alongside the dilution-adjusted slope removing intercept-only
#' local weights, and (C) entry weight of intercept-only local models among
#' successful fits.
#'
#' @param pseudoSiteDirectories Character vector of directories holding
#'   `export/pseudoSites.csv` and `export/pseudoSiteCounts.csv` (deduplicated
#'   by task, held-out database, split, and method).
#' @param populationFile Path to `population.csv` (columns `task`, `database`,
#'   `entries`, `outcomes`) used to compute exact training-entry denominators.
#' @param outputDirectory Directory for the rendered PDF and PNG.
#' @param filename Output file stem (default `"smallSites"`).
#' @return Character vector of written paths, invisibly.
#' @export
writeSmallSitesFigure <- function(pseudoSiteDirectories, populationFile, outputDirectory,
                                  filename = "smallSites") {
  if (!requireNamespace("ggplot2", quietly = TRUE) || !requireNamespace("gtable", quietly = TRUE)) {
    stop("writeSmallSitesFigure() needs ggplot2 and gtable", call. = FALSE)
  }
  readExport <- function(name) {
    parts <- lapply(pseudoSiteDirectories, function(d) {
      utils::read.csv(file.path(d, "export", name), stringsAsFactors = FALSE)
    })
    do.call(rbind, parts)
  }
  ps <- readExport("pseudoSites.csv")
  ct <- readExport("pseudoSiteCounts.csv")
  ps <- ps[!duplicated(ps[c("task", "heldOutDatabase", "split", "method")]), , drop = FALSE]
  ct <- ct[!duplicated(ct[c("task", "heldOutDatabase", "split")]), , drop = FALSE]
  pop <- utils::read.csv(populationFile, stringsAsFactors = FALSE)
  plt <- smallSitesFigure(ps, ct, pop)
  dir.create(outputDirectory, recursive = TRUE, showWarnings = FALSE)
  paths <- character()
  for (ext in c("pdf", "png")) {
    path <- file.path(outputDirectory, paste0(filename, ".", ext))
    ggplot2::ggsave(path, plt, width = 7.5, height = 7.2, dpi = 300, bg = "white")
    paths <- c(paths, path)
  }
  invisible(paths)
}

smallSitesFigure <- function(pseudoSites, pseudoSiteCounts, population) {
  .data <- ggplot2::.data
  gridSplits <- c(outcomes10 = 10, outcomes30 = 30, outcomes50 = 50, outcomes100 = 100,
    outcomes250 = 250, outcomes500 = 500, outcomes1000 = 1000, database = 3000)
  avg <- pseudoSites[pseudoSites$method == "LocalAvgLasso" &
    pseudoSites$split %in% names(gridSplits), , drop = FALSE]
  # Compute exact training entry count N_train per (task, heldOutDatabase)
  totByTask <- stats::setNames(
    tapply(population$entries, population$task, sum),
    names(tapply(population$entries, population$task, sum))
  )
  hoKey <- paste(population$task, population$database)
  avgKey <- paste(avg$task, avg$heldOutDatabase)
  hoEntries <- population$entries[match(avgKey, hoKey)]
  avg$trainEntries <- unname(totByTask[avg$task]) - hoEntries

  # Join counts to compute exact renormalised intercept-only entry weight u among successful fits
  ctKey <- paste(pseudoSiteCounts$task, pseudoSiteCounts$heldOutDatabase, pseudoSiteCounts$split)
  avCtKey <- paste(avg$task, avg$heldOutDatabase, avg$split)
  ci <- match(avCtKey, ctKey)
  stopifnot(!anyNA(ci))
  failedShare <- pseudoSiteCounts$failedEntries[ci] / avg$trainEntries
  avg$u <- pmin(pmax(pseudoSiteCounts$interceptOnlyEntryShare[ci] / (1 - failedShare), 0), 1)
  avg$slopeAdj <- (1 - avg$u) * avg$calibrationSlope
  avg$x <- unname(gridSplits[avg$split])
  avg$isGrid <- avg$split != "database"
  avg$taskLabel <- factor(figureLabels$task[avg$task], levels = figureLabels$task)

  # Subtle deterministic log-x offset per task so overlapping individual points remain legible
  taskOffsets <- c(0.955, 1.000, 1.047)
  avg$xDodged <- avg$x * taskOffsets[as.integer(avg$taskLabel)]

  # Task-level medians per split
  aggMed <- function(col) {
    res <- stats::aggregate(avg[[col]], by = list(taskLabel = avg$taskLabel, split = avg$split,
      x = avg$x, isGrid = avg$isGrid), FUN = stats::median, na.rm = TRUE)
    names(res)[names(res) == "x.1"] <- col
    # Handle R aggregate naming when grouping column is named 'x'
    names(res)[ncol(res)] <- col
    res
  }
  medAuc <- aggMed("aucDifference")
  medSlopeObs <- aggMed("calibrationSlope")
  medSlopeAdj <- aggMed("slopeAdj")
  medU <- aggMed("u")

  # Combine observed and dilution-adjusted median slopes for Panel B linetype legend
  seriesLabels <- c(obs = "Observed slope", adj = "Excluding intercept-only dilution")
  medSlopeAll <- rbind(
    data.frame(taskLabel = medSlopeObs$taskLabel, split = medSlopeObs$split, x = medSlopeObs$x,
      isGrid = medSlopeObs$isGrid, slope = medSlopeObs$calibrationSlope,
      series = factor(seriesLabels[["obs"]], levels = seriesLabels), stringsAsFactors = FALSE),
    data.frame(taskLabel = medSlopeAdj$taskLabel, split = medSlopeAdj$split, x = medSlopeAdj$x,
      isGrid = medSlopeAdj$isGrid, slope = medSlopeAdj$slopeAdj,
      series = factor(seriesLabels[["adj"]], levels = seriesLabels), stringsAsFactors = FALSE)
  )

  taskCols <- stats::setNames(figureTaskColors, figureLabels$task)
  taskShps <- stats::setNames(figureTaskShapes, figureLabels$task)
  xBreaks <- c(10, 30, 50, 100, 250, 500, 1000, 3000)
  xLabels <- c("10", "30", "50", "100", "250", "500", "1,000", "Whole\nDBs")
  dividerX <- 1750

  basePanel <- function(showX = FALSE, showLegend = FALSE) {
    ggplot2::theme_minimal(base_size = 10.5) +
      ggplot2::theme(
        text = ggplot2::element_text(colour = figureInk[["primary"]]),
        axis.text = ggplot2::element_text(colour = figureInk[["secondary"]]),
        axis.text.x = if (showX) ggplot2::element_text(colour = figureInk[["secondary"]], size = 9.5) else ggplot2::element_blank(),
        axis.ticks.x = if (showX) ggplot2::element_line(colour = figureInk[["muted"]], linewidth = 0.35) else ggplot2::element_blank(),
        axis.title.x = if (showX) ggplot2::element_text(margin = ggplot2::margin(t = 6), size = 10.5) else ggplot2::element_blank(),
        axis.title.y = ggplot2::element_text(size = 9.8, margin = ggplot2::margin(r = 6)),
        panel.grid.minor = ggplot2::element_blank(),
        panel.grid.major.x = ggplot2::element_blank(),
        panel.grid.major.y = ggplot2::element_line(colour = figureInk[["grid"]], linewidth = 0.35),
        panel.border = ggplot2::element_rect(fill = NA, colour = figureInk[["muted"]], linewidth = 0.45),
        plot.tag = ggplot2::element_text(face = "bold", size = 12, colour = figureInk[["primary"]]),
        plot.tag.position = "topleft",
        legend.position = if (showLegend) "top" else "none",
        legend.justification = "left",
        legend.title = ggplot2::element_blank(),
        legend.text = ggplot2::element_text(size = 9.5),
        legend.margin = ggplot2::margin(b = 2),
        plot.margin = ggplot2::margin(t = if (showLegend) 4 else 5, r = 12, b = if (showX) 4 else 3, l = 4)
      )
  }

  xScale <- ggplot2::scale_x_log10(breaks = xBreaks, labels = xLabels, limits = c(8.2, 3700), expand = c(0.01, 0.01))

  # Panel A: Held-out AUC difference vs pooled lasso
  pA <- ggplot2::ggplot() +
    ggplot2::geom_vline(xintercept = dividerX, colour = figureInk[["muted"]], linetype = "dotted", linewidth = 0.45) +
    ggplot2::geom_hline(yintercept = 0, colour = figureInk[["muted"]], linetype = "dashed", linewidth = 0.45) +
    ggplot2::geom_point(data = avg, ggplot2::aes(x = .data$xDodged, y = .data$aucDifference,
      colour = .data$taskLabel, shape = .data$taskLabel), size = 1.6, alpha = 0.28, show.legend = FALSE) +
    ggplot2::geom_line(data = medAuc[medAuc$isGrid, , drop = FALSE],
      ggplot2::aes(x = .data$x, y = .data$aucDifference, colour = .data$taskLabel), linewidth = 0.85) +
    ggplot2::geom_point(data = medAuc,
      ggplot2::aes(x = .data$x, y = .data$aucDifference, colour = .data$taskLabel, shape = .data$taskLabel), size = 2.4) +
    xScale +
    ggplot2::scale_y_continuous(breaks = seq(-0.06, 0.02, by = 0.02),
      labels = function(v) signedNumber(v, 2), limits = c(-0.068, 0.022)) +
    ggplot2::scale_colour_manual(values = taskCols) +
    ggplot2::scale_shape_manual(values = taskShps) +
    ggplot2::labs(y = "AUC difference\nvs pooled", x = NULL, tag = "A") +
    basePanel(showX = FALSE, showLegend = TRUE)

  # Panel B: Calibration slope (log scale) — observed (solid) vs dilution-adjusted b_+ (dashed)
  pB <- ggplot2::ggplot() +
    ggplot2::geom_vline(xintercept = dividerX, colour = figureInk[["muted"]], linetype = "dotted", linewidth = 0.45) +
    ggplot2::geom_hline(yintercept = 1, colour = figureInk[["muted"]], linetype = "dashed", linewidth = 0.45) +
    ggplot2::geom_point(data = avg, ggplot2::aes(x = .data$xDodged, y = .data$calibrationSlope,
      colour = .data$taskLabel, shape = .data$taskLabel), size = 1.5, alpha = 0.22, show.legend = FALSE) +
    ggplot2::geom_line(data = medSlopeAll[medSlopeAll$isGrid, , drop = FALSE],
      ggplot2::aes(x = .data$x, y = .data$slope, colour = .data$taskLabel, linetype = .data$series,
        group = interaction(.data$taskLabel, .data$series)), linewidth = 0.8) +
    ggplot2::geom_point(data = medSlopeObs,
      ggplot2::aes(x = .data$x, y = .data$calibrationSlope, colour = .data$taskLabel, shape = .data$taskLabel),
      size = 2.4, show.legend = FALSE) +
    ggplot2::geom_point(data = medSlopeAdj[medSlopeAdj$x <= 100, , drop = FALSE],
      ggplot2::aes(x = .data$x, y = .data$slopeAdj, colour = .data$taskLabel, shape = .data$taskLabel),
      size = 1.9, alpha = 0.85, show.legend = FALSE) +
    xScale +
    ggplot2::scale_y_log10(breaks = c(0.5, 1, 2, 5, 10, 30, 100),
      labels = c("0.5", "1", "2", "5", "10", "30", "100"), limits = c(0.35, 130)) +
    ggplot2::scale_colour_manual(values = taskCols, guide = "none") +
    ggplot2::scale_shape_manual(values = taskShps, guide = "none") +
    ggplot2::scale_linetype_manual(values = stats::setNames(c("solid", "22"), seriesLabels)) +
    ggplot2::guides(linetype = ggplot2::guide_legend(override.aes = list(colour = figureInk[["primary"]], linewidth = 0.8))) +
    ggplot2::labs(y = "Calibration slope\n(log scale)", x = NULL, tag = "B") +
    basePanel(showX = FALSE, showLegend = TRUE) +
    ggplot2::theme(legend.position = c(0.84, 0.95), legend.justification = c(1, 1),
      legend.background = ggplot2::element_rect(fill = ggplot2::alpha("white", 0.92), colour = NA),
      legend.key.width = grid::unit(18, "pt"), legend.spacing.y = grid::unit(1, "pt"),
      legend.text = ggplot2::element_text(size = 8.6),
      plot.margin = ggplot2::margin(t = 5, r = 12, b = 3, l = 4))

  # Panel C: Intercept-only entry weight u (%) among successful fits
  pC <- ggplot2::ggplot() +
    ggplot2::geom_vline(xintercept = dividerX, colour = figureInk[["muted"]], linetype = "dotted", linewidth = 0.45) +
    ggplot2::geom_point(data = avg, ggplot2::aes(x = .data$xDodged, y = 100 * .data$u,
      colour = .data$taskLabel, shape = .data$taskLabel), size = 1.6, alpha = 0.28, show.legend = FALSE) +
    ggplot2::geom_line(data = medU[medU$isGrid, , drop = FALSE],
      ggplot2::aes(x = .data$x, y = 100 * .data$u, colour = .data$taskLabel), linewidth = 0.85) +
    ggplot2::geom_point(data = medU,
      ggplot2::aes(x = .data$x, y = 100 * .data$u, colour = .data$taskLabel, shape = .data$taskLabel), size = 2.4) +
    xScale +
    ggplot2::scale_y_continuous(breaks = seq(0, 100, by = 25),
      labels = function(v) paste0(v, "%"), limits = c(-3, 104)) +
    ggplot2::scale_colour_manual(values = taskCols) +
    ggplot2::scale_shape_manual(values = taskShps) +
    ggplot2::labs(y = "Intercept-only\nweight (%)", x = "Expected outcomes per training site", tag = "C") +
    basePanel(showX = TRUE, showLegend = FALSE)

  deferredFigure(function() stackedPlots(list(pA, pB, pC), heights = c(1.18, 1.24, 1.15)))
}
