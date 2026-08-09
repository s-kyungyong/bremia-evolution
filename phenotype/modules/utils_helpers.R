#!/usr/bin/env Rscript

################################################################################
# utils_helpers.R
#
# Shared helpers used by the orchestrator (run_pipeline.R) and, where
# noted, by individual modules. Modules should otherwise be pure functions
# -- no file I/O, no reading global variables -- so this file is the one
# place that owns caching, timing, and warning/error handling.
################################################################################

timestamp <- function() format(Sys.time(), "%Y-%m-%d %H:%M:%S")

#' Run a pipeline step with caching, timing, and error/warning handling
#'
#' Combines three things that were previously separate helpers
#' (timed_step(), safe_step(), and ad hoc file-existence checks scattered
#' through the monolithic script) into one wrapper used for every stage:
#'
#'   1. CACHING: if a cached .rds already exists at `path` and `force` is
#'      FALSE, it is loaded and returned immediately -- `expr` is never
#'      evaluated. This is what lets you rerun one downstream stage (e.g.
#'      richness) without re-paying for an upstream stage (e.g. a 30-minute
#'      PERMANOVA) just because you changed a parameter three stages later.
#'   2. WARNING HANDLING: warnings raised inside `expr` are logged and
#'      muffled via withCallingHandlers() nested inside tryCatch() -- NOT
#'      via tryCatch()'s own warning= argument, which cannot successfully
#'      call invokeRestart("muffleWarning") because tryCatch() handlers run
#'      after the call stack has already unwound. (This exact bug crashed
#'      an earlier version of this pipeline; see the comment in the
#'      original safe_step() this replaces.)
#'   3. ERROR HANDLING: a genuine error in `expr` is caught, logged, and
#'      `on_error` is returned instead of halting the whole pipeline.
#'      Failures are NOT cached by default (cache_errors = FALSE), so
#'      fixing the bug and rerunning the orchestrator will actually retry
#'      the step rather than silently replaying the old failure.
#'
#' @param label    Human-readable step name, used in log messages.
#' @param path     .rds path used both to check for a cache and to save a
#'                 freshly computed result. Parent directories are created
#'                 automatically.
#' @param expr     Expression to evaluate if no usable cache exists.
#' @param force    If TRUE, ignore any existing cache and recompute. Pass
#'                 this from a single named list of overrides in the
#'                 orchestrator (see run_pipeline.R) so any one stage can
#'                 be forced to rerun without touching the others.
#' @param on_error Value returned (and, if cache_errors = TRUE, cached) if
#'                 `expr` errors.
#' @param cache_errors If TRUE, cache the on_error fallback so a known
#'                 failure is not retried on every subsequent run. Default
#'                 FALSE.
#' @param log_path Optional file to append "timestamp \\t label \\t error"
#'                 lines to, for a single place to review all failures
#'                 across a run.
#'
#' @return The step's result (from cache, freshly computed, or on_error).
run_step <- function(
  label,
  path,
  expr,
  force = FALSE,
  on_error = NULL,
  cache_errors = FALSE,
  log_path = NULL
) {
  if (!force && file.exists(path)) {
    message("[", timestamp(), "] CACHE HIT: ", label, " <- ", path)
    return(readRDS(path))
  }

  message("[", timestamp(), "] RUNNING: ", label)
  start <- proc.time()[["elapsed"]]

  result <- tryCatch(
    list(
      ok = TRUE,
      value = withCallingHandlers(
        force(expr),
        warning = function(w) {
          message(
            "[", timestamp(), "] WARNING during '", label, "': ",
            conditionMessage(w)
          )
          invokeRestart("muffleWarning")
        }
      )
    ),
    error = function(e) {
      list(ok = FALSE, value = on_error, error = conditionMessage(e))
    }
  )

  elapsed <- proc.time()[["elapsed"]] - start

  if (!result$ok) {
    message(
      "[", timestamp(), "] ERROR during '", label, "': ", result$error,
      " (", round(elapsed, 1), "s) -- returning fallback and continuing."
    )
    if (!is.null(log_path)) {
      dir.create(dirname(log_path), recursive = TRUE, showWarnings = FALSE)
      cat(
        paste0(timestamp(), "\t", label, "\t", result$error, "\n"),
        file = log_path,
        append = TRUE
      )
    }
    if (cache_errors) {
      dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
      saveRDS(result$value, path)
      message(
        "  (error fallback cached at ", path, " -- delete this file or ",
        "pass force=TRUE to retry the step)"
      )
    }
    return(result$value)
  }

  message(
    "[", timestamp(), "] DONE: ", label, " (", round(elapsed, 1), "s)"
  )
  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
  saveRDS(result$value, path)
  result$value
}

# Row-binds a list of data.frames that may not all share the same columns
# (e.g. a "skipped" placeholder row vs. a "completed" row built via cbind()
# with extra summary columns). Plain rbind() errors with "numbers of
# columns of arguments do not match" in this situation; this takes the
# union of column names across the list and NA-fills any gaps before
# binding.
safe_rbind_list <- function(list_of_frames) {
  list_of_frames <- Filter(Negate(is.null), list_of_frames)
  list_of_frames <- Filter(function(df) nrow(df) > 0, list_of_frames)

  if (length(list_of_frames) == 0) {
    return(NULL)
  }

  all_cols <- unique(unlist(lapply(list_of_frames, names)))

  list_of_frames <- lapply(list_of_frames, function(df) {
    missing_cols <- setdiff(all_cols, names(df))
    for (col in missing_cols) {
      df[[col]] <- NA
    }
    df[, all_cols, drop = FALSE]
  })

  do.call(rbind, list_of_frames)
}

# Mean pairwise distance among a set of isolates (by row/column index into
# a square distance matrix). Used for the primary, native-scale dispersion
# metric (mean within-region pairwise Gower dissimilarity) rather than
# PERMDISP's PCoA-corrected distance-to-centroid.
mean_within_pairwise_distance <- function(Dmat, idx) {
  d <- Dmat[idx, idx, drop = FALSE]
  mean(d[upper.tri(d)])
}
