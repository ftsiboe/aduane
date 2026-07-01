# helpers.R
# Pipeline utility functions used by the manuscript replication drivers
# (e.g. data-raw/manuscript/gh-demand-poultry/scripts/run_all.R): locating the
# repo root, sourcing R steps, running Stata do-files in batch, and clearing
# previously generated outputs.

#' Locate the repository root
#'
#' Finds the root of the package/repository by walking up the directory tree
#' from a set of candidate starting points until a marker file (by default
#' `DESCRIPTION`) is found. Candidates are tried in priority order: the
#' `Rscript --file=` path, the `source()` `ofile` path, the current working
#' directory, and finally `fallback` (useful for interactive/pasted runs where
#' no file context exists).
#'
#' @param marker File name whose presence identifies the root. Default
#'   `"DESCRIPTION"`.
#' @param fallback Optional absolute path tried last if the marker is not found
#'   by walking up from the automatic candidates.
#' @param max_up Maximum number of parent directories to ascend from each
#'   candidate. Default `8`.
#' @return The normalised repo-root path (character), or `NA_character_` if the
#'   marker could not be located.
#' @export
find_repo_root <- function(marker = "DESCRIPTION", fallback = NULL, max_up = 8L) {
  cands <- character(0)
  # (a) Rscript --file=
  args <- commandArgs(trailingOnly = FALSE)
  f <- sub("^--file=", "", args[grepl("^--file=", args)])
  if (length(f)) cands <- c(cands, dirname(normalizePath(f, winslash = "/", mustWork = FALSE)))
  # (b) source(...)$ofile
  of <- tryCatch(sys.frame(1)$ofile, error = function(e) NULL)
  if (!is.null(of) && nzchar(of)) cands <- c(cands, dirname(normalizePath(of, winslash = "/", mustWork = FALSE)))
  # (c) working directory
  cands <- c(cands, normalizePath(getwd(), winslash = "/", mustWork = FALSE))
  # (d) explicit fallback
  if (!is.null(fallback) && nzchar(fallback))
    cands <- c(cands, normalizePath(fallback, winslash = "/", mustWork = FALSE))

  for (d in cands) {
    p <- d
    for (i in seq_len(max_up)) {
      if (file.exists(file.path(p, marker))) return(p)
      up <- dirname(p); if (identical(up, p)) break; p <- up
    }
  }
  NA_character_
}

#' Source an R pipeline step
#'
#' Sources an R script in a fresh child environment (so each step's
#' `rm(list = ls())` and top-level assignments stay contained) while leaving
#' process-level state such as the working directory and environment variables
#' intact.
#'
#' @param file Script file name or path. If `dir` is supplied it is treated as a
#'   name within `dir`; otherwise used as given.
#' @param dir Optional directory holding `file`.
#' @param envir Environment in which to evaluate the script. Defaults to a new
#'   environment whose parent is the global environment.
#' @param quiet If `FALSE` (default) print a banner naming the step.
#' @return Invisibly, the path that was sourced.
#' @export
run_r <- function(file, dir = NULL, envir = new.env(parent = globalenv()), quiet = FALSE) {
  path <- if (is.null(dir)) file else file.path(dir, file)
  if (!quiet) message("\n==== R  : ", basename(path), " ====")
  source(path, local = envir, chdir = FALSE)
  invisible(path)
}

#' Run a Stata do-file in batch
#'
#' Executes a `.do` file in Stata's non-interactive batch mode (no GUI, no
#' dialogs) and, on completion, relocates the batch log that Stata writes into
#' the working directory. The Stata executable is located from, in order:
#' `stata_exe`, the `STATA_EXE` environment variable, a `Stata16` install under
#' `Program Files` (MP > SE > IC), the system `PATH`, then any other
#' `Program Files\\Stata*` install.
#'
#' @param file Do-file name or path. If `dir` is supplied it is treated as a
#'   name within `dir`.
#' @param dir Optional directory holding `file`; also the default `log_dir`.
#' @param stata_exe Optional explicit path to the Stata executable.
#' @param log_dir Directory to move the generated `<do-basename>.log` into.
#'   Defaults to `dir` (or the do-file's own directory).
#' @param quiet If `FALSE` (default) print a banner and log location.
#' @return Invisibly `TRUE` if Stata returned status 0, `FALSE` if it errored or
#'   no executable was found.
#' @export
run_do <- function(file, dir = NULL, stata_exe = NULL, log_dir = dir, quiet = FALSE) {
  path <- if (is.null(dir)) file else file.path(dir, file)
  if (!quiet) message("\n==== do : ", basename(path), " ====")

  exe <- if (!is.null(stata_exe) && nzchar(stata_exe)) stata_exe else Sys.getenv("STATA_EXE", unset = NA)
  if (is.na(exe) || !nzchar(exe)) {
    cand <- Sys.glob(c("C:/Program Files/Stata16/StataMP-64.exe",
                       "C:/Program Files/Stata16/StataSE-64.exe",
                       "C:/Program Files/Stata16/StataIC-64.exe",
                       "C:/Program Files/Stata16/Stata*-64.exe",
                       "C:/Program Files/Stata16/Stata*.exe"))
    if (!length(cand)) {
      cand <- Sys.which(c("StataMP-64", "StataSE-64", "StataBE-64",
                          "StataMP", "StataSE", "StataBE",
                          "stata-mp", "stata-se", "stata"))
      cand <- cand[nzchar(cand)]
    }
    if (!length(cand)) {
      cand <- sort(Sys.glob(c("C:/Program Files/Stata*/Stata*-64.exe",
                              "C:/Program Files/Stata*/Stata*.exe",
                              "C:/Program Files (x86)/Stata*/Stata*.exe")),
                   decreasing = TRUE)
    }
    exe <- if (length(cand)) cand[[1]] else NA
  }
  if (is.na(exe)) {
    message("  [skipped] Stata executable not found. Set STATA_EXE or pass stata_exe; ",
            "or run manually:\n            do \"", normalizePath(path, winslash = "/", mustWork = FALSE), "\"")
    return(invisible(FALSE))
  }

  # Windows Stata uses /e (batch, run & exit); Unix builds use -b.
  batch_args <- if (.Platform$OS.type == "windows")
    c("/e", "do", shQuote(path)) else c("-b", "do", shQuote(path))
  status <- system2(exe, batch_args, wait = TRUE)

  # /e writes <do-basename>.log into the working dir; relocate it.
  log_name <- sub("\\.do$", ".log", basename(path))
  log_root <- file.path(getwd(), log_name)
  if (is.null(log_dir)) log_dir <- dirname(normalizePath(path, winslash = "/", mustWork = FALSE))
  if (file.exists(log_root) && !identical(normalizePath(dirname(log_root), mustWork = FALSE),
                                          normalizePath(log_dir, mustWork = FALSE))) {
    log_dst <- file.path(log_dir, log_name)
    if (file.rename(log_root, log_dst) ||
        suppressWarnings(file.copy(log_root, log_dst, overwrite = TRUE) && file.remove(log_root)))
      if (!quiet) message("  log -> ", log_dst)
  }

  if (!identical(status, 0L))
    warning("Stata returned non-zero status (", status, ") for ", basename(path),
            " - check ", log_name)
  invisible(identical(status, 0L))
}

#' Clear previously generated manuscript outputs
#'
#' Removes only pipeline-generated artifacts under a manuscript directory so a
#' driver can rebuild from a clean state. Deleted: generated exhibit figures
#' (top-level `exhibits/*.png`), the inline objects file
#' (`narrative/article_objects.json`), rendered manuscripts
#' (`narrative/article_poultry*.docx`), and stray Stata `.log` files. The
#' staged results tree (`fastscratch/<manuscript>/legacy`) is removed **only**
#' when `source == "legacy"`, since it is regenerated by the staging step; a
#' `"replicated"` model run is never auto-deleted. Preserved regardless (only
#' `*.png` are removed from `exhibits/`): the exhibit table CSVs `exhibits/*.csv`,
#' `exhibits/static/`, and `narrative/reference.docx`.
#'
#' @param manu_dir Manuscript directory (holds `exhibits/` and `narrative/`).
#' @param fastscratch_legacy Optional path to the re-stageable `legacy` results
#'   tree; removed only when `source == "legacy"`.
#' @param source Exhibit source, `"legacy"` or `"replicated"`. Only `"legacy"`
#'   triggers removal of `fastscratch_legacy`.
#' @param log_dirs Character vector of directories to sweep for `*.log` files.
#' @param clean Master switch. If `FALSE` the function is a no-op and returns
#'   `character(0)` (keep existing outputs). Default `TRUE`.
#' @param verbose If `TRUE` (default) message each removed path.
#' @return Invisibly, a character vector of the paths removed.
#' @export
clean_generated_output <- function(manu_dir, fastscratch_legacy = NULL, source = "legacy",
                                   log_dirs = getwd(), clean = TRUE, verbose = TRUE) {
  if (!isTRUE(clean)) {
    if (verbose) message("clean_generated_output: clean = FALSE, keeping existing outputs.")
    return(invisible(character(0)))
  }
  removed <- character(0)
  rm_if <- function(paths) {
    paths <- paths[file.exists(paths)]
    if (length(paths)) {
      unlink(paths, recursive = TRUE, force = TRUE)
      if (verbose) for (p in paths) message("  cleaned: ", p)
      removed <<- c(removed, paths)
    }
  }
  # generated exhibit figures (top level only; static/ + figure_data/ kept)
  rm_if(list.files(file.path(manu_dir, "exhibits"), pattern = "\\.png$", full.names = TRUE))
  # rendered manuscript(s) + inline objects (reference.docx kept)
  rm_if(c(file.path(manu_dir, "narrative", "article_objects.json"),
          Sys.glob(file.path(manu_dir, "narrative", "article_poultry*.docx"))))
  # results workbook / staged tree - only the re-stageable legacy source
  if (identical(source, "legacy") && !is.null(fastscratch_legacy))
    rm_if(fastscratch_legacy)
  # stray Stata batch logs
  if (length(log_dirs)) rm_if(unlist(lapply(log_dirs, function(d) Sys.glob(file.path(d, "*.log")))))
  invisible(removed)
}
