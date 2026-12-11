# Annotation tables used by amRviz.
.ORB_VIZ_FILES <- c(
  "dyads.parquet", "gene_names.parquet", "protein_names.parquet",
  "protein_Pfam.parquet", "protein_COG.parquet", "protein_AMRFinder.parquet",
  "protein_DefenseCas.parquet"
)

# Keep ties in their original order.
.exportOrbImportance <- function(from, to) {
  temporary <- tempfile("orb-export-")
  dir.create(temporary)
  on.exit(unlink(temporary, recursive = TRUE), add = TRUE)
  con <- DBI::dbConnect(duckdb::duckdb(), dbdir = ":memory:")
  on.exit(DBI::dbDisconnect(con, shutdown = TRUE), add = TRUE, after = FALSE)
  DBI::dbExecute(con, "SET threads = 1")
  DBI::dbExecute(con, "SET memory_limit = '2GB'")
  DBI::dbExecute(con, paste("SET temp_directory =", DBI::dbQuoteString(con, temporary)))
  DBI::dbExecute(con, paste0(
    "COPY (SELECT * EXCLUDE(file_row_number) FROM read_parquet(",
    DBI::dbQuoteString(con, from), ", file_row_number=true)",
    " QUALIFY ROW_NUMBER() OVER (PARTITION BY task_id ORDER BY ABS(Importance)",
    " DESC NULLS LAST, file_row_number) <= 100 ORDER BY file_row_number) TO ",
    DBI::dbQuoteString(con, to),
    " (FORMAT PARQUET, COMPRESSION ZSTD, COMPRESSION_LEVEL 9)"
  ))
  invisible(to)
}

.copyOrbFile <- function(from, to) {
  dir.create(dirname(to), recursive = TRUE, showWarnings = FALSE)
  if (!file.copy(normalizePath(from, mustWork = TRUE), to, copy.mode = TRUE)) {
    stop("Could not copy ORB file: ", from, call. = FALSE)
  }
}

# Find the original dataset even when a completed run has been relocated.
.exportSourceOrb <- function(run_dir, manifest, orb_dir, call) {
  input <- manifest$dataset$input_orb
  if (is.null(orb_dir)) {
    recorded <- input$directory
    candidates <- c(
      .runOrbDirectory(run_dir),
      if (rlang::is_string(recorded)) file.path(run_dir, recorded),
      if (rlang::is_string(recorded)) recorded
    )
    candidates <- candidates[dir.exists(candidates)]
    if (!length(candidates)) {
      .amrAbort("invalid_argument", "Source ORB unavailable; supply `orb_dir`.", call = call)
    }
    orb_dir <- candidates[[1L]]
  }
  if (!rlang::is_string(orb_dir) || !dir.exists(orb_dir)) {
    .amrAbort("invalid_argument", "`orb_dir` must be an existing dataset ORB.", call = call)
  }
  orb <- readORB(orb_dir)
  if (!identical(orb$dataset_id, manifest$dataset_id) ||
      !identical(orb$producer_run_id, input$producer_run_id)) {
    .amrAbort("invalid_argument", "The source ORB does not match the modeled dataset and producer run.", call = call)
  }
  orb
}

#' Export a completed run for amRviz
#'
#' Bundle an amRdata ORB and one completed amRml run. The modeling workflow
#' also calls this function after fitting or array collection.
#'
#' @param run_dir Completed amRml run directory.
#' @param out_dir Where to write the export. Minimal exports go next to the
#'   source ORB, under `<orb-name>-exports/<run-name>/`. Full exports default to
#'   `<run_dir>/export/orb/`.
#' @param profile `"minimal"` (default) includes metadata, annotations, model
#'   results, rescoring, and up to 100 importance rows per task. `"full"`
#'   includes the full dataset and model results. Both include CRAP evidence
#'   when available.
#' @param overwrite Replace a previous export.
#' @param orb_dir Source amRdata ORB. Supply this if the run has moved and
#'   amRml cannot find its source ORB.
#'
#' @details
#' Minimal exports are for visualization. CRAP evidence is prepared separately
#' from the source run's rescoring tables and uses its saved settings. The
#' importance limit applies to the regular model results table.
#'
#' @return Invisibly, the absolute export path. Use it as `results_root` in
#'   amRviz.
#' @examples
#' \dontrun{
#' exported <- exportORB("data/orb/amRml/run")
#' exportORB("data/orb/amRml/run", out_dir = "sharing/full-orb", profile = "full")
#' }
#' @export
exportORB <- function(run_dir, out_dir = NULL, profile = c("minimal", "full"),
                      overwrite = FALSE, orb_dir = NULL) {
  call <- rlang::current_env()
  profile <- match.arg(profile)
  .checkArgFlag(overwrite, "overwrite", call = call)
  if (!rlang::is_string(run_dir) || !dir.exists(run_dir)) {
    .amrAbort("invalid_argument", "`run_dir` must be an existing completed run.", call = call)
  }
  run_dir <- normalizePath(run_dir, winslash = "/", mustWork = TRUE)
  manifest_path <- file.path(run_dir, "manifest.json")
  manifest <- if (file.exists(manifest_path)) jsonlite::read_json(manifest_path) else NULL
  if (!identical(manifest$manifest_type, "amR_ml") ||
      !identical(as.integer(manifest$schema_version), 1L) ||
      !identical(manifest$artifacts$amRviz_input$status, "ready")) {
    .amrAbort("invalid_argument", "Export requires a v1 amRml manifest with ready results.", call = call)
  }
  orb <- .exportSourceOrb(run_dir, manifest, orb_dir, call)
  default_out <- is.null(out_dir)
  if (default_out) {
    out_dir <- if (profile == "minimal") {
      file.path(dirname(orb$directory), paste0(basename(orb$directory), "-exports"), basename(run_dir))
    } else {
      file.path(run_dir, "export", "orb")
    }
  }
  if (!rlang::is_string(out_dir) || !nzchar(out_dir)) {
    .amrAbort("invalid_argument", "`out_dir` must be a directory path.", call = call)
  }
  out_dir <- chartr("\\", "/", .resolvePath(out_dir, call = call))
  orb$directory <- chartr("\\", "/", orb$directory)
  inside <- function(child, parent) child == parent || startsWith(child, paste0(parent, "/"))
  if (inside(run_dir, out_dir) || inside(orb$directory, out_dir) ||
      (inside(out_dir, run_dir) && !inside(out_dir, file.path(run_dir, "export"))) ||
      (inside(out_dir, orb$directory) && !inside(out_dir, file.path(run_dir, "export")))) {
    .amrAbort("invalid_argument", "Choose a destination outside the source ORB or in the run export directory.", call = call)
  }
  if (file.exists(out_dir)) {
    marker <- file.path(out_dir, "EXPORT.json")
    previous <- if (file.exists(marker)) tryCatch(jsonlite::read_json(marker), error = function(e) NULL) else NULL
    if (default_out && profile == "minimal" &&
        identical(previous$manifest_type, "amR_orb_export") &&
        !identical(previous$model_manifest_id, manifest$manifest_id)) {
      .amrAbort("invalid_argument", "The default destination contains another run. Supply `out_dir`.", call. = call)
    }
    if (!overwrite || !identical(previous$manifest_type, "amR_orb_export")) {
      .amrAbort("invalid_argument", "Destination exists; overwrite only a previous export with `overwrite = TRUE`.", call = call)
    }
  }
  dir.create(dirname(out_dir), recursive = TRUE, showWarnings = FALSE)
  staging <- tempfile(".orb-export-", tmpdir = dirname(out_dir))
  dir.create(staging)
  on.exit(unlink(staging, recursive = TRUE), add = TRUE)
  run_name <- basename(run_dir)
  exported_run <- file.path(staging, "amRml", run_name)
  dir.create(exported_run, recursive = TRUE)
  if (profile == "full") {
    provenance <- file.path(staging, "provenance")
    dir.create(provenance)
    .copyOrbFile(orb$manifest_path, file.path(provenance, "amRdata-manifest.original.json"))
    .copyOrbFile(manifest_path, file.path(provenance, "amRml-manifest.original.json"))
  } else {
    manifest$runs <- lapply(manifest$runs, function(run) {
      run$events <- Filter(function(event) is.null(event$details$n_completed), run$events)
      run
    })
  }
  data_manifest <- jsonlite::read_json(orb$manifest_path)
  data_name <- basename(orb$manifest_path)
  metadata_name <- basename(orb$metadata_parquet)
  data_files <- if (profile == "minimal") c(metadata_name, .ORB_VIZ_FILES) else
    basename(list.files(orb$directory, full.names = TRUE)[!dir.exists(list.files(orb$directory, full.names = TRUE))])
  data_files <- setdiff(data_files, c(data_name, "EXPORT.json"))
  data_files <- data_files[file.exists(file.path(orb$directory, data_files))]
  for (file in data_files) .copyOrbFile(file.path(orb$directory, file), file.path(staging, file))
  required <- c("metadata/matrices.parquet", "results/tasks.parquet", "results/performance.parquet", "results/importance.parquet")
  if (!all(file.exists(file.path(run_dir, required)))) stop("Completed model tables are missing.", call. = FALSE)
  model_files <- if (profile == "minimal") {
    c(required, "metadata/eligibility.parquet")
  } else {
    files <- list.files(run_dir, recursive = TRUE, full.names = FALSE)
    files[!grepl("^(state|hpc|export)/|^results/crap-live/", files) &
            !files %in% c("manifest.json", file.path("results/rescoring",
              c("feature-seeds.parquet", "feature-dyad.parquet", "feature-summary.parquet")))]
  }
  rescoring <- manifest$artifacts$feature_rescoring
  if (profile == "minimal" && identical(rescoring$status, "ready")) {
    rescoring_dir <- rescoring$directory
    if (!identical(rescoring_dir, "results/rescoring")) stop("Unsupported v1 rescoring directory.", call. = FALSE)
    native <- file.path(rescoring_dir, paste0(c("optimal_models", "model_summary", "qualified_features", "qualified_dyads"), ".parquet"))
    if (!all(file.exists(file.path(run_dir, native)))) stop("Ready rescoring tables are missing.", call. = FALSE)
    model_files <- c(model_files, native, file.path(rescoring_dir, "parameters.json"))
  }
  model_files <- unique(model_files[file.exists(file.path(run_dir, model_files))])
  for (file in model_files) {
    to <- file.path(exported_run, file)
    if (profile == "minimal" && file == "results/importance.parquet") {
      dir.create(dirname(to), recursive = TRUE, showWarnings = FALSE)
      .exportOrbImportance(file.path(run_dir, file), to)
    } else .copyOrbFile(file.path(run_dir, file), to)
  }
  source_db <- data_manifest$artifacts$amRml_input$parquet_duckdb
  live <- .exportCrapEvidence(run_dir, orb$directory, source_db, rescoring, exported_run)
  manifest$artifacts$amRviz_input$crap_live <- NULL
  if (!is.null(rescoring)) manifest$artifacts$feature_rescoring$live <- live
  # Point the exported manifests to files inside the bundle.
  data_manifest$artifacts$amRml_input$directory <- "."
  data_manifest$artifacts$amRml_input$metadata_parquet <- metadata_name
  if (profile == "minimal") {
    data_manifest$artifacts$amRml_input$status <- "not_ready"
    data_manifest$artifacts$amRml_input$reason <- "This export contains visualization inputs."
  } else {
    data_manifest$artifacts$amRml_input$parquet_duckdb <- basename(chartr("\\", "/", data_manifest$artifacts$amRml_input$parquet_duckdb))
  }
  manifest$dataset$input_orb$directory <- "../.."
  manifest$dataset$input_orb$manifest <- paste0("../../", data_name)
  manifest$dataset$input_orb$path_mode <- "relative_to_manifest"
  manifest$artifacts$amRviz_input$source_orb_manifest <- paste0("../../", data_name)
  manifest$artifacts$orb_export <- NULL
  manifest$artifacts$resume_state <- list(status = "not_included", retained = FALSE)
  if (profile == "minimal") {
    manifest$artifacts$amRviz_input$results <- list(tasks = "results/tasks.parquet", performance = "results/performance.parquet", importance = "results/importance.parquet")
    manifest$artifacts$amRviz_input$models <- NULL
    manifest$artifacts$feature_rescoring$crap_ready <- NULL
  }
  distribution <- list(profile = profile, importance_top_n_per_task = if (profile == "minimal") 100L else NULL,
                       can_resume = FALSE, can_rescore = profile == "full")
  manifest$distribution <- data_manifest$distribution <- distribution
  write_json <- function(x, path) jsonlite::write_json(x, path, pretty = TRUE, auto_unbox = TRUE, null = "null")
  write_json(data_manifest, file.path(staging, data_name))
  write_json(manifest, file.path(exported_run, "manifest.json"))
  writeLines(c(
    paste("amR ORB export", profile, sep = " | "),
    "Use this directory as results_root in amRviz.",
    if (profile == "minimal") "Includes up to 100 importance rows per task.",
    if (!is.null(live)) "Includes CRAP evidence."
  ), file.path(staging, "README.txt"))
  files <- list.files(staging, recursive = TRUE, full.names = FALSE)
  inventory <- list(manifest_type = "amR_orb_export", schema_version = 1L, profile = profile,
                    created_at = as.character(Sys.time()), dataset_id = orb$dataset_id,
                    source_manifest_id = data_manifest$manifest_id,
                    source_producer_run_id = orb$producer_run_id,
                    model_manifest_id = manifest$manifest_id,
                    model_directory = paste0("amRml/", run_name),
                    importance_top_n_per_task = distribution$importance_top_n_per_task,
                    files = lapply(files, function(file) list(path = file, size_bytes = unname(file.info(file.path(staging, file))$size))))
  write_json(inventory, file.path(staging, "EXPORT.json"))
  backup <- NULL
  if (file.exists(out_dir)) {
    backup <- tempfile(".orb-export-previous-", tmpdir = dirname(out_dir))
    if (!file.rename(out_dir, backup)) stop("Could not preserve previous export.", call. = FALSE)
  }
  if (!file.rename(staging, out_dir)) {
    if (!is.null(backup)) file.rename(backup, out_dir)
    stop("Could not install exported ORB.", call. = FALSE)
  }
  if (!is.null(backup)) unlink(backup, recursive = TRUE)
  invisible(out_dir)
}
