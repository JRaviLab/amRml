# Annotation and dyad files used by amRviz.
.ORB_VIZ_FILES <- c(
  "dyads.parquet", "gene_names.parquet", "protein_names.parquet",
  "protein_Pfam.parquet", "protein_COG.parquet", "protein_AMRFinder.parquet",
  "protein_DefenseCas.parquet"
)

# Rank by absolute importance; ties keep their original row order.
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

# Locate the data used to fit the models.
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
      .amrAbort("invalid_argument", "Could not find the data ORB. Supply `orb_dir`.", call = call)
    }
    orb_dir <- candidates[[1L]]
  }
  if (!rlang::is_string(orb_dir) || !dir.exists(orb_dir)) {
    .amrAbort("invalid_argument", "`orb_dir` must be an existing dataset ORB.", call = call)
  }
  orb <- readORB(orb_dir)
  if (!identical(orb$dataset_id, manifest$dataset_id) ||
      !identical(orb$producer_run_id, input$producer_run_id)) {
    .amrAbort("invalid_argument", "This data ORB is not the one used for the models.", call = call)
  }
  orb
}

#' Export an ORB for amRviz
#'
#' Exports an amRdata ORB and the results of one completed amRml run.
#' The modeling workflow calls this after fitting and rescoring. Call it
#' directly to export existing results.
#'
#' @param run_dir Folder containing completed amRml results.
#' @param out_dir Export folder. Default: `<run_dir>/export/orb`.
#' @param profile Files to include. `"minimal"` keeps the files amRviz needs
#'   and the top 100 features per task. `"full"` includes the original data
#'   files and complete model results, including predictions and saved fits.
#'   Both omit temporary files and other runs.
#' @param overwrite Replace an earlier export. Default: `FALSE`. Only exports
#'   created by this function can be replaced.
#' @param orb_dir Source amRdata ORB. If `NULL`, find it from the run folder
#'   or its manifest.
#'
#' @details
#' Results are placed under `<out_dir>/amRml/<run>/`. Keep the exported folder
#' together when moving or sharing it. Original manifests and a file list
#' are included.
#'
#' Minimal exports are for visualization. Use the original data and results
#' for new models or rescoring. Existing exports are kept if writing fails.
#'
#' @return The exported ORB path, invisibly. Use it as amRviz's `results_root`.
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
    .amrAbort("invalid_argument", "`run_dir` must point to completed amRml results.", call = call)
  }
  run_dir <- normalizePath(run_dir, winslash = "/", mustWork = TRUE)
  manifest_path <- file.path(run_dir, "manifest.json")
  manifest <- if (file.exists(manifest_path)) jsonlite::read_json(manifest_path) else NULL
  if (!identical(manifest$manifest_type, "amR_ml") ||
      !identical(as.integer(manifest$schema_version), 1L) ||
      !identical(manifest$artifacts$amRviz_input$status, "ready")) {
    .amrAbort("invalid_argument", "`run_dir` must contain a v1 amRml manifest with ready amRviz results.", call = call)
  }
  orb <- .exportSourceOrb(run_dir, manifest, orb_dir, call)
  out_dir <- out_dir %||% file.path(run_dir, "export", "orb")
  if (!rlang::is_string(out_dir) || !nzchar(out_dir)) {
    .amrAbort("invalid_argument", "`out_dir` must be a directory path.", call = call)
  }
  out_dir <- chartr("\\", "/", .resolvePath(out_dir, call = call))
  orb$directory <- chartr("\\", "/", orb$directory)
  inside <- function(child, parent) child == parent || startsWith(child, paste0(parent, "/"))
  if (inside(run_dir, out_dir) || inside(orb$directory, out_dir) ||
      (inside(out_dir, run_dir) && !inside(out_dir, file.path(run_dir, "export"))) ||
      (inside(out_dir, orb$directory) && !inside(out_dir, file.path(run_dir, "export")))) {
    .amrAbort("invalid_argument", "Choose a folder outside the original data and results, or under `<run_dir>/export/`.", call = call)
  }
  if (file.exists(out_dir)) {
    marker <- file.path(out_dir, "EXPORT.json")
    previous <- if (file.exists(marker)) tryCatch(jsonlite::read_json(marker), error = function(e) NULL) else NULL
    if (!overwrite || !identical(previous$manifest_type, "amR_orb_export")) {
      .amrAbort("invalid_argument", "The folder exists. Choose a new folder, or overwrite an earlier export with `overwrite = TRUE`.", call = call)
    }
  }
  dir.create(dirname(out_dir), recursive = TRUE, showWarnings = FALSE)
  staging <- tempfile(".orb-export-", tmpdir = dirname(out_dir))
  dir.create(staging)
  on.exit(unlink(staging, recursive = TRUE), add = TRUE)
  run_name <- basename(run_dir)
  exported_run <- file.path(staging, "amRml", run_name)
  dir.create(exported_run, recursive = TRUE)
  provenance <- file.path(staging, "provenance")
  dir.create(provenance)
  .copyOrbFile(orb$manifest_path, file.path(provenance, "amRdata-manifest.original.json"))
  .copyOrbFile(manifest_path, file.path(provenance, "amRml-manifest.original.json"))
  data_manifest <- jsonlite::read_json(orb$manifest_path)
  data_name <- basename(orb$manifest_path)
  metadata_name <- basename(orb$metadata_parquet)
  data_files <- if (profile == "minimal") c(metadata_name, .ORB_VIZ_FILES) else
    basename(list.files(orb$directory, full.names = TRUE)[!dir.exists(list.files(orb$directory, full.names = TRUE))])
  data_files <- setdiff(data_files, c(data_name, "EXPORT.json"))
  data_files <- data_files[file.exists(file.path(orb$directory, data_files))]
  for (file in data_files) .copyOrbFile(file.path(orb$directory, file), file.path(staging, file))
  required <- c("metadata/matrices.parquet", "results/tasks.parquet", "results/performance.parquet", "results/importance.parquet")
  if (!all(file.exists(file.path(run_dir, required)))) stop("Required model result files are missing.", call. = FALSE)
  model_files <- if (profile == "minimal") {
    c(required, "metadata/eligibility.parquet")
  } else {
    files <- list.files(run_dir, recursive = TRUE, full.names = FALSE)
    files[!grepl("^(state|hpc|export)/", files) & files != "manifest.json"]
  }
  rescoring <- manifest$artifacts$feature_rescoring
  if (profile == "minimal" && identical(rescoring$status, "ready")) {
    rescoring_dir <- rescoring$directory
    if (!identical(rescoring_dir, "results/rescoring")) stop("Expected rescoring results in `results/rescoring`.", call. = FALSE)
    native <- file.path(rescoring_dir, paste0(c("optimal_models", "model_summary", "qualified_features", "qualified_dyads"), ".parquet"))
    if (!all(file.exists(file.path(run_dir, native)))) stop("The manifest lists rescoring results, but their files are missing.", call. = FALSE)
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
  # Update paths in the exported manifests; keep the original run records.
  data_manifest$artifacts$amRml_input$directory <- "."
  data_manifest$artifacts$amRml_input$metadata_parquet <- metadata_name
  if (profile == "minimal") {
    data_manifest$artifacts$amRml_input$status <- "not_ready"
    data_manifest$artifacts$amRml_input$reason <- "This export is for amRviz. Use the original data ORB for modeling."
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
  }
  distribution <- list(profile = profile, importance_top_n_per_task = if (profile == "minimal") 100L else NULL,
                       can_resume = FALSE, can_rescore = profile == "full")
  manifest$distribution <- data_manifest$distribution <- distribution
  write_json <- function(x, path) jsonlite::write_json(x, path, pretty = TRUE, auto_unbox = TRUE, null = "null")
  write_json(data_manifest, file.path(staging, data_name))
  write_json(manifest, file.path(exported_run, "manifest.json"))
  writeLines(c(paste("amR ORB export:", profile),
    "Use this folder as amRviz's results_root. Keep it together when moving or sharing it.",
    "Original manifests: provenance/. File list: EXPORT.json.",
    if (profile == "minimal") "Includes the top 100 features per task. Use the original data and results for modeling or rescoring."
    else "Includes the original data files and full model results."), file.path(staging, "README.txt"))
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
    if (!file.rename(out_dir, backup)) stop("Could not back up the previous export.", call. = FALSE)
  }
  if (!file.rename(staging, out_dir)) {
    if (!is.null(backup)) file.rename(backup, out_dir)
    stop("Could not write the export folder.", call. = FALSE)
  }
  if (!is.null(backup)) unlink(backup, recursive = TRUE)
  invisible(out_dir)
}
