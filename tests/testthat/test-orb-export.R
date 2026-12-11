# Small completed run for export tests.
fxExportRun <- function(env = parent.frame()) {
  orb_dir <- fxOrb(env = env)
  orb <- readORB(orb_dir)
  run <- file.path(withr::local_tempdir(.local_envir = env), "complete")
  dir.create(file.path(run, "metadata"), recursive = TRUE)
  dir.create(file.path(run, "results/rescoring"), recursive = TRUE)
  tasks <- tibble::tibble(task_id = c("real", "shuffled", "mdr", "failed"),
                         matrix_id = c("a", "a", "b", "b"), labels = c("real", "shuffled", "real", "real"),
                         seed = c(123L, 123L, 456L, 789L), status = c(rep("fitted", 3), "failed"),
                         message = c(NA, NA, NA, "test failure"))
  importance <- tibble::tibble(task_id = rep(tasks$task_id[1:3], each = 120),
                              species = "Tst", label = NA_character_,
                              Variable = rep(sprintf("f%03d", 1:120), 3),
                              Importance = rep(c(rep(2, 90), rep(-1, 30)), 3), Sign = "POS")
  tables <- list("metadata/matrices" = tibble::tibble(matrix_id = c("a", "b"), mode_id = c("vanilla", "mdr")),
                 "metadata/eligibility" = tibble::tibble(eligible = TRUE),
                 "results/tasks" = tasks, "results/importance" = importance,
                 "results/performance" = tibble::tibble(task_id = tasks$task_id[1:3], mcc = 0.8),
                 "results/predictions" = tibble::tibble(task_id = "real", truth = "Resistant"),
                 "results/notes" = tibble::tibble(note = "example note"))
  for (name in names(tables)) arrow::write_parquet(tables[[name]], file.path(run, paste0(name, ".parquet")))
  for (name in c("optimal_models", "model_summary", "qualified_features", "qualified_dyads"))
    arrow::write_parquet(tibble::tibble(value = 1L), file.path(run, "results/rescoring", paste0(name, ".parquet")))
  jsonlite::write_json(list(min_paired_seeds = 3L), file.path(run, "results/rescoring/parameters.json"))
  dir.create(file.path(run, "state"))
  writeLines("internal state", file.path(run, "state/workflow.rds"))
  manifest <- list(schema_version = 1L, manifest_type = "amR_ml", manifest_id = "test-model-run", dataset_id = orb$dataset_id,
    dataset = list(input_orb = list(directory = orb_dir, manifest = orb$manifest_path, producer_run_id = orb$producer_run_id)),
    artifacts = list(amRviz_input = list(status = "ready", directory = ".",
      metadata = list(matrices = "metadata/matrices.parquet", eligibility = "metadata/eligibility.parquet"),
      results = list(tasks = "results/tasks.parquet", performance = "results/performance.parquet", importance = "results/importance.parquet",
                     predictions = "results/predictions.parquet", notes = "results/notes.parquet")),
      feature_rescoring = list(status = "ready", directory = "results/rescoring")),
    runs = list(list(status = "success", events = list(
      list(message = "3 of 4 models complete.", details = list(n_completed = 3L)),
      list(message = "Modeling workflow complete.", details = list(n_failed = 1L))
    ))))
  jsonlite::write_json(manifest, file.path(run, "manifest.json"), auto_unbox = TRUE)
  list(run = run, orb = orb_dir, importance = importance, tasks = tasks)
}

test_that("minimal exports keep the top 100 features and leave original results unchanged", {
  f <- fxExportRun()
  data_before <- fxOrbState(f$orb)
  original_manifest <- readLines(file.path(f$run, "manifest.json"))
  out <- exportORB(f$run)
  expect_identical(out, file.path(dirname(normalizePath(f$orb)),
                                  paste0(basename(f$orb), "-exports"), basename(f$run)))
  exported_run <- file.path(out, "amRml", basename(f$run))
  kept <- arrow::read_parquet(file.path(exported_run, "results/importance.parquet"))
  expect_equal(table(kept$task_id), table(rep(f$tasks$task_id[1:3], each = 100)))
  expect_identical(kept$Variable[kept$task_id == "real"], sprintf("f%03d", 1:100))
  expect_equal(arrow::read_parquet(file.path(exported_run, "results/tasks.parquet")), f$tasks)
  expect_equal(arrow::read_parquet(file.path(f$run, "results/importance.parquet")), f$importance)
  expect_identical(readLines(file.path(f$run, "manifest.json")), original_manifest)
  expect_equal(fxOrbState(f$orb), data_before)
  expect_false(file.exists(file.path(out, "gene_count.parquet")))
  expect_false(dir.exists(file.path(exported_run, "state")))
  expect_false(file.exists(file.path(exported_run, "results/predictions.parquet")))
  expect_true(file.exists(file.path(exported_run, "results/rescoring/qualified_features.parquet")))
  expect_false(file.exists(file.path(exported_run, "results/crap-live/current.json")))
  expect_identical(Sys.readlink(file.path(exported_run, "results/importance.parquet")), "")
  marker <- jsonlite::read_json(file.path(out, "EXPORT.json"))
  expect_identical(marker$profile, "minimal")
  for (file in marker$files) expect_equal(unname(file.info(file.path(out, file$path))$size), file$size_bytes)
  expect_error(readORB(out), class = "amrml_orb_no_usable_manifest")
})

fxExportCrapRun <- function(env = parent.frame()) {
  f <- fxExportRun(env)
  paths <- .runPaths(f$run)
  fit <- tibble::tibble(matrix_id = "a", mode_id = "vanilla", unit = "drug",
                        target = "AMP", train_group = NA_character_, test_group = NA_character_,
                        feature_type = "gene", encoding = "binary")
  tasks <- tibble::tibble(task_id = paste0("pair", 1:6), matrix_id = "a",
                          labels = rep(c("real", "shuffled"), each = 3),
                          seed = rep(1:3, 2), status = "fitted")
  ready <- tibble::tibble(species = "Tst", drug_label = "drug", drug_or_class = "AMP",
                          feature_type = "gene", feature_subtype = "binary",
                          seed = tasks$seed, shuffled = tasks$labels == "shuffled",
                          mcc = c(0.8, 0.8, 0.4, 0.1, 0.5, 0.35),
                          mcc_diff = c(0.7, 0.3, 0.05, NA_real_, NA_real_, NA_real_))
  importance <- dplyr::filter(ready, !.data$shuffled) |>
    tidyr::crossing(variable_clean = c("core", "tail")) |>
    dplyr::mutate(Sign = "POS", contribution = 0.05, rank = ifelse(.data$variable_clean == "core", 1, 250),
                  rank_score = 1, cum_contrib = ifelse(.data$variable_clean == "core", 0.05, 1))
  .writeParquet(fit, paths$matrices)
  .writeParquet(tasks, paths$tasks)
  models <- ready[!ready$shuffled, c("species", "drug_label", "drug_or_class",
                                    "feature_type", "feature_subtype", "seed")]
  models$is_qualified <- c(TRUE, TRUE, FALSE)
  .writeParquet(models, file.path(paths$rescoring, "optimal_models.parquet"))
  .writeParquet(ready, paths$crap_ready_performance)
  .writeParquet(importance, paths$crap_ready_importance)
  jsonlite::write_json(
    list(parameters = list(MCC_threshold = 0.5, compare_to_shuffled = TRUE,
                           filter_model = TRUE, core_contribution_threshold = 0.9,
                           seed_ratio_threshold = 1)),
    file.path(paths$rescoring, "parameters.json"), auto_unbox = TRUE
  )
  manifest <- jsonlite::read_json(paths$manifest)
  manifest$artifacts$feature_rescoring$min_paired_seeds <- 3L
  jsonlite::write_json(manifest, paths$manifest, auto_unbox = TRUE)

  .writeParquet(tibble::tibble(feature = c("gene:core", "gene:core", "gene:tail"),
                             dyad = c("protein|core", "protein|core", "protein|tail")),
                file.path(f$orb, "fixture-links.parquet"))
  db <- file.path(f$orb, "Tst_parquet.duckdb")
  unlink(db)
  con <- DBI::dbConnect(duckdb::duckdb(), dbdir = db)
  withr::with_dir(f$orb, DBI::dbExecute(
    con, "CREATE VIEW dyad_feature AS SELECT * FROM read_parquet('fixture-links.parquet')"
  ))
  DBI::dbDisconnect(con, shutdown = TRUE)
  fxRecordSizes(f$orb)
  f
}

test_that("both ORB profiles prepare portable CRAP evidence from the original run", {
  f <- fxExportCrapRun()
  source_before <- fxOrbState(f$run)
  orb_before <- fxOrbState(f$orb)
  out_root <- withr::local_tempdir()
  for (profile in c("minimal", "full")) {
    out <- exportORB(f$run, out_dir = file.path(out_root, profile), profile = profile)
    run <- file.path(out, "amRml", basename(f$run))
    manifest <- jsonlite::read_json(file.path(run, "manifest.json"))
    rescoring <- manifest$artifacts$feature_rescoring
    expect_identical(rescoring$live$status, "ready")
    expect_identical(rescoring$live$schema_version, 1L)
    base <- file.path(run, rescoring$directory)
    expect_false(dir.exists(file.path(run, "results/crap-live")))
    seeds <- arrow::read_parquet(file.path(base, "feature-seeds.parquet"))
    expect_equal(sort(unique(seeds$seed)), 1:2)
    expect_equal(unique(seeds$n_fitted_seeds), 3L)
    expect_true(250 %in% seeds$rank)
    expect_false(any(file.exists(file.path(base, c("feature-summary.parquet", "models.parquet", "profile.json")))))
    links <- arrow::read_parquet(file.path(base, "feature-dyad.parquet"))
    expect_equal(links, tibble::tibble(feature = "gene:core", dyad = "protein|core"))
    expect_identical(jsonlite::read_json(file.path(base, "parameters.json"))$parameters$MCC_threshold, 0.5)
    expect_identical(file.exists(file.path(out, "Tst_parquet.duckdb")), profile == "full")
    inventory <- jsonlite::read_json(file.path(out, "EXPORT.json"))$files
    expect_true(file.path("amRml", basename(f$run), rescoring$directory, "feature-seeds.parquet") %in%
                  vapply(inventory, function(x) x$path, character(1)))
  }
  expect_equal(fxOrbState(f$run), source_before)
  expect_equal(fxOrbState(f$orb), orb_before)
})

test_that("a failed CRAP evidence export preserves a previous distribution", {
  f <- fxExportCrapRun()
  out <- exportORB(f$run, out_dir = file.path(withr::local_tempdir(), "orb"))
  before <- fxOrbState(out)
  local_mocked_bindings(.exportCrapDyadLinks = function(...) stop("CRAP link query failed"))
  expect_error(exportORB(f$run, out, overwrite = TRUE), "CRAP link query failed")
  expect_equal(fxOrbState(out), before)
})

test_that("exported ORBs can be moved", {
  f <- fxExportRun()
  out <- exportORB(f$run)
  moved <- file.path(withr::local_tempdir(), "moved ORB with spaces")
  expect_true(file.rename(out, moved))
  run <- file.path(moved, "amRml", basename(f$run))
  ml <- jsonlite::read_json(file.path(run, "manifest.json"))
  data <- normalizePath(file.path(run, ml$dataset$input_orb$manifest), mustWork = TRUE)
  expect_identical(dirname(data), normalizePath(moved))
  expect_identical(normalizePath(file.path(run, ml$dataset$input_orb$directory)), normalizePath(moved))
  expect_identical(ml$artifacts$amRviz_input$source_orb_manifest, ml$dataset$input_orb$manifest)
  expect_identical(ml$distribution$profile, "minimal")
  expect_false(dir.exists(file.path(moved, "provenance")))
  expect_identical(ml$runs[[1L]]$events, list(
    list(message = "Modeling workflow complete.", details = list(n_failed = 1L))
  ))
})

test_that("full exports keep all model results and data files", {
  f <- fxExportRun()
  out <- exportORB(f$run, profile = "full")
  run <- file.path(out, "amRml", basename(f$run))
  expect_equal(arrow::read_parquet(file.path(run, "results/importance.parquet")), f$importance)
  expect_true(file.exists(file.path(run, "results/predictions.parquet")))
  expect_true(file.exists(file.path(run, "results/notes.parquet")))
  expect_true(file.exists(file.path(out, "gene_count.parquet")))
  expect_false(dir.exists(file.path(run, "state")))
  expect_identical(readORB(out)$dataset_id, "Tst")
  original <- jsonlite::read_json(file.path(out, "provenance/amRml-manifest.original.json"))
  expect_length(original$runs[[1L]]$events, 2L)
})

test_that("exports cannot replace original data or other folders", {
  f <- fxExportRun()
  for (path in c(f$orb, f$run, dirname(f$run), file.path(f$run, "results/overwrite")))
    expect_error(exportORB(f$run, out_dir = path, overwrite = TRUE), class = "amrml_invalid_argument")
  unrelated <- withr::local_tempdir()
  writeLines("keep me", file.path(unrelated, "user.txt"))
  expect_error(exportORB(f$run, out_dir = unrelated, overwrite = TRUE), class = "amrml_invalid_argument")
  expect_identical(readLines(file.path(unrelated, "user.txt")), "keep me")
})

test_that("failed exports leave existing results unchanged", {
  f <- fxExportRun()
  out <- exportORB(f$run)
  before <- fxOrbState(out)
  expect_error(exportORB(f$run), class = "amrml_invalid_argument")
  local_mocked_bindings(.exportOrbImportance = function(...) stop("export failed"))
  expect_error(exportORB(f$run, overwrite = TRUE), "export failed")
  expect_equal(fxOrbState(out), before)
  expect_equal(arrow::read_parquet(file.path(f$run, "results/importance.parquet")), f$importance)
})


test_that("array collection can retry a failed export without refitting", {
  local_mocked_bindings(.tuningGrid = fxSmallGrid)
  orb <- fxOrb(metadata = fxRows(20, 20), parquets = list(gene_count = fxSignalGenes(20, 20)))
  out <- file.path(withr::local_tempdir(), "run")
  plan <- suppressWarnings(runModelingWorkflow(
    orb_dir = orb, out_dir = out, model_types = "vanilla", seeds = 31L,
    min_genomes = 4, n_fold = 2, feature_types = "gene", rescore = FALSE,
    execution = "prepare", n_chunks = 2
  ))
  expect_false(dir.exists(file.path(out, "export")))
  for (id in seq_along(plan$chunks)) suppressWarnings(runTaskChunk(out, id))
  expect_false(dir.exists(file.path(out, "export")))
  # Plans saved without orb_export should still collect.
  snapshot <- file.path(out, "state/workflow.rds")
  saved <- readRDS(snapshot)
  saved$settings$orb_export <- NULL
  saveRDS(saved, snapshot)
  exporter <- exportORB
  local_mocked_bindings(exportORB = function(...) stop("export failed"))
  expect_error(collectTaskArray(out), "export failed")
  expect_true(file.exists(snapshot))
  local_mocked_bindings(exportORB = exporter, .fitModel = function(...) stop("must not refit"))
  fit <- collectTaskArray(out)
  expect_true(all(fit$tasks$status == "fitted"))
  expect_true(file.exists(file.path(fit$orb_export_path, "EXPORT.json")))
  expect_false(dir.exists(file.path(out, "state")))
  manifest <- jsonlite::read_json(file.path(out, "manifest.json"))
  expect_identical(manifest$artifacts$orb_export$profile, "minimal")
  expect_identical(manifest$artifacts$orb_export$directory, fit$orb_export_path)
  expect_identical(manifest$artifacts$orb_export$path_mode, "absolute")
})

test_that("export options can change without refitting", {
  local_mocked_bindings(.tuningGrid = fxSmallGrid)
  orb <- fxOrb(metadata = fxRows(20, 20), parquets = list(gene_count = fxSignalGenes(20, 20)))
  out <- file.path(withr::local_tempdir(), "run")
  args <- list(orb_dir = orb, out_dir = out, model_types = "vanilla", seeds = 31L,
               min_genomes = 4, n_fold = 2, feature_types = "gene", rescore = FALSE, save_state = TRUE)
  fit <- suppressWarnings(do.call(runModelingWorkflow, c(args, list(orb_export = "full"))))
  expect_identical(readORB(fit$orb_export_path)$dataset_id, "Tst")
  local_mocked_bindings(.fitModel = function(...) stop("must not refit"))
  resumed <- do.call(runModelingWorkflow, c(args, list(resume = TRUE, orb_export = "none")))
  expect_null(resumed$orb_export_path)
  expect_identical(resumed$performance, fit$performance)
})
