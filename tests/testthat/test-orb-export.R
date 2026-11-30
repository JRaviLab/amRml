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
    runs = list(list(status = "success")))
  jsonlite::write_json(manifest, file.path(run, "manifest.json"), auto_unbox = TRUE)
  list(run = run, orb = orb_dir, importance = importance, tasks = tasks)
}

test_that("minimal exports keep the top 100 features and leave original results unchanged", {
  f <- fxExportRun()
  data_before <- fxOrbState(f$orb)
  original_manifest <- readLines(file.path(f$run, "manifest.json"))
  out <- exportORB(f$run)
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
  expect_identical(Sys.readlink(file.path(exported_run, "results/importance.parquet")), "")
  marker <- jsonlite::read_json(file.path(out, "EXPORT.json"))
  expect_identical(marker$profile, "minimal")
  for (file in marker$files) expect_equal(unname(file.info(file.path(out, file$path))$size), file$size_bytes)
  expect_error(readORB(out), class = "amrml_orb_no_usable_manifest")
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
  expect_true(file.exists(file.path(moved, "provenance/amRml-manifest.original.json")))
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
  local_mocked_bindings(.tuningGrid = fxSmallGrid, .registerManifest = function(path) path)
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
})

test_that("export options can change without refitting", {
  local_mocked_bindings(.tuningGrid = fxSmallGrid, .registerManifest = function(path) path)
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
