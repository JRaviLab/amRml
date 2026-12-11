# Prepare CRAP evidence from the source run's rescoring tables.
.exportCrapEvidence <- function(run_dir, orb, source_db, rescoring, exported_run) {
  if (!identical(rescoring$status, "ready")) return(NULL)

  paths <- .runPaths(run_dir)
  ready <- c(paths$crap_ready_performance, paths$crap_ready_importance)
  profile_path <- file.path(paths$rescoring, "parameters.json")
  min_seeds <- rescoring$min_paired_seeds
  # Some runs have no saved CRAP evidence.
  if (!all(file.exists(c(ready, profile_path))) || is.null(min_seeds)) return(NULL)
  profile <- jsonlite::read_json(profile_path)$parameters
  if (is.null(profile)) return(NULL)

  fit <- list(tasks = arrow::read_parquet(paths$tasks),
              built = list(matrices = arrow::read_parquet(paths$matrices)))
  scopes <- .rescoreScopes(fit, min_seeds)
  if (!nrow(scopes)) return(NULL)
  allowed <- .rescoreRepresentations(fit, scopes)
  scope <- c("species", "drug_label", "drug_or_class", "feature_type", "feature_subtype")
  seed_key <- c(scope, "seed")
  performance <- arrow::read_parquet(ready[[1L]]) |>
    dplyr::filter(!.data$shuffled) |>
    dplyr::semi_join(allowed, by = scope[-1L])
  if (anyDuplicated(performance[seed_key])) {
    stop("Duplicate CRAP performance rows for a fitted seed.", call. = FALSE)
  }
  fitted <- performance |>
    dplyr::group_by(dplyr::across(dplyr::all_of(scope))) |>
    dplyr::summarise(n_fitted_seeds = dplyr::n_distinct(.data$seed), .groups = "drop")
  models <- arrow::read_parquet(file.path(paths$rescoring, "optimal_models.parquet")) |>
    dplyr::filter(.data$is_qualified) |>
    dplyr::select(dplyr::all_of(seed_key))
  prefixes <- c(AMRFinder = "amr", COG = "cog", DefenseCas = "defense", Pfam = "pfam")
  scored <- arrow::read_parquet(ready[[2L]]) |>
    dplyr::filter(!.data$shuffled, !.data$feature_type %in% profile$exclude_feature_types,
                  is.finite(.data$contribution), is.finite(.data$rank_score)) |>
    dplyr::semi_join(if (profile$filter_model) models else performance, by = seed_key) |>
    dplyr::transmute(
      dplyr::across(dplyr::all_of(seed_key)),
      variable = .data$variable_clean, sign = .data$Sign, .data$contribution,
      .data$rank, .data$rank_score, .data$cum_contrib,
      in_core = profile$core_contribution_threshold > 0 &
        .data$cum_contrib - .data$contribution < profile$core_contribution_threshold,
      feature = paste(dplyr::coalesce(unname(prefixes[.data$feature_type]), .data$feature_type),
                      .data$variable, sep = ":")
    ) |>
    dplyr::left_join(fitted, by = scope, relationship = "many-to-one")
  if (!nrow(scored)) return(NULL)
  if (anyDuplicated(scored[c(seed_key, "variable")])) {
    stop("Duplicate CRAP importance rows for a feature and seed.", call. = FALSE)
  }
  # Keep links for features in the core of any eligible seed.
  keys <- scored |>
    dplyr::filter(.data$in_core) |>
    dplyr::distinct(.data$feature)
  out <- file.path(exported_run, rescoring$directory)
  .writeParquet(scored, file.path(out, "feature-seeds.parquet"))
  .exportCrapDyadLinks(orb, source_db, keys, file.path(out, "feature-dyad.parquet"))
  list(status = "ready", schema_version = 1L)
}

.exportCrapDyadLinks <- function(orb, source_db, keys, path) {
  if (!nrow(keys)) {
    .writeParquet(tibble::tibble(feature = character(), dyad = character()), path)
    return(invisible(path))
  }
  # Resolve the dyad view's Parquet paths from the source ORB.
  previous <- setwd(orb)
  on.exit(setwd(previous), add = TRUE)
  if (!rlang::is_string(source_db) || !nzchar(source_db)) {
    stop("CRAP evidence requires the source ORB's Parquet-backed DuckDB.", call. = FALSE)
  }
  database <- basename(chartr("\\", "/", source_db))
  con <- DBI::dbConnect(duckdb::duckdb(), dbdir = database, read_only = TRUE)
  on.exit(DBI::dbDisconnect(con, shutdown = TRUE), add = TRUE, after = FALSE)
  temporary <- tempfile("crap-dyad-join-", tmpdir = dirname(path))
  dir.create(temporary)
  on.exit(unlink(temporary, recursive = TRUE), add = TRUE)
  DBI::dbExecute(con, "SET memory_limit = '2GB'")
  DBI::dbExecute(con, paste("SET temp_directory =", DBI::dbQuoteString(con, temporary)))
  duckdb::duckdb_register(con, "crap_feature_keys", keys)
  DBI::dbExecute(con, paste0(
    "COPY (SELECT DISTINCT mapping.feature, mapping.dyad FROM dyad_feature AS mapping",
    " INNER JOIN crap_feature_keys AS keys ON mapping.feature = keys.feature) TO ",
    DBI::dbQuoteString(con, path), " (FORMAT PARQUET, COMPRESSION ZSTD)"
  ))
  invisible(path)
}
