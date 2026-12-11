test_that("amRml source provenance captures the checkout commit and dirty status", {
  git <- Sys.which("git")
  skip_if(!nzchar(git), "Git is unavailable")
  checkout <- withr::local_tempdir(pattern = "amRml checkout ")
  run_git <- function(args, ...) {
    system2(git, c("-C", shQuote(checkout), args), ...)
  }
  expect_identical(run_git(c("init", "--quiet")), 0L)
  track <- file.path(checkout, "DESCRIPTION")
  writeLines("Package: amRml", track)
  expect_identical(run_git(c("add", "DESCRIPTION")), 0L)
  expect_identical(run_git(c(
    "-c", "user.name=amRml-test", "-c", "user.email=test@example.invalid",
    "-c", "commit.gpgsign=false", "commit", "-qm", "fixture"
  )), 0L)
  commit <- run_git(c("rev-parse", "HEAD"), stdout = TRUE)
  expect_identical(.manifestAmRmlSource(checkout), list(type = "checkout", commit = commit, dirty = FALSE))
  writeLines(c("Package: amRml", "Version: 0.0.1"), track)
  expect_identical(.manifestAmRmlSource(checkout), list(type = "checkout", commit = commit, dirty = TRUE))
})

test_that("installed amRml source comes from the installed package metadata", {
  lib <- withr::local_tempdir()
  package_path <- file.path(lib, "amRml")
  dir.create(file.path(package_path, "Meta"), recursive = TRUE)
  metadata_path <- file.path(package_path, "Meta", "package.rds")
  write_metadata <- function(...) {
    saveRDS(list(DESCRIPTION = c(Package = "amRml", Version = "0.0.1", ...)), metadata_path)
  }
  local_mocked_bindings(.manifestGitInfo = function(...) stop("unexpected Git probe"))

  remote_sha <- strrep("a", 40L)
  github_sha <- strrep("b", 40L)
  write_metadata(RemoteSha = remote_sha, GithubSHA1 = github_sha)
  expect_identical(.manifestAmRmlSource(package_path), list(type = "installed", build_sha = remote_sha))
  write_metadata(GithubSHA1 = github_sha)
  expect_identical(.manifestAmRmlSource(package_path), list(type = "installed", build_sha = github_sha))
  write_metadata()
  expect_identical(.manifestAmRmlSource(package_path), list(type = "installed", build_sha = NA_character_))
})

test_that("amRml source is added when starting and resuming schema 1 manifests", {
  out_dir <- withr::local_tempdir()
  source <- list(type = "checkout", commit = strrep("a", 40L), dirty = TRUE)
  local_mocked_bindings(.manifestAmRmlSource = function() source)

  path <- .manifestStart(out_dir, list(dataset_id = "fixture"), list())
  manifest <- jsonlite::read_json(path)
  expect_identical(manifest$runs[[1L]]$amRml_source, source)
  manifest$runs[[1L]]$amRml_source <- NULL
  manifest$runs[[1L]]$status <- "success"
  manifest$artifacts$fixture <- list(status = "ready")
  .manifestWrite(manifest, path)

  .manifestStart(out_dir, NULL, list(), resume = TRUE)
  resumed <- jsonlite::read_json(path)
  expect_identical(resumed$schema_version, 1L)
  expect_identical(resumed$artifacts, manifest$artifacts)
  expect_identical(resumed$runs[[1L]], manifest$runs[[1L]])
  expect_identical(resumed$runs[[2L]]$amRml_source, source)
})
