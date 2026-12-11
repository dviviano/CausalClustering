# From the package root, with this version of CausalClustering installed:
# Rscript --vanilla tools/check-four-applications.R ../five_applications
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 1L) stop("Supply the path to the five_applications folder.")
apps <- normalizePath(args[1L], mustWork = TRUE)

check_paper <- function(apps) {
  library(CausalClustering)
  package_lib <- dirname(find.package("CausalClustering"))
  original <- file.path(apps, "December2026", "v4_greedy")
  release <- file.path(original, "December2026_v4_greedy_replication.zip")
  work <- tempfile("check-four-applications-")
  dir.create(work)
  before <- getwd()
  on.exit({setwd(before); unlink(work, recursive = TRUE)}, add = TRUE)
  utils::unzip(release, exdir = work)
  repo <- file.path(work, "v4_greedy_replication", "five_applications", "December2026", "v4_greedy")
  setwd(repo)
  # In this private copy, delegate the original post-rounding step to the
  # installed package. The original study scripts supply the raw labels and
  # pool components (or split China into regions) before calling it.
  writeLines(c(
    "greedy_refine <- function(W, labels, xi) {",
    "  fit <- CausalClustering::refine_causal_clustering_greedy(W, labels, xi)",
    "  list(labels = fit$clusters, trace = fit$trace)",
    "}"
  ), "greedy.R")
  status <- system2("sh", c("replicate.sh", "package-results"),
                    env = paste0("R_LIBS=", shQuote(paste(unique(c(package_lib, .libPaths())),
                                                        collapse = .Platform$path.sep))))
  stopifnot(status == 0L)
  reference <- file.path(original, "output")
  fresh <- "package-results"
  files <- list.files(reference, pattern = "[.]csv$", recursive = TRUE)
  files <- setdiff(files, "fit/timing.csv")
  compare <- function(a, b) {
    if (unname(tools::md5sum(a)) != unname(tools::md5sum(b))) {
      stop("Results differ in ", b, call. = FALSE)
    }
  }
  stopifnot(length(files) == 17L)
  for (name in files) compare(file.path(reference, name), file.path(fresh, name))
  published <- file.path(dirname(apps), "paper_causal_clustering_Dec2026", "applications", "v4")
  for (name in c("empirical_rows.tex", "mse_rows.tex", "dm_rows.tex")) {
    compare(file.path(reference, "render", name), file.path(fresh, "render", name))
    compare(file.path(published, name), file.path(fresh, "render", name))
  }
  # PDF creation dates vary across runs. Compare the plotted pixels.
  raster <- function(pdf, dest) {
    status <- system2("gs", c("-q", "-dSAFER", "-dBATCH", "-dNOPAUSE", "-sDEVICE=png16m",
                              "-r150", "-dTextAlphaBits=4", "-dGraphicsAlphaBits=4",
                              shQuote(paste0("-sOutputFile=", dest)), shQuote(pdf)))
    stopifnot(status == 0L, file.exists(dest))
    dest
  }
  for (name in c("designs.pdf", "risk_comparisons.pdf", "risk_sensitivity.pdf")) {
    a <- raster(file.path(fresh, "render", name), file.path(work, "actual.png"))
    b <- raster(file.path(published, name), file.path(work, "published.png"))
    compare(a, b)
  }
  current <- readRDS(file.path(fresh, "fit", "partitions.rds"))
  expected <- readRDS(file.path(reference, "fit", "partitions.rds"))
  stopifnot(length(current) == 50L, length(expected) == length(current))
  for (i in seq_along(current)) {
    stopifnot(identical(current[[i]]$labels, expected[[i]]$labels),
              identical(current[[i]]$initial, expected[[i]]$initial))
  }
  print(utils::read.csv(file.path(fresh, "empirical", "table4.csv"))[c("study", "xi", "K", "causal", "Gamma")],
        row.names = FALSE)
  cat("All 1,500 partitions, 17 numerical CSVs, three table files and three figures match.\n")
}
check_paper(apps)
