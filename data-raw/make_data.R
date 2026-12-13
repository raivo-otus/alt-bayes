# Build the analysis-ready data from the example dataset shipped with mia.
#
#   mia::peerj13075 (pinned in default.nix)  ->  this script  ->  data/dataset.rds
#
# Run from the project root, inside the Nix shell:
#   Rscript data-raw/make_data.R
#
# This is the one place where the data is constructed. Notebooks start from
# data/ and never repeat these steps, so treat data/ as read-only output of
# this script.
#
# data-raw/make_synthetic.R sources this script with its own `synthetic_tse`,
# so synthetic data goes through the same construction.

if (!file.exists("DESCRIPTION")) {
  stop("run this script from the project root (the folder with DESCRIPTION)",
       call. = FALSE)
}

suppressPackageStartupMessages(library(mia))

if (exists("synthetic_tse")) {
  tse <- synthetic_tse
} else {
  data("peerj13075", package = "mia")
  tse <- peerj13075
}

# Shannon index per sample, from the raw counts.
tse <- addAlpha(
  tse,
  assay.type = "counts",
  index = "shannon"
)

# One row per sample: the sample metadata plus the column `shannon`.
dataset <- as.data.frame(SummarizedExperiment::colData(tse))
stopifnot(
  all(c("Age", "Diet", "shannon") %in% names(dataset)),
  !anyNA(dataset[c("Age", "Diet", "shannon")])
)

dir.create("data", showWarnings = FALSE)
saveRDS(dataset, "data/dataset.rds")
message("wrote data/dataset.rds (", nrow(dataset), " samples, ",
        if (exists("synthetic_tse")) "SYNTHETIC" else "mia::peerj13075", ")")
