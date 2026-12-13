# Build data/ from a small synthetic dataset instead of the real one, with the
# same script as the real data. The reports then run end to end on data that is
# known to be made up, for example to test a change.
#
# Run from the project root, inside the Nix shell:
#   Rscript data-raw/make_synthetic.R
#
# This replaces data/dataset.rds. Nothing is lost: run data-raw/make_data.R to
# build the real data again. The seed makes every run build the same data.

if (!file.exists("DESCRIPTION")) {
  stop("run this script from the project root (the folder with DESCRIPTION)",
       call. = FALSE)
}

suppressPackageStartupMessages(library(TreeSummarizedExperiment))

set.seed(1)
n_samples <- 60
n_taxa <- 40

samples <- data.frame(
  Age = rep(c("Adult", "Elderly", "Middle_age"), length.out = n_samples),
  Diet = rep(c("Mixed", "Veg"), each = n_samples / 2),
  row.names = sprintf("s%02d", seq_len(n_samples))
)

# Negative binomial counts with taxa in rows. Middle_age samples are dominated
# by the first five taxa, so their Shannon index is lower.
mu <- matrix(20, nrow = n_taxa, ncol = n_samples)
mu[1:5, samples$Age == "Middle_age"] <- 400
counts <- matrix(
  rnbinom(n_taxa * n_samples, mu = mu, size = 0.5),
  nrow = n_taxa,
  dimnames = list(sprintf("taxon%02d", seq_len(n_taxa)), rownames(samples))
)

synthetic_tse <- TreeSummarizedExperiment(
  assays = list(counts = counts),
  colData = samples
)

source("data-raw/make_data.R")
