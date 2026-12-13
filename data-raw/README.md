# data-raw

Scripts that build the analysis-ready data in `data/`.

- There are no raw files to download: the input is the example dataset
  `peerj13075` that ships with the Bioconductor package
  [mia](https://bioconductor.org/packages/mia/). Its version is fixed by the
  nixpkgs pin in `default.nix`.
- `make_data.R` computes the Shannon index with `mia::addAlpha()` and writes the
  sample metadata plus `shannon` to `data/dataset.rds`.
- `make_synthetic.R` builds a seeded synthetic dataset of the same shape and runs
  it through `make_data.R`. It replaces `data/dataset.rds`; run `make_data.R` to
  get the real data back.
- Data files are **never tracked by git** (see `.gitignore`), only the scripts
  and this README.

Run from the project root, inside the Nix shell:

```sh
Rscript data-raw/make_data.R        # the real example data
Rscript data-raw/make_synthetic.R   # synthetic data for a test run
```

## Raw inputs

| Input | Source | Access |
|-------|--------|--------|
| `peerj13075` | `data("peerj13075", package = "mia")`; documented in `?mia::peerj13075` | public, part of the package |
