# alt-bayes

*WIP*

Demonstrating probabilistic alternatives to group comparisons through the lens of microbiome research.


## Motivation

Frequentist methods are widespread and commonly used across fields when comparing groups.
Probabilistic and Bayesian methods have features that make them attractive alternatives. 
However, their widespread adoption is lacking. Bringing awareness to their strengths and 
interpretation lays the foundation for wider adoption within the field of microbiome research.

## Reports

| Report | Compares | Classical counterpart |
|---|---|---|
| [Two groups](analysis/two_group_alt-bayes.md) ([source](analysis/two_group_alt-bayes.qmd)) | Shannon index by diet | Welch t-test |
| [Multiple groups](analysis/multi_group_alt-bayes.md) ([source](analysis/multi_group_alt-bayes.qmd)) | Shannon index by age group | ANOVA, Kruskal-Wallis and post-hoc tests |

## Layout

This repository is a research compendium
([Marwick, Boettiger & Mullen 2018](https://doi.org/10.1080/00031305.2017.1375986)):
an analysis project laid out like an R package, with a pinned software environment.

```
.
├── DESCRIPTION          metadata and the R packages used
├── default.nix          pinned environment: R, the R packages and Quarto
├── shell.nix, .envrc    entry points for nix-shell and direnv
├── data-raw/            scripts that build data/
├── data/                analysis-ready data (not tracked, rebuilt by data-raw/)
├── R/  man/  NAMESPACE  effect size functions used by the reports
├── tests/testthat/      tests for the functions in R/
└── analysis/            Quarto reports (.qmd) and their rendered versions (.md)
```

## Environment

Every tool comes from a pinned [Nix](https://nixos.org/download/) environment
defined in `default.nix`. With Nix installed, from the project root:

```sh
nix-shell                     # interactive shell with everything installed
nix-shell --run "<command>"   # or run a single command in it
```

The first run downloads about 1 GiB and may compile R packages that are not in
the binary cache. With [direnv](https://direnv.net/), run `direnv allow` once and
the environment loads whenever you `cd` into the folder.

To add an R package, list it in `DESCRIPTION` (under `Imports` if code in `R/`
uses it, otherwise under `Suggests`) **and** in `rpkgs` in `default.nix`, then
re-enter the shell. Do not install packages from R.

## Data

The reports use `peerj13075`, a public example dataset that ships with the
Bioconductor package [mia](https://bioconductor.org/packages/mia/), so there is
nothing to download. See `data-raw/README.md`.

## Running

From the project root:

```sh
nix-shell --run "Rscript data-raw/make_data.R"              # build data/
nix-shell --run "Rscript -e 'testthat::test_local()'"       # run the tests
nix-shell --run "quarto render analysis/two_group_alt-bayes.qmd"
nix-shell --run "quarto render analysis/multi_group_alt-bayes.qmd"
```

Each render writes a `.md` version, which is tracked and read on GitHub, and a
self-contained `.html` version, which is not tracked. Add `--to html` or `--to gfm`
to render only one of them.

Each report compiles and samples Stan models, once per format, which takes a few
minutes in total. The models use a fixed seed, but posterior summaries can still differ slightly
between platforms.

## Licence

The code is released under the MIT licence (see `LICENSE.md`). Text and figures
are under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/) unless stated
otherwise. The example data is distributed with mia under its own terms.
