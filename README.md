# alt-bayes

*WIP*

Demonstrating probabilistic alternatives to group comparisons through the lens of microbiome research.


## Motivation

Frequentist methods are widespread and commonly used across fields when comparing groups.
Probabilistic and Bayesian methods have features that make them attractive alternatives.
However, their widespread adoption is lacking. Bringing awareness to their strengths and
interpretation lays the foundation for wider adoption within the field of microbiome research.

## Usage

`bayes_compare()` compares a continuous outcome, such as the Shannon index,
between two or more groups. It fits a robust Bayesian model (Student-t, with
its own mean and sd for each group) with brms and reports every pairwise
difference with a credible interval, the probability of its direction and the
probability that it is negligible. With three or more groups the group means
are partially pooled (`pooling = "auto"`): they shrink toward each other
unless the data set them clearly apart, which takes the place of a correction
for multiple comparisons.

```r
pkgload::load_all()                       # from the project root

res <- bayes_compare(df, outcome = "shannon", group = "Age", seed = 1)
res                                       # groups, contrasts, diagnostics
plot(res)                                 # posterior of the group means
plot(res, type = "contrasts")             # posterior of the differences
plot(res, type = "ppc")                   # posterior predictive check
report_text(res)                          # one sentence per contrast
report_methods(res)                       # methods paragraph
report_table(res)                         # table for a report or paper
```

`x` can also be a `SummarizedExperiment` or `TreeSummarizedExperiment`, whose
`colData` is used. The first call in an R session compiles the Stan model
(about a minute; the models with and without pooling are compiled separately);
later calls reuse it and take about a second.

## Reports

| Report | Compares | Classical counterpart |
|---|---|---|
| [Two groups](analysis/two_group_alt-bayes.md) ([source](analysis/two_group_alt-bayes.qmd)) | Shannon index by diet | Welch t-test |
| [Multiple groups](analysis/multi_group_alt-bayes.md) ([source](analysis/multi_group_alt-bayes.qmd)) | Shannon index by age group | ANOVA, Kruskal-Wallis and post-hoc tests |
| [Reporting standard](analysis/reporting.md) ([source](analysis/reporting.qmd)) | What to report, the defaults, and how to word results | |
| [Validation](analysis/validation.md) ([source](analysis/validation.qmd)) | False positives, power and coverage on simulated data | Welch, Tukey, Games-Howell, Dunn |

## Layout

This repository is a research compendium
([Marwick, Boettiger & Mullen 2018](https://doi.org/10.1080/00031305.2017.1375986)):
an analysis project laid out like an R package, with a pinned software environment.

```
.
├── DESCRIPTION          metadata and the R packages used
├── default.nix          pinned environment: R, the R packages and Quarto
├── shell.nix, .envrc    entry points for nix-shell and direnv
├── container.nix        container image with the same software
├── data-raw/            scripts that build data/
├── data/                analysis-ready data (not tracked, rebuilt by data-raw/)
├── R/  man/  NAMESPACE  bayes_compare() and its methods, plots and reports;
│                        the classical tests and simulation of the validation
├── tests/testthat/      tests for the functions in R/
├── _targets.R           the validation study as a {targets} pipeline
├── _targets.yaml        where the pipeline keeps its results (_targets/, not tracked)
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
nothing to download. See `data-raw/README.md`. The validation study simulates
its own data.

## Running

From the project root:

```sh
nix-shell --run "Rscript data-raw/make_data.R"              # build data/
nix-shell --run "Rscript -e 'testthat::test_local()'"       # run the tests
nix-shell --run "Rscript -e 'targets::tar_make()'"          # run the validation study
nix-shell --run "quarto render analysis/two_group_alt-bayes.qmd"
nix-shell --run "quarto render analysis/multi_group_alt-bayes.qmd"
nix-shell --run "quarto render analysis/reporting.qmd"
nix-shell --run "quarto render analysis/validation.qmd"     # after tar_make()
```

Each render writes a `.md` version, which is tracked and read on GitHub, and a
self-contained `.html` version, which is not tracked. Add `--to html` or `--to gfm`
to render only one of them.

The validation study fits about 5600 models. Each worker compiles the two Stan
models once (about a minute and 1-2 GB of memory each) and then fits a model
in about half a second without pooling and 2-8 seconds with it; with 4
workers the study takes about an hour. Set the number of workers with
`COMPENDIUM_WORKERS` (default: half of the cores), and lower it on a machine
with little memory. `ALTBAYES_SIM_REPS=10` runs a quick check with 10
replicates per scenario instead of 200.

The models use a fixed seed, but posterior summaries can still differ slightly
between platforms.

## Licence

The code is released under the MIT licence (see `LICENSE.md`). Text and figures
are under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/) unless stated
otherwise. The example data is distributed with mia under its own terms.
