# The pipeline: the validation study of bayes_compare(). Run it from the
# project root, inside the Nix shell or the container image:
#   Rscript -e 'targets::tar_make()'
#
# It simulates data with known group means in each scenario of
# simulation_scenarios(), compares the groups with bayes_compare() (without
# pooling and, with 3 or more groups, with partial pooling) and with
# classical tests, and summarises false-positive rates, power and interval
# coverage. analysis/validation.qmd reads the results with
# targets::tar_read(). The study needs no data from data/.
#
# Each worker compiles the two Stan models once each (about a minute and 1-2
# GB of memory per model), then fits in about a second. On a machine with
# little memory, set COMPENDIUM_WORKERS to fewer workers.
#
# Targets are named for what they hold, each returns one object, and the work
# itself lives in documented, tested functions in R/.

library(targets)
library(tarchetypes)

# Number of parallel workers: COMPENDIUM_WORKERS if set (the hpc job scripts
# set it from the cores the job was given), otherwise half of this machine's
# cores (detectCores() can return NA). The count only decides how fast the
# pipeline runs, never what it computes: no target uses it, so it is not part
# of any target's hash and changing it never reruns anything.
workers <- Sys.getenv("COMPENDIUM_WORKERS")
workers <- if (nzchar(workers)) {
  suppressWarnings(as.integer(workers))
} else {
  max(1L, parallel::detectCores() %/% 2L, na.rm = TRUE)
}
if (is.na(workers) || workers < 1L) {
  stop("COMPENDIUM_WORKERS must be a whole number of at least 1", call. = FALSE)
}

tar_option_set(controller = crew::crew_controller_local(workers = workers))

# Load the functions in R/, the same ones the notebooks and tests use.
tar_source()

# Replicates per scenario: ALTBAYES_SIM_REPS if set (for example 10 for a
# quick check that the pipeline runs), otherwise 200. Changing it reruns the
# simulation. They run in batches of up to 10 targets per scenario.
reps <- suppressWarnings(as.integer(Sys.getenv("ALTBAYES_SIM_REPS", "200")))
if (is.na(reps) || reps < 1L) {
  stop("ALTBAYES_SIM_REPS must be a whole number of at least 1", call. = FALSE)
}
batches <- min(reps, 10L)

list(
  # One target per scenario and batch; each replicate gets its own seed.
  # Combined, one row per replicate, method and pair of groups.
  tar_map_rep(
    sim_results,
    command = simulate_replicate(k, n, n1, sd1, shift, dist, pattern),
    values = simulation_scenarios(),
    names = scenario,
    batches = batches,
    reps = ceiling(reps / batches)
  ),
  # Error rates, power and coverage per scenario and method.
  tar_target(sim_summary, summarise_simulation(sim_results))
)
