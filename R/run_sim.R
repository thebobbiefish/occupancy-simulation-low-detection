## ---------------------------------------------------------------------------
## Simulate occupancy data and summarize how well psi is recovered.
##
## Usage, from anywhere:
##   Rscript R/run_sim.R              # demo profile
##   Rscript R/run_sim.R full         # finer grid, more replicates
##   Rscript R/run_sim.R demo 50      # demo grid, but only 50 replicates
##
## Every history is simulated. Design tables set the site counts only.
## ---------------------------------------------------------------------------

args <- commandArgs(trailingOnly = TRUE)
profile <- if (length(args) >= 1L && nzchar(args[1L])) args[1L] else "demo"

root <- local({
  ca <- commandArgs(trailingOnly = FALSE)
  file_arg <- sub("^--file=", "", ca[grep("^--file=", ca)])
  if (length(file_arg) >= 1L && nzchar(file_arg[1L])) {
    normalizePath(file.path(dirname(file_arg[1L]), ".."), mustWork = TRUE)
  } else {
    normalizePath(getwd(), mustWork = TRUE)
  }
})

source(file.path(root, "R", "config.R"))
source(file.path(root, "R", "functions.R"))
source(file.path(root, "R", "plot_results.R"))

if (getRversion() < "4.0.0") stop("This demo needs R 4.0 or newer.")
RNGkind("Mersenne-Twister", "Inversion", "Rejection")

cfg <- make_config(profile)
if (length(args) >= 2L && nzchar(args[2L])) cfg$reps <- as.integer(args[2L])
if (!is.finite(cfg$reps) || cfg$reps < 1L) stop("Replicate count must be a positive integer.")

cat("Running self-checks...\n")
run_self_checks()
cat("Self-checks passed.\n")

design_path <- file.path(root, "data", sprintf("design_%s.csv", cfg$design))
design <- load_design(design_path)
grid <- build_grid(cfg, design)

results_dir <- file.path(root, "results")
dir.create(results_dir, recursive = TRUE, showWarnings = FALSE)

cat(sprintf(
  "%s | profile %s | reps %d | scenarios %d | region %s | sites %s\n",
  format(Sys.time(), "%H:%M:%S"), cfg$profile, cfg$reps, nrow(grid), cfg$design,
  paste(sprintf("%s=%d", names(site_counts(design, cfg$site_modes)),
                site_counts(design, cfg$site_modes)), collapse = ", ")
))

started <- proc.time()[[3]]
rows <- vector("list", nrow(grid))
for (i in seq_len(nrow(grid))) {
  scen <- grid[i, ]
  set.seed(cfg$seed + scen$scen_id)
  metrics <- run_scenario(
    n_sites = scen$n_sites,
    n_surveys = scen$n_surveys,
    psi = scen$psi,
    p = scen$p,
    reps = cfg$reps,
    boundary_psi = cfg$boundary_psi,
    boundary_psi_low = cfg$boundary_psi_low
  )
  rows[[i]] <- cbind(
    data.frame(
      scen_id = scen$scen_id,
      profile = cfg$profile,
      region = scen$region,
      site_mode = as.character(scen$site_mode),
      n_sites = scen$n_sites,
      n_surveys = scen$n_surveys,
      psi = scen$psi,
      p = scen$p,
      reps = cfg$reps,
      seed = cfg$seed + scen$scen_id,
      stringsAsFactors = FALSE
    ),
    metrics
  )
  elapsed <- proc.time()[[3]] - started
  eta <- elapsed / i * (nrow(grid) - i)
  cat(sprintf(
    "scenario %3d/%d  psi=%.2f p=%.2f K=%d n=%d  bias=%+.3f rmse=%.3f cov=%.2f bound=%.2f  | %.0fs left\n",
    i, nrow(grid), scen$psi, scen$p, scen$n_surveys, scen$n_sites,
    metrics$mle_bias, metrics$mle_rmse, metrics$coverage, metrics$pct_boundary, eta
  ))
  flush.console()
}

summary_df <- do.call(rbind, rows)
summary_path <- file.path(results_dir, sprintf("%s_summary.csv", cfg$profile))
utils::write.csv(summary_df, summary_path, row.names = FALSE)
cat("Wrote", summary_path, "\n")

if (isTRUE(cfg$run_community)) {
  cat("Running the shared-detection community comparison...\n")
  counts <- site_counts(design, cfg$site_modes)
  comm_rows <- list()
  k <- 1L
  for (mode in names(counts)) {
    for (k_surv in cfg$community$n_surveys) {
      set.seed(cfg$seed + 10000L + k)
      piece <- run_community_scenario(
        n_sites = unname(counts[[mode]]),
        n_surveys = k_surv,
        psi_species = cfg$community$psi,
        p = cfg$community$p,
        reps = cfg$reps,
        boundary_psi = cfg$boundary_psi
      )
      piece$site_mode <- mode
      piece$region <- cfg$design
      piece$profile <- cfg$profile
      comm_rows[[k]] <- piece
      k <- k + 1L
      cat(sprintf("  community %s, %d surveys, done\n", mode, k_surv))
    }
  }
  community_df <- do.call(rbind, comm_rows)
  community_path <- file.path(results_dir, sprintf("%s_community.csv", cfg$profile))
  utils::write.csv(community_df, community_path, row.names = FALSE)
  cat("Wrote", community_path, "\n")
}

info_path <- file.path(results_dir, sprintf("%s_session_info.txt", cfg$profile))
info <- c(
  paste("profile:", cfg$profile),
  paste("seed:", cfg$seed),
  paste("reps:", cfg$reps),
  paste("region:", cfg$design),
  paste("date:", format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z")),
  capture.output(sessionInfo())
)
writeLines(info, info_path)

cat("Drawing figures...\n")
make_figures(root, cfg$profile)
cat(sprintf("Finished in %.1f minutes.\n", (proc.time()[[3]] - started) / 60))
