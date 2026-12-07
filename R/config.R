## ---------------------------------------------------------------------------
## Occupancy simulation config.
## Edit this file to change the grid. The other scripts read it.
##
## profile = "demo" is the short run whose figures are saved in the repo.
## profile = "full" uses a finer grid and more replicates.
## ---------------------------------------------------------------------------

make_config <- function(profile = c("demo", "full")) {
  profile <- match.arg(profile)

  cfg <- list(
    profile = profile,
    ## Which design table supplies the site counts.
    ## "PRIA" -> data/design_PRIA.csv, "MHI" -> data/design_MHI.csv.
    ## The tables are strata, site counts, and areas. The model uses the
    ## site counts only (median stratum, and the sum across strata).
    design = "PRIA",
    seed = 20261207,
    ## An estimate at or above this value counts as piled up near 1.
    boundary_psi = 0.99,
    boundary_psi_low = 0.01,
    ## Wald critical value is computed in the fitter (qnorm(0.975)).
    run_community = TRUE
  )

  if (profile == "demo") {
    cfg$reps <- 500L
    cfg$psi_grid <- c(0.10, 0.25, 0.40, 0.60, 0.80)
    cfg$p_grid <- c(0.10, 0.20, 0.35, 0.55, 0.80)
    cfg$n_surveys <- c(2L, 3L, 5L)
    cfg$site_modes <- c("median_stratum", "all_strata")
  } else {
    cfg$reps <- 1000L
    cfg$psi_grid <- c(0.10, 0.20, 0.30, 0.45, 0.60, 0.75, 0.90)
    cfg$p_grid <- c(0.10, 0.15, 0.25, 0.40, 0.55, 0.70, 0.85)
    cfg$n_surveys <- c(2L, 3L, 4L, 6L)
    cfg$site_modes <- c("median_stratum", "all_strata")
  }

  ## Small extra comparison: rare and common species, one shared detection
  ## probability, single-species fits versus a community fit. Not a full
  ## hierarchical model. Uses the same site counts and the same reps.
  cfg$community <- list(
    psi = c(0.08, 0.15, 0.30, 0.50, 0.70, 0.85),
    p = 0.25,
    n_surveys = c(2L, 5L)
  )
  cfg
}
