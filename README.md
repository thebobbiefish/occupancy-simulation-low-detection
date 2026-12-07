# Occupancy with two surveys and low detection

I am Bobbie J Suarez, a quantitative ecologist at the University of Hawaiʻi at Hilo. Reef-fish diver surveys often visit a site twice. I wanted to know whether an occupancy model can still recover the fraction of sites that are truly occupied when detection is low and two passes are all the replication there is.

Every detection history in this repository is simulated. The files in `data/` are survey design tables. Each row is a stratum name, a site count, and an area. There are no site coordinates and no observations in those files. I use the site counts only, to set how many sites the simulation draws.

## The question

Occupancy, written ψ, is the probability a site is occupied. Detection, written p, is the probability of recording the species on one survey of an occupied site. With repeat surveys, the model of MacKenzie et al. (2002) estimates ψ and p separately.

I simulate a grid of true ψ and true p, and a few choices for the number of sites and the number of surveys. For each scenario I run many replicates and record four things about the estimate of ψ: bias, root mean squared error (RMSE), coverage of a 95% interval, and how often the fit fails or piles up near ψ = 1. Naive occupancy, the fraction of sites with at least one detection, is there as a comparison.

## Why two surveys and low detection is hard

A site with no detection can be empty. It can also be occupied, with the species missed on both passes. If p = 0.20, the chance of missing an occupied site twice is 0.80 × 0.80 = 0.64, so most occupied sites look empty.

Naive occupancy tracks ψ × [1 − (1 − p)^K], where K is the number of surveys. At ψ = 0.40, p = 0.20, and K = 2, that product is 0.14. The simulation's average naive value in that cell is 0.14.

Two surveys still separate ψ and p in a very large sample, because sites seen once and sites seen twice carry information about p. The trouble is a real sample. Double detections are rare when p is small, so many (ψ, p) pairs fit the data about as well as each other. The likelihood often slides toward ψ near 1 and a very small p, or the fit fails. MacKenzie et al. (2002) already saw the same pattern: with two surveys, occupancy estimates looked reasonable only when detection was about 0.5 or higher.

MacKenzie and Royle (2005) recommend at least three surveys per site when detection is already high (above 0.5 on a survey), and more repeats when detection is lower. Guillera-Arroita, Ridout, and Morgan (2010) showed that with few sites the estimator does not follow the large-sample variance formulas, and they recommend simulating a design before trusting it. These scripts are that simulation.

Each site is occupied or not for the whole set of surveys. There are no false detections. Occupancy and detection are the same at every site, and sites and surveys are independent. I do not simulate habitat or depth. Area in the design tables does not enter the model.

## What the simulation shows

The demo uses the PRIA design table. The median stratum has 29 sites. All strata together have 667 sites. Each scenario has 500 replicates. The survey counts are 2, 3, and 5. True occupancy is 0.10, 0.25, 0.40, 0.60, and 0.80. True detection is 0.10, 0.20, 0.35, 0.55, and 0.80.

Bias is the mean of (estimate − truth) over replicates that returned a number. Failed fits are left out of the bias and the RMSE. They still count in the boundary rate, and they count as misses for coverage. A boundary fit is one that failed, or one whose occupancy estimate is 0.99 or higher. The 95% interval is a Wald interval on the logit of ψ, mapped back to a probability. With 500 replicates, a coverage of 0.95 is estimated to within about two percentage points.

![Bias of the occupancy estimate. Rows are 29 sites and 667 sites. Columns are 2, 3, and 5 surveys. Orange is an estimate that is too high.](figures/bias_heatmap.png)

With 29 sites and 2 surveys, low detection pushes the occupancy estimate up. At true ψ = 0.40 and p = 0.20, the average estimate is high by 0.37 (RMSE 0.51). The 95% interval covers the truth in 27% of replicates, and 68% of fits fail or land at 0.99 or above. Naive occupancy is low by 0.26 (RMSE 0.26). In that cell the naive error is smaller, and it runs low rather than high.

When occupancy itself is high, the naive proportion falls far enough that its RMSE is the larger one. At ψ = 0.80 and p = 0.20, still with 29 sites and 2 surveys, naive RMSE is 0.52 and the occupancy RMSE is 0.27. Coverage of the occupancy interval is still only 0.33, and about half the fits are on the boundary.

The low-detection, low-occupancy corner is the worst of the grid. At ψ = 0.10 and p = 0.10, with 29 sites and 2 surveys, 96% of fits fail or hit 0.99 or above. Among the fits that return a number, the mean estimate is 0.90.

Adding sites removes most of the problem once detection is moderate, and it leaves the p = 0.10, two-survey case in trouble. With 667 sites and two surveys, detection of 0.35 or higher gives bias within about 0.01, coverage about 0.93 to 0.97, and almost no boundary fits. At p = 0.10 those same 667 sites still miss often: coverage is 0.40 at ψ = 0.10 and 0.55 at ψ = 0.80.

Five surveys repairs the low-detection case at that sample size. With 667 sites and five surveys, coverage at p = 0.10 is about 0.89 to 0.97 and the boundary rate is near zero. Three surveys land in between. That is the practical point of the grid: two passes are a weak design for a hard-to-see species, including when the region has hundreds of sites, and a few more passes per site change the result.

A rare species stays difficult in a small stratum even when detection is high. With 29 sites, two surveys, and p = 0.80, coverage is 0.95 at ψ = 0.40 and 0.51 at ψ = 0.10.

![Coverage of the 95% interval for occupancy. Yellow is closer to 1. The nominal level is 0.95. A fit with no interval counts as a miss.](figures/coverage_heatmap.png)

`figures/` also has the RMSE, the boundary rate, and the bias of naive occupancy on this same grid. Every cell is in `results/demo_summary.csv`.

## A small community comparison

I also compared a single-species fit with a fit that shares one detection probability across six species. Each species keeps its own occupancy. Nothing pulls occupancy toward a group mean. The shared detection probability is p = 0.25. The question is only whether a rare species can use a detection estimate borrowed from species that are seen more often. That is a strong assumption: every species is equally detectable.

![RMSE of occupancy for a single-species fit and a shared-detection fit.](figures/community_rmse.png)

With 29 sites and two surveys, a species at ψ = 0.08 has single-species RMSE 0.81, and 86% of those fits fail or hit 0.99 or above. The shared-detection fit has RMSE 0.08, and the boundary rate drops to about 1%. Coverage of its 95% interval rises from 7% to 59%, which is better and still short of 95%. Common species move less, because they already produce detections of their own.

With 667 sites and two surveys, the same rare species has single-species RMSE 0.18 and shared-detection RMSE 0.02. With five surveys and 667 sites, both fits have RMSE around 0.01 to 0.03 and coverage near 0.95. Sharing detection helps when the visits are few and the species is rare. Another pass still changes the hard cells in the main grid, and the shared model only helps if detection really is common across species.

## How to run

The scripts use base R, version 4.0 or newer. There is nothing to install.

```
Rscript R/run_sim.R
```

That runs the demo and rewrites `results/demo_summary.csv`, `results/demo_community.csv`, and the figures. It finished in under two minutes when I ran it.

To change the replicate count, or to run the finer grid:

```
Rscript R/run_sim.R demo 100
Rscript R/run_sim.R full
```

The full profile uses more ψ and p values, survey counts 2, 3, 4, and 6, and 1000 replicates. The figures in the repository are from the demo. To draw sites from the other design table, set `design` to `"MHI"` in `R/config.R`.

## Layout

- `R/config.R` sets the grids, the replicate count, the design table, and the community species.
- `R/functions.R` simulates the histories, fits the model, and summarizes replicates.
- `R/run_sim.R` runs the grid and writes the tables.
- `R/plot_results.R` draws the heat maps and the community figure.
- `data/design_PRIA.csv` and `data/design_MHI.csv` are the stratum tables.
- `results/demo_summary.csv` holds bias, RMSE, coverage, and the boundary rate.
- `results/demo_community.csv` holds the shared-detection comparison.
- `figures/` holds the plots above.

The code is under the MIT license. See `LICENSE`.

## References

Guillera-Arroita, G., M. S. Ridout, and B. J. T. Morgan. 2010. Design of occupancy studies with imperfect detection. Methods in Ecology and Evolution 1:131–139.

MacKenzie, D. I., J. D. Nichols, G. B. Lachman, S. Droege, J. A. Royle, and C. A. Langtimm. 2002. Estimating site occupancy rates when detection probabilities are less than one. Ecology 83:2248–2255.

MacKenzie, D. I., and J. A. Royle. 2005. Designing occupancy studies: general advice and allocating survey effort. Journal of Applied Ecology 42:1105–1114.
