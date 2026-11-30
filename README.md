Supplementary code for an ESBM/PPMx project on stochastic block models with covariate-informed cohesion.

## Preliminaries

Install the required R packages first (among others `here`, `Rcpp`, `R.utils`, `igraph`, `salso`, `ggplot2`). The project uses `here` to make file paths reproducible from the repository root, so run scripts from the repository root.

Large outputs are deliberately kept out of git: `.rds`, `.RData`, `.csv`, `.png`, `.txt` and `.sh` files are ignored (see `.gitignore`). Simulated datasets, MCMC output, processed results and the shell launch scripts therefore live only in the local copy of the project.

## Repository layout

The core sampler code lives in `R_utilties/` (note the existing folder spelling).

- `R_utilties/esbm.R` is the main sampler (`esbm()`). It runs with or without covariates, supports one or more similarity functions (one per covariate), and the power parameter `alpha_g` can be fixed or learned. Covariates are standardized by default (`standardize = TRUE`).
- `R_utilties/esbm_utils.R` contains inference utilities for fitted models (e.g. marginal likelihood of the network given a partition, prediction, expected number of clusters).
- `R_utilties/similarity_functions.R` defines the supported similarity (cohesion) functions and their arguments.
- `R_utilties/stirling.cpp` provides compiled helper routines used by the sampler (load with `Rcpp::sourceCpp`).
- `R_utilties/plottingFunctions.R` contains shared plotting helpers.
- `simulation/` contains synthetic-data generation, simulation runners, result processing, and plotting scripts.
- `application_brain/` contains the applied analysis of the brain-network data.

### Continuous-covariate similarity

The main similarity for continuous covariates is a Gaussian auxiliary model (`similarity_ppmx_gaussian_mean`):

- observation model: \(x_i \mid \mu_h \sim N(\mu_h, 1)\)
- prior on the cluster mean: \(\mu_h \sim N(m_0, s_0^2)\), with `sim_args = list(m0 = ..., s0 = ...)`

Each covariate's cohesion is raised to a power `alpha_g`, which is either fixed or learned.

### Prior on a learned `alpha_g`

Pass `alpha_g = list(init = ..., a_alpha = ..., b_alpha = ...)` to `esbm()` to learn `alpha_g` under a Gamma(`a_alpha`, `b_alpha`) prior; `a_alpha` and `b_alpha` may be vectors with one value per covariate. Two prior options are available:

- `gamma`: Gamma(`a_alpha`, `b_alpha`) as given.
- `recentered`: with \(\log G_0^{(j)}\) the log similarity of all nodes in a single cluster, set \(a^{(j)} = c\) and \(b^{(j)} = c + \log G_0^{(j)}\). This gives a Gamma(c, c) prior on `alpha_g` with the similarity recentered at the one-cluster partition. `b_alpha` may therefore be zero or negative. The default is \(c = n/2\), for which the rate is positive for every partition with standardized Gaussian covariates. Requires `similarity_calibration = "raw"`.

## Simulation workflow

All simulation code is under `simulation/`.

### Data generation

`simulation/0_simulateBinaryESBM.R` creates binary-network datasets (4 clusters) under several covariate scenarios and saves them as `simulation/data/binarySBM_<nCov>cov_<SCENARIO>.rds`, where each letter of `<SCENARIO>` labels a covariate as Neutral, Informative or Misleading (e.g. `1cov_I`, `2cov_MI`, `5cov_INNNN`, `50cov_5I5M40N`). Each file stores:

- adjacency matrix `Y`
- covariates `x`
- true partition `partition`
- scenario metadata

`simulation/0_plotSimulatedData.R` draws descriptive figures of the saved datasets into `simulation/data/plots/`. It reads the `.rds` files and does not regenerate them.

### Running simulation experiments (learned alpha)

The main runner is `simulation/learn_alpha/1_runSimulationBinaryESBM.R`. It takes command-line arguments:

- `data_path` (required): a `binarySBM_<nCov>cov_<SCENARIO>.rds` file; the number of covariates and the scenario are read from the file name
- `seed` (default 123), `N_iter` (default 10000)
- `model`: `ESBM` (default) or `SBM` (network only)
- `similarity_calibration`: `raw` (default) or `normalized`
- `alpha_init` (default 2)
- `alpha_prior`: `gamma` (default) or `recentered`
- `a_alpha`, `b_alpha`: for `alpha_prior=gamma`; comma-separated for one value per covariate (e.g. `b_alpha=1,75`)
- `c_alpha`: for `alpha_prior=recentered` (default n/2)

Outputs are written to:

- `simulation/learn_alpha/<calibration>/results/<nCov>Cov` for ESBM runs
- `simulation/learn_alpha/SBM/results/<nCov>Cov` for network-only baseline runs

Batches of runs are launched in parallel with shell scripts (kept locally, not in git).

### Processing and plotting

- `simulation/learn_alpha/2_resultsSimulationBinaryESBM.R` combines ESBM outputs.
- `simulation/learn_alpha/2_processSBMresults.R` combines network-only SBM baseline outputs.
- `simulation/learn_alpha/3_plotting.R` produces figures from the processed results.

The processing scripts compute posterior summaries and clustering diagnostics, including:

- posterior similarity matrices (PSM)
- SALSO point estimates
- adjusted Rand index (ARI)
- silhouette summaries based on `1 - PSM`
- posterior summaries of `alpha_g`

### Fixed-alpha experiments

`simulation/fixed_alpha/` holds the earlier experiments with fixed `alpha_g` (one- and two-covariate run, results and plotting scripts, plus `notes_on_sim.qmd`), and the figures prepared for presentations under `results/_shared_presentation/`.

## Brain application

The scripts in `application_brain/` are run in order:

1. `0_edaPlots.R`: exploratory plots of the raw network and node coordinates.
2. `1_runBrainApplication.R`: fits the ESBM with the node coordinates (x, y, z) as covariates. Arguments include `data_path`, `seed`, `N_iter`, `learn_alpha`, and either `alpha_init`, `a_alpha`, `b_alpha` (learned alpha) or `alpha_x`, `alpha_y`, `alpha_z` (fixed alpha).
3. `2_extractResults_learnAlpha.R`: burn-in and thinning, SALSO point estimate, PSM, silhouettes, and `alpha_g` traces.
4. `3_plotResults_learnAlpha.R`: figures, saved under `application_brain/figures/learnAlpha/<run>/`.

## Notes

This is a research codebase rather than a polished R package. Documentation and automated testing are lighter than the core methodology work.
