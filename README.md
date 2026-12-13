# Semiparametrically Efficient Estimation and Design for Stepped Wedge Trials

[![R](https://img.shields.io/badge/R-%3E%3D%204.0.0-blue)](https://www.r-project.org/)
[![License](https://img.shields.io/badge/license-MIT-green)](LICENSE)
[![Shiny App](https://img.shields.io/badge/Shiny-Interactive%20App-blue)](https://f07k8s-hao-wang.shinyapps.io/Semiparametrically_Efficient_SWD/)

This repository contains the R code to reproduce the simulation study and the mobile health application in *Semiparametrically Efficient Estimation and Design for Stepped Wedge Trials* by Hao Wang and Ruoxuan Xiong.

### Overview

Given a fixed number of units, how should investigators choose the treatment adoption probabilities to estimate the treatment effect of interest as precisely as possible? We choose the rollout that minimizes the semiparametric efficiency bound for that effect.

[Figure 5](Simulation/Revision_Figures/designs.pdf) illustrates the fifty-fifty ($\mathbf Z_{\mathrm{ff}}$), equally spaced ($\mathbf Z_{\mathrm{equal}}$), linear stepped wedge ($\mathbf Z_{\mathrm{linear}}$), and semiparametrically efficient ($\mathbf Z_{\mathrm{efficient}}$) designs. Purple indicates treatment and white indicates control.

### Quickstart

Download the repository and run all Bash commands from the directory containing the following three folders.

- [`Simulation`](Simulation/) contains the code and results for the simulation study in Section 6.
- [`mobile`](mobile/) contains the code and results for the individually randomized trials of patients and caregivers in Section 7.
- [`mobile_cluster`](mobile_cluster/) contains the code and results for the cluster randomized trial of patient-caregiver dyads in Section 7 and Figure S2.

Install the following R packages. Use `ggplot2` version 3.4.0 or later.

```r
install.packages(c("nloptr", "ggplot2", "RColorBrewer"))
```

To regenerate Figures 6, 7, and S2 from the saved results, run the following commands. They replace the figure files and update the mobile health tables and summaries.

```bash
Rscript Simulation/collect.R
(cd mobile && Rscript collect.R)
(cd mobile_cluster && Rscript collect.R)
```

### Solve the Optimal Design Problem

Use our [Shiny App](https://f07k8s-hao-wang.shinyapps.io/Semiparametrically_Efficient_SWD/) to find the optimal rollout for a stepped wedge trial.

- **Choose the trial type** - Select an individually randomized trial or a cross-sectional or closed-cohort cluster randomized trial.
- **Specify the trial settings** - Enter the number of experimental periods $J$, maximum exposure duration $\ell$, serial correlation $\rho$, and variance parameters. For a cluster randomized trial, also enter the cluster sizes and select the **Prespecified weight**.
- **Select one or more estimands** - The choices under **Estimands** update when you change $J$ or $\ell$.
  - The cumulative treatment effect (CTE) $\tau_d^{\mathrm{cte}}$ averages the effects at exposure duration $d$ over periods $d+1$ through $J-1$, for $0\leq d\leq J-2$.
  - The instantaneous treatment effect $\tau_0^{\mathrm{cte}}$ is the average effect in the adoption period.
  - The global treatment effect (GTE) $\tau^{\mathrm{gte}}=\tau_\ell^{\mathrm{cte}}$ is available when $\ell\leq J-2$.
- Click **Run optimization** to view the adoption probabilities and treated proportions by period. Click **Download optimal design** to save the results as a CSV file.

The app uses SLSQP with an analytic gradient and COBYLA without derivatives. When you select several estimands, the app minimizes the average of their efficiency bounds.

### Generate Illustrative Figures

#### Determinants of the Optimal Rollout

To explore the designs in Figure 4, choose an individually randomized trial in the [Shiny App](https://f07k8s-hao-wang.shinyapps.io/Semiparametrically_Efficient_SWD/). Set the AR(1) error variance to 1 and the random intercept variance to 0. Use a variance ratio of 0 except in panel (c). Select the GTE for panels (a) to (c).

- **Figure 4(a)** - Vary $\rho$ over $0, 0.5, 0.7, 0.9$ with $\ell=0$ and $J=3,4,11$.
- **Figure 4(b)** - Vary $\ell$ over $0,1,2,3$ with $J=11$ and $\rho=0.95$.
- **Figure 4(c)** - Vary $\sigma_1^2/\sigma_0^2$ over $0,2,8$ with $J=11$, $\ell=2$, and $\rho=0.95$.
- **Figure 4(d)** - Select the GTE, the instantaneous treatment effect, or both. Use $(J,\ell,\rho)=(3,1,0.6)$ for the rollout diagrams and $(11,8,0.95)$ for the rollout curves.

#### Different Designs

Run [`simulation_designs.R`](Simulation/simulation_designs.R) to calculate the optimal adoption probabilities and generate the rollouts for Figures 5 and S1.

```bash
Rscript Simulation/simulation_designs.R
```

- **Figure 5** - To reproduce [`designs.pdf`](Simulation/Revision_Figures/designs.pdf) with axis titles, run [`draw.R`](Simulation/draw.R) interactively in R and select [`s4_efficient_designs.csv`](Simulation/Revision_Figures/s4_efficient_designs.csv) when prompted.
- **Figure S1** - The five panels show the treated proportions under the efficient design in the [baseline setting](Simulation/Revision_Figures/rollout_baseline.pdf) and when varying the [maximum exposure duration](Simulation/Revision_Figures/rollout_vary_ell.pdf), [within-unit correlation](Simulation/Revision_Figures/rollout_vary_rho.pdf), [number of periods](Simulation/Revision_Figures/rollout_vary_J.pdf), or [target estimand](Simulation/Revision_Figures/rollout_target_estimand.pdf).

### Simulation Study

We simulate 2,000 trials per design. [`simulation.R`](Simulation/simulation.R) prepares the designs and runs 50 batches of 40 replications. [`collect.R`](Simulation/collect.R) combines the batches to generate Table 1, Figure 6, and [`summary.csv`](Simulation/results/summary.csv).

To rerun the study locally, use a new output directory so that the scripts do not reuse the saved [results](Simulation/results/).

```bash
(
  set -e
  cd Simulation
  export SIM_RUN_DIR="$PWD/results_new"
  Rscript simulation.R prepare
  for batch in {1..50}; do
    Rscript simulation.R run "$batch"
  done
  Rscript collect.R
)
```

On a Slurm cluster, use [`run_simulation.sh`](Simulation/run_simulation.sh) to submit the same study.

```bash
SIM_RUN_DIR="$PWD/Simulation/results_slurm" bash Simulation/run_simulation.sh
```

#### Baseline Setting

- [Table 1](Simulation/results/base_gte.tex) compares outcome regression (OR), inverse probability weighting (IPW), and cross-period augmented inverse probability weighting (CP-AIPW) under the four designs.
  - We set $I=100$, $J=11$, $\ell=7$, $\rho=0.95$, $\sigma_0^2=1$, and $\sigma_1^2=0$. The target is $\tau^{\mathrm{gte}}=\tau_7^{\mathrm{cte}}=2$.
  - The R scripts and output files abbreviate CP-AIPW as `AIPW`. The suffixes `AR(1)` and `EXCH` indicate autoregressive and exchangeable working correlations, respectively.

#### Varying the Maximum Exposure Duration

- Figure 6(a) reports the mean squared error (MSE) of CP-AIPW for the GTE when the true maximum exposure duration is [ℓ = 6](Simulation/results/vary_ell_6.pdf), [ℓ = 7](Simulation/results/vary_ell_7.pdf), or [ℓ = 8](Simulation/results/vary_ell_8.pdf).
  - For each true $\ell$, we vary the planning value over $6,7,8$ and use the true $\ell$ for estimation.

#### Varying the Within-Unit Correlation

- Figure 6(b) reports the MSE of CP-AIPW for the GTE when the true within-unit correlation is [ρ = 0.90](Simulation/results/vary_r_0.9.pdf) or [ρ = 0.95](Simulation/results/vary_r_0.95.pdf).
  - For each true $\rho$, we use $0.90$ and $0.95$ as the two planning values.

#### Varying the Experimental Duration

- [Figure 6(c)](Simulation/results/vary_J.pdf) reports the MSE of CP-AIPW for the GTE as $J$ increases from 9 to 13, with $\ell=7$ and $\rho=0.95$.
  - [`adjacent_J_MSE.csv`](Simulation/results/adjacent_J_MSE.csv) gives the paired changes in MSE between consecutive values of $J$ under the efficient design.

#### Varying the Target Estimands

- Figure 6(d) compares designs optimized for the GTE, the instantaneous treatment effect, or both with equal weight.
  - The three panels report the [MSE for the GTE](Simulation/results/multiple_gte.pdf), the [MSE for the instantaneous treatment effect](Simulation/results/multiple_cte.pdf), and the [average of the two MSEs](Simulation/results/multiple_both.pdf).

### Extension to Cluster Randomized Trials

For the cluster randomized trials in Section 5, choose the **Prespecified weight** in the [Shiny App](https://f07k8s-hao-wang.shinyapps.io/Semiparametrically_Efficient_SWD/) according to the effect of interest.

- **Cluster-average effect** - Use $\omega_{ij}=1$ to give each cluster equal weight in period $j$.
- **Individual-average effect** - Use $\omega_{ij}=N_{ij}$ to give each individual equal weight in period $j$.

When all clusters have the same size within each period, the two effects give the same design criterion.

### Application to the Mobile Health Study

We use 98 days of step counts from 49 patient-caregiver dyads in the [Roadmap 2.0 Testbed](https://github.com/StatisticalReinforcementLearningLab/Roadmap2.0Testbed). We use the standardized square roots of the daily step counts as control outcomes. Starting on the adoption day, we add a treatment effect that doubles each day until it reaches 2 at duration $\ell$. We set $\ell=5$ or $6$.

#### Estimating the Correlation Parameters

In each synthetic experiment, we sample 40 dyads without replacement and select $2J-1$ consecutive days. We use the first $J-1$ days to estimate the covariance parameters and choose the rollout. We use the next $J$ days to estimate $\tau^{\mathrm{gte}}=\tau_\ell^{\mathrm{cte}}=2$. Figures 7 and S2 report the MSE of CP-AIPW over 2,000 synthetic experiments per setting. Shaded bands show 95% confidence intervals based on 1,000 bootstrap resamples.

#### Patient and Caregiver Trials

- [`mobile/simulation.R`](mobile/simulation.R) uses [`trial_data_mobile.rds`](mobile/trial_data_mobile.rds) to construct separate trials for 40 patients and 40 caregivers, with $J=8,9,10,11,12$.
- [`mobile/collect.R`](mobile/collect.R) generates [Figure 7](mobile/Revision_Figures/mobile.pdf), [`summary.csv`](mobile/results/summary.csv), and [`paired_mse.csv`](mobile/results/paired_mse.csv).
  - For $J=11$, it also generates tables for patients with [ℓ = 5](mobile/results/base_patient_ell_5.tex) and [ℓ = 6](mobile/results/base_patient_ell_6.tex) and caregivers with [ℓ = 5](mobile/results/base_caregiver_ell_5.tex) and [ℓ = 6](mobile/results/base_caregiver_ell_6.tex).

#### Patient-Caregiver Dyads

- [`mobile_cluster/simulation.R`](mobile_cluster/simulation.R) uses [`trial_data_mobile.rds`](mobile_cluster/trial_data_mobile.rds) to assign one adoption period to each of 40 dyads, with $J=15,16,17,18$. Each dyad has two members in every period, so the dyad-average and individual-average GTEs coincide.
- [`mobile_cluster/collect.R`](mobile_cluster/collect.R) generates [`summary.csv`](mobile_cluster/results/summary.csv) and uses [`draw_figure.R`](mobile_cluster/draw_figure.R) to draw [Figure S2](mobile_cluster/Revision_Figures/mobile_cluster.pdf).

[![Figure S2. MSE of CP-AIPW for the dyad-average GTE at maximum exposure durations 5 and 6.](mobile_cluster/Revision_Figures/mobile_cluster.png)](mobile_cluster/Revision_Figures/mobile_cluster.pdf)

#### Running the Synthetic Experiments

Run [`mobile/run_simulation.sh`](mobile/run_simulation.sh) for the patient and caregiver trials and [`mobile_cluster/run_simulation.sh`](mobile_cluster/run_simulation.sh) for the dyad trials. The following commands run two replications per setting and save the results in `results/local_2/` within each folder. Replace `2` with `2000` for the full study.

```bash
bash mobile/run_simulation.sh local 2
bash mobile_cluster/run_simulation.sh local 2
```

On a Slurm cluster, each script submits 50 batches of 40 replications and a final job to combine the results.

```bash
MOBILE_RESULTS_DIR="$PWD/mobile/results_slurm" bash mobile/run_simulation.sh submit
DYAD_OUTPUT_DIR="$PWD/mobile_cluster/results_slurm" bash mobile_cluster/run_simulation.sh submit
```

The three Slurm scripts use the `day` partition by default. Adjust the partition and R module to match your cluster.

### Helper Functions

The main scripts load the following helper functions automatically.

- [`Simulation/utils_design.R`](Simulation/utils_design.R) and [`Simulation/utils_estimation.R`](Simulation/utils_estimation.R) optimize the rollout and estimate the treatment effects in the simulation study.
- [`mobile/utils_design.R`](mobile/utils_design.R) and [`mobile/utils_estimation.R`](mobile/utils_estimation.R) implement design and estimation for the patient and caregiver trials.
- [`mobile_cluster/utils_cluster_design.R`](mobile_cluster/utils_cluster_design.R) chooses the rollout for dyads. [`utils_cluster_trial_covariance.R`](mobile_cluster/utils_cluster_trial_covariance.R) estimates the working covariance from the experimental outcomes, and [`utils_cluster_estimation.R`](mobile_cluster/utils_cluster_estimation.R) estimates the dyad-average GTE.

### Reference

The citation below refers to the [earlier version on SSRN](https://doi.org/10.2139/ssrn.5515199).

```bibtex
@article{Wang2025design,
  title = {Semiparametrically Efficient Stepped Wedge Designs},
  DOI = {10.2139/ssrn.5515199},
  journal = {Available at SSRN 5515199},
  author = {Wang, Hao and Xiong, Ruoxuan},
  year = {2025}
}
```
