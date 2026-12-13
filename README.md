# IRT efficient design

An R Shiny app based on Lemma `lem:bound-ar1` in `efficient_design_v4.txt`.

## Run

Unzip the package, then run these commands **in R or RStudio**:

```r
install.packages(c("shiny", "ggplot2", "MASS")) # Once, if needed.
shiny::runApp("irt_shiny_app")
```

The path must point to the extracted folder containing `app.R` and `utils.R`.
Alternatively, open `app.R` in RStudio and click **Run App**.

## Files

- `utils.R`: the bound, its decomposition, optimization, rounding, and benchmarks.
- `app.R`: the interface, plots, tables, and downloads.
- `check.R`: numerical consistency and identification checks; run `source("check.R")` from the app folder.

## Controls and outputs

Choose GTE, CTE at duration d, or equally weighted joint optimization. Set J,
I, maximum duration ell, control correlation rho, control variance sigma0_sq,
and extra treated variance sigma1_sq. Click **Find efficient design** after changes.

- **Design:** proportions treated in periods 1 through J and cohort rollout diagrams.
- **Bounds and gains:** all benchmark bounds, signed decomposition bars, and the two assumption gains.
- **Allocation:** planned adoption probabilities, integer counts, and implemented proportions.
- **Model and methods:** assumptions, benchmark definitions, and interpretation.
- Download allocation/bound CSV files and plot PDFs directly from the app.

Defaults are J = 10, I = 1000, ell = 2, rho = 0.7, sigma0_sq = 1, sigma1_sq = 0.
There are J + 2 periods: 0 is all control, J + 1 is all treated. J is even, from 2 to 20.
GTE equals CTE at duration ell and requires ell <= J. CTE also allows ell = J + 1.

## Model and bound

Conditional on baseline covariates (including the period-0 outcome), control
errors in periods 1,...,J+1 are Gaussian with covariance sigma0_sq * rho^abs(j-k).
The additional treated errors are Gaussian with covariance sigma1_sq for every
pair of periods. The two error vectors are independent and independent of
randomized adoption given covariates. The mean treatment effect can depend on
calendar period and exposure duration, is constant across covariates, and
saturates at ell. Adoption probabilities are constant across covariates.

The app evaluates the **general semiparametric bound at this working model**.
It does not impose the Gaussian model or exposure-only treatment effects as
additional restrictions on the semiparametric model. Secular trends and mean
treatment-effect values do not enter this bound when effects are homogeneous
across covariates.

The decomposition is:

    B = within-period terms + between-period terms + treatment effect heterogeneity
        - gain from Assumption S3 (no anticipation)
        - gain from Assumption S4 (maximum duration).

Treatment effect heterogeneity is zero here. Between-period terms may be
negative; both gains are nonnegative. The final bar equals the sum of the
first five signed bars. B is the variance of the efficient influence function;
B/I is the asymptotic variance bound for I participants. Joint optimization
minimizes the arithmetic mean of the CTE and GTE bounds, not the variance of
a new combined estimand. The two component bounds can also be selected.

## Benchmarks and integer allocations

For periods j = 1,...,J, the planned proportions treated are:

| Design | Proportion treated |
|---|---|
| Linear | (2j + 1) / (2(J + 2)) |
| FF | 1/2 |
| BA | 1/I through J/2; 1 afterwards |
| FFBA | 0 through J/2; 1/2 afterwards |

Adoption probabilities are differences of successive cumulative proportions,
including endpoints 0 and 1. Counts use cumulative rounding:

    cumulative count at z = floor(I * cumulative planned proportion at z + 0.5)
    count at z = cumulative count at z - cumulative count at z - 1.

The app recalculates the bound under implemented probabilities count/I.
The probability floor applies only to the optimized planned allocation.
Its rounded version is not an integer optimum and may have zero counts.

**Zero adoption probabilities are preserved.** For represented adoption groups,
the app calculates the bound using the available treated/control contrasts
and maximum-duration restrictions. For an unrepresented required contrast,
it reports **Not identified**, with a reason. BA and FFBA do not identify the
full GTE in the general model; FF identifies GTE via maximum duration, but
usually does not identify CTE at a duration below ell.

The lemma's separate decomposition terms are displayed only when every
adoption probability is positive. For sparse designs, a finite total bound
does not imply that those particular separate terms are defined. An
unavailable decomposition is not a zero gain.

## Implementation checks

The positive-probability calculations were checked against an independent
representation using AR(1) innovations, across periods, durations, positive
and negative correlations, and extra treated variances. The zero-probability
calculation agrees with the positive-probability calculation where both apply.
The FF GTE bound was independently checked against its closed form. Included
checks also cover rounding, estimand identification, the decomposition sum,
B/I scaling, joint optimization, and the probability constraint.

Optimization uses multiple deterministic starts with analytic gradients and
reports convergence and the KKT error. If convergence checks fail, the app
shows an error instead of labeling that allocation efficient.
