# HomoContagioNet

How strong would latent homophily have to be to explain the association
between a neighbour's earlier outcome and an individual's later outcome?
HomoContagioNet estimates risk ratios, sensitivity bounds and one-sided
confidence limits for a fixed network with two waves of binary outcomes.

The package accompanies *Sensitivity Bounds and Conservative Inference for
Contagion under Latent Homophily*. It includes a worked example using the
2008 U.S. House votes on the financial bailout.

## Installation

In R, install [remotes](https://cran.r-project.org/package=remotes) if needed.
Then install the package from GitHub.

```r
if (!requireNamespace("remotes", quietly = TRUE)) install.packages("remotes")
remotes::install_github("duncan-clark/HomoContagioNet@v0.1.0")
```

## Try the TARP analysis

The package includes the network and votes. The example runs offline once installed.

```r
library(HomoContagioNet)

g <- tarp_network()
fit <- contagion_sensitivity(
  g,
  baseline = "vote1",
  outcome = "vote2",
  ego_baseline = 0,
  adjust = "party",
  benchmark = "party",
  strengths = c(0, .25, .50, 1),
  targets = c("connected", "forced_contact")
)

summary(fit)
plot(fit)
plot(fit, target = "forced_contact")
fit$strata
fit$benchmark
fit$scenarios
fit$crossings
```

Each of the 228 initial Nay voters contributes one ordered pair per
collaborator. The collaborator may have voted either way. Standardizing
the two switching risks over the four ordered party combinations gives a
risk ratio of **1.155**. The primary one-sided 95% actor-sum (AS) lower
limit is **1.039**. The inclusion-exclusion (IE) comparison gives **1.073**
and requires an additional assumption about heterogeneity of pair means.

Party serves two purposes. We adjust for both actors' parties. We then
ask how much confounding a characteristic like party might produce. For
that calculation, we compare switching risks across ego parties within
each exposure arm and compare the mix of ordered party pairs across arms
and all collaborations. At 25% strength each ratio moves a quarter of the
way from one to its benchmark.

| Strength | Connected factor | Point bound | AS endpoint | IE endpoint |
|---:|---:|---:|---:|---:|
| 0% | 1.000 | 1.155 | 1.039 | 1.073 |
| 25% | 1.021 | 1.131 | 1.018 | 1.051 |
| 50% | 1.071 | 1.079 | 0.971 | 1.002 |
| 100% | 1.219 | 0.947 | 0.852 | 0.880 |

The AS endpoint reaches one at 35.5% of the benchmark. **The calibrated
endpoints are illustrative** because the benchmark uses the second votes.
The forced-contact analysis also compares connected pairs with all eligible
non-self pairs, including isolates. It assumes risks under contact transport
to pairs without an observed tie.

## Use your own network

Start with a simple undirected `network`. Store numeric 0/1 or logical
outcomes as vertex attributes. Each discrete attribute in `adjust` contributes
both actors' values to the adjustment strata. Set `ego_baseline = 0` for
onset or omit it to stratify by both initial states. The outcome always
means the second wave equals one. Recode both waves if zero is the event.

For example, add another measured characteristic to the example network.
The alternating labels below are artificial and illustrate the syntax only.

```r
network::set.vertex.attribute(
  g, "region", rep(c("east", "west"), length.out = network::network.size(g))
)
extra <- contagion_sensitivity(
  g, "vote1", "vote2", ego_baseline = 0,
  adjust = c("party", "region"), benchmark = "party"
)
extra$benchmark  # Region stays in the calibration strata.
```

Inspect `fit$strata` for cell counts, risks and weights. Strata missing an
exposure arm get zero weight. The status columns distinguish zero benchmark
risks, missing exposure arms and pair types absent from the network. An
unavailable IE limit leaves the AS result intact.

For sensitivity factors set in advance, use `bias_factor`. To compare
alternative networks at the original benchmark, pass the first fit itself.

```r
fixed <- contagion_sensitivity(
  g, "vote1", "vote2", ego_baseline = 0, adjust = "party",
  bias_factor = c(1, 1.05, 1.1)
)
alternative <- g
network::delete.edges(alternative, 1:100)  # Illustrative change to the ties
comparison <- contagion_sensitivity(
  alternative, "vote1", "vote2", bias_factor = fit
)
comparison$scenarios
```

The comparison reuses the party calibration and retains the illustrative
label. Formal coverage requires a valid upper bound specified independently
of the second outcomes and the causal and sampling assumptions in the paper.

## Compare latent-position adjustment

    g <- tarp_network()
    lp <- latent_position_adjustment(
      g, "vote1", "vote2", ego_baseline = 0, adjust = "party"
    )
    lp$estimates
    lp$starts

This R implementation estimates two-dimensional positions from the ties
among all 433 legislators. It then fits dyadic logistic regressions with
and without those positions on the same 6,043 directed pairs.

| Adjustment | Risk ratio | One-sided 95% AS lower limit |
| --- | ---: | ---: |
| Party | 1.155 | 1.039 |
| Party and fitted positions | 1.125 | 1.019 |

The second comparison is exploratory. Its standard error conditions on
the estimated positions. Three starts use the degree-normalised adjacency
matrix. For the study network the two perturbations are stored alongside
the graph. For other networks the function generates them from a seed.

## Package interface

| Function | Purpose |
| --- | --- |
| contagion_sensitivity() | Estimate risks, bounds, lower limits and sensitivity thresholds |
| tarp_network() | Load the offline House vote example |
| latent_position_adjustment() | Compare measured and latent-position adjustment |
| estimate_connected_rr_dyadic() | Analyse a directed dyad data frame with specified strata |
| cde_lower_confidence_limit() | Calculate a one-sided limit for a fixed sensitivity factor |

Use `summary()` and `plot()` on a sensitivity fit. See `?contagion_sensitivity`
for the arguments, assumptions and returned estimates.

## House data

The example uses [roll call 674](https://clerk.house.gov/Votes/2008674)
and [roll call 681](https://clerk.house.gov/Votes/2008681),
[bill records](https://github.com/unitedstates/congress-data) and
[legislator identifiers](https://github.com/unitedstates/congress-legislators).
The 433 legislators who voted on both occasions form the vertices.
The 5,778 undirected ties link sponsors and cosponsors of eligible House
bills with fewer than ten active cosponsors as of 29 September 2008.
See `?tarp_network` for the data fields and network definition.

## Development

Run `testthat::test_local()` from the package root to check the examples,
sensitivity calculations and inference routines.

## Licence

GPL-3.
