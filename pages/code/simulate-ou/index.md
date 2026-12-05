---
title: Simulate an Ornstein-Uhlenbeck process in R
format: gfm
execute:
  warning: false
  message: false
---


December 5, 2026

* TOC
{:toc}

Source:
[index.qmd](https://github.com/foersterst/foersterst.github.io/blob/master/pages/code/simulate-ou/index.qmd)

The Ornstein-Uhlenbeck (OU) model is a common model of trait evolution.
In this model, a trait changes at random, but selection pulls the trait
back to an optimum value.

Below is an R function that simulates an OU process. You can use it to
make figures for teaching or for talks. The function uses base R only.
You do not need other packages.

## The model

------------------------------------------------------------------------

The OU model has three parameters:

| Parameter | Name | What it controls |
|----|----|----|
| θ | Optimum | The trait value that selection prefers. |
| σ² | Rate | How fast the trait changes at random. |
| α | Strength of selection | How strongly selection pulls the trait to θ. |

Two more values come from these parameters:

- The **phylogenetic half-life**, $t_{1/2} = \ln(2) / \alpha$. This is
  the time that a lineage needs to move half the distance from its start
  value to θ.
- The **stationary variance**, $\eta = \sigma^2 / (2\alpha)$. This is
  the spread of trait values after random change and selection are in
  balance.

If α = 0, there is no selection. The OU process then becomes Brownian
motion, and lineages drift apart without limit.

## The function

------------------------------------------------------------------------

``` r
simulate_ou <- function(
  alpha,
  sigma2,
  theta = 0,
  x0 = 0,
  n_paths = 100,
  t_max = 100,
  n_steps = 500
) {
  dt <- t_max / n_steps
  x <- matrix(NA_real_, nrow = n_steps + 1, ncol = n_paths)
  x[1, ] <- x0

  if (alpha > 0) {
    decay <- exp(-alpha * dt)
    sd_step <- sqrt(sigma2 / (2 * alpha) * (1 - exp(-2 * alpha * dt)))
  } else {
    decay <- 1
    sd_step <- sqrt(sigma2 * dt)
  }

  for (i in 1:n_steps) {
    x[i + 1, ] <- theta + (x[i, ] - theta) * decay + rnorm(n_paths, 0, sd_step)
  }

  list(
    time = seq(0, t_max, length.out = n_steps + 1),
    x = x,
    alpha = alpha,
    sigma2 = sigma2,
    theta = theta
  )
}
```

| Argument | Type | Default | Description |
|----|----|----|----|
| `alpha` | Number, 0 or more | none | Strength of selection to the optimum. |
| `sigma2` | Number, more than 0 | none | Rate of random change. |
| `theta` | Number | `0` | Optimum trait value. |
| `x0` | Number | `0` | Start value. All lineages start at this value. |
| `n_paths` | Whole number | `100` | Number of lineages to simulate. |
| `t_max` | Number | `100` | Total time of the simulation. |
| `n_steps` | Whole number | `500` | Number of time steps. |

You must give `alpha` and `sigma2`. The other arguments have default
values.

The function returns a list with five items:

| Item | Contents |
|----|----|
| `time` | A vector with the time points. Its length is `n_steps + 1`. |
| `x` | A matrix with the trait values. Each row is one time point. Each column is one lineage. |
| `alpha` | The value of `alpha` that you used. |
| `sigma2` | The value of `sigma2` that you used. |
| `theta` | The value of `theta` that you used. |

The list keeps the parameter values, so a plot function can read them
later.

The function divides `t_max` by `n_steps` to get the step size, `dt`.
Then it makes an empty matrix with one row for each time point and one
column for each lineage. It puts the start value `x0` in the first row.

Each step uses two values: `decay` and `sd_step`.

- `decay` tells how much of the distance to θ remains after one step. A
  large α gives a small `decay`. The trait then moves back to θ quickly.
- `sd_step` is the standard deviation of the random change in one step.

When α \> 0, the function uses these equations:

    decay = exp(-alpha * dt)
    sd_step = sqrt(sigma2 / (2 * alpha) * (1 - exp(-2 * alpha * dt)))

When α = 0, the equation for `sd_step` divides by 0. Thus the function
uses the Brownian motion values instead:

    decay = 1
    sd_step = sqrt(sigma2 * dt)

For each step, the function calculates the next trait value of all
lineages together:

    next value = theta + (current value - theta) * decay + random change

The first part pulls the trait to θ. The second part adds random change
from a normal distribution with mean 0 and standard deviation `sd_step`.

The size of `dt` changes only how smooth the lines look in a plot.

## Example: simulate and plot

------------------------------------------------------------------------

This example simulates 30 lineages. They start away from the optimum, at
-1.

``` r
set.seed(10)
sim <- simulate_ou(alpha = 0.5, sigma2 = 0.05, x0 = -1, n_paths = 30)

matplot(
  sim$time,
  sim$x,
  type = "l",
  lty = 1,
  col = rgb(0, 0, 0, 0.2),
  xlab = "Time",
  ylab = "Trait",
  las = 1,
  bty = "l"
)

abline(h = sim$theta, col = "blue", lwd = 2)

# calculate stationary variance
eta <- sim$sigma2 / (2 * sim$alpha)

abline(h = sim$theta + c(-2, 2) * sqrt(eta), col = "red", lty = 2)
```

![](index_files/figure-commonmark/unnamed-chunk-2-1.png)

The solid blue line shows θ. The dashed red lines show θ ± 2 standard
deviations of the stationary distribution. After some time, most
lineages stay between the dashed lines.

## Example: plot with ggplot2

------------------------------------------------------------------------

To use ggplot2, change the matrix to a long data frame first:

``` r
library(ggplot2)

df <- data.frame(
  time = rep(sim$time, ncol(sim$x)),
  trait = as.vector(sim$x),
  lineage = factor(rep(seq_len(ncol(sim$x)), each = length(sim$time)))
)

ggplot(df, aes(time, trait, group = lineage)) +
  geom_line(alpha = 0.3) +
  geom_hline(yintercept = sim$theta, colour = "blue", linewidth = 1) +
  geom_hline(yintercept = sim$theta + c(-2, 2) * sqrt(eta),
             colour = "red", linetype = "dashed") +
  labs(x = "Time", y = "Trait") +
  theme_classic()
```

![](index_files/figure-commonmark/unnamed-chunk-3-1.png)

## Things to try

------------------------------------------------------------------------

**Change α only.** Keep `sigma2` the same and increase `alpha`. The
lineages go back to θ more quickly, and the band around θ becomes
narrower.

**Change σ² only.** Keep `alpha` the same and increase `sigma2`. The
lines become more irregular, and the band becomes wider.

**Get the same η in two ways.** If you multiply α and σ² by the same
number, η does not change. For example, these two simulations both have
η = 0.1. The plot shows them side by side:

``` r
slow <- simulate_ou(alpha = 0.05, sigma2 = 0.01) # slow change, weak selection
fast <- simulate_ou(alpha = 0.5,  sigma2 = 0.10) # fast change, strong selection

band <- 2 * sqrt(0.1)
par(mfrow = c(1, 2), mar = c(4, 4, 2, 1))
for (sim_i in list(slow, fast)) {
  matplot(sim_i$time, sim_i$x, type = "l", lty = 1,
          col = rgb(0, 0, 0, 0.15), ylim = c(-2, 2),
          xlab = "Time", ylab = "Trait", las = 1, bty = "l")
  abline(h = 0, col = "red", lwd = 2)
  abline(h = c(-band, band), col = "red", lty = 2)
}
```

![](index_files/figure-commonmark/unnamed-chunk-4-1.png)

Both groups of lineages have the same long-term spread. But the lines
look different. In `slow` (left), the lineages move slowly and stay away
from θ for a long time. In `fast` (right), the lineages change all the
time, but selection pulls them back quickly. If you only measure the
spread of trait values, you cannot see this difference. An OU model can
find it, because it estimates α and σ² separately.

## Limits

------------------------------------------------------------------------

- The lineages are independent. **The function does not simulate
  evolution along a phylogenetic tree**. Thus, it is for teaching and
  for figures. It is not for tests of comparative methods on real trees.
- All lineages have the same α, σ² and θ. The function does not simulate
  models with more than one optimum.
- The function does not check its arguments. If α is negative, the
  results are not correct.
