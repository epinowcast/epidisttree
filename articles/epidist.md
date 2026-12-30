# epidisttree and epidist

## 1 Introduction

This page is for users who know `epidist` and are choosing between its
models and `epidisttree` (for a first fit, see the [getting started
article](https://epidisttree.epinowcast.org/articles/epidisttree.html)).

`epidist` ([Howes et al. 2026](#ref-epidist)) estimates delays from
pairs of dates. `epidisttree` is an `epidist` model for several linked
delays, where dates can be wrong or missing (Table [2.1](#tab:compare)).

## 2 The models side by side

|  | `epidist` | `epidisttree` |
|----|----|----|
| A row is | A delay with both dates recorded. | A person, with any of their dates recorded. |
| Delays | One, or several in one fit that can share parameters. Each pair of dates is treated as independent. | Several, linked by the events they share. |
| Wrong dates | Taken as correct. | Each recorded date has a probability of being wrong. |
| Missing dates | Both dates are needed. | The date is estimated from the person’s other dates. |
| Censored dates | Each date is known to a window. | Each date is known to a day or a range of days. |
| Events still to come | The delay is left out, and right truncation corrects for it. | The event is kept as not yet recorded, which is right censoring. |
| Exact event times | Sampled in the [latent model](https://epidist.epinowcast.org/articles/model.html#the-latent-model), summed out in the [marginal model](https://epidist.epinowcast.org/articles/model.html#the-marginal-model). | Summed out by default, or sampled with [`as_epidist_tree_latent_model()`](https://epidisttree.epinowcast.org/reference/as_epidist_tree_latent_model.md). |
| Published estimates | Combined in the [meta model](https://epidist.epinowcast.org/articles/model.html#the-meta-model). | Not used. |

Table 2.1: The `epidist` models and `epidisttree`. {.table}

## 3 Where the models differ

### 3.1 Events that have not happened yet

Let \\T\\ be the day the line list was extracted. In `epidist` a delay
is in the data only if it ended by \\T\\. Each delay is divided by the
probability that it ended by \\T\\, which corrects this right
truncation.

In `epidisttree` a person is in the line list whether or not their later
events have happened. An event with no date is either missing or falls
after \\T\\, and the model allows for both. This corrects the delays for
right censoring, and uses the people whose events are still to come.

Some line lists hold only people who have had a certain event, such as
hospital admission. Name that event with `entry`, and each person is
divided by the probability that it happened by \\T\\. With one delay
that ends in the entry event, this is the `epidist` correction (see the
[model
article](https://epidisttree.epinowcast.org/articles/model.html#entry)).

### 3.2 One delay or several

With one delay, both dates recorded and no errors, `epidisttree` gives
each delay the same daily probability as the marginal model. It also
models when first events happen, which `epidist` does not.

With several delays, `epidist` cannot use one date to check another,
whether they are fitted separately or together. `epidisttree` can,
because a wrong date may not fit the person’s other dates. It sums over
every possible set of true dates (see the [joint delays
article](https://epidisttree.epinowcast.org/articles/joint-delays.html)
for how long each takes to fit).

## 4 What epidisttree uses from other packages

- `epidist` fits the model through
  [`epidist::epidist()`](https://epidist.epinowcast.org/reference/epidist.html),
  and gives the delay families, their default priors, summaries of
  delays and the plot style.
- `primarycensored` ([Abbott et al. 2026](#ref-primarycensored)) gives
  the daily probabilities of each delay when both events are known only
  to the day ([Park et al. 2024](#ref-park2024estimating)).
- `brms` ([Bürkner 2017](#ref-brms)) gives every parameter a formula,
  with covariates, smooths and random effects, and supports
  [`loo::loo()`](https://mc-stan.org/loo/reference/loo.html) and
  [`brms::pp_check()`](https://mc-stan.org/bayesplot/reference/pp_check.html).

A delay can be lognormal, gamma, Weibull, exponential or generalised
gamma, the families that both `epidist` and `primarycensored` support.
If you use `epidisttree`, please also cite `epidist` and
`primarycensored`.

## 5 When to use each

Use `epidist` for one delay whose dates you trust.

Use `epidisttree` when delays share events, when dates are wrong or
missing, or when some events have not happened yet.

## References

Abbott, Sam, Sam Brand, James Mba Azam, Carl Pearson, Sebastian Funk,
and Kelly Charniga. 2026. *Primarycensored: Primary Event Censored
Distributions*. <https://doi.org/10.5281/zenodo.13632839>.

Bürkner, Paul-Christian. 2017. “brms: An R Package for Bayesian
Multilevel Models Using Stan.” *Journal of Statistical Software* 80 (1):
1–28. <https://doi.org/10.18637/jss.v080.i01>.

Howes, Adam, Sang Woo Park, and Sam Abbott. 2026. *Epidist: Estimate
Epidemiological Delay Distributions with ’Brms’*.
<https://doi.org/10.5281/zenodo.14213017>.

Park, Sang Woo et al. 2024. “Estimating Epidemiological Delay
Distributions for Infectious Diseases.” *medRxiv*, ahead of print.
<https://doi.org/10.1101/2024.01.12.24301247>.
