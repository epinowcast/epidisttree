# Getting started with epidisttree

Line lists record several dates for each person, such as symptom onset,
report, hospital admission and death. Some of these dates are missing
and some are wrong. During an outbreak, some events have not happened by
the extraction date, so delays into them are cut off (*right
censoring*), and people whose entry event is after it are left out
(*right truncation*). `epidisttree` estimates the delays between events
while allowing for all three. It also gives the probability that each
recorded date is wrong and a posterior for every true date.

This vignette is for anyone fitting `epidisttree` for the first time. It
simulates a line list, fits the model and checks the estimates against
the truth. The [model
schematic](https://epidisttree.epinowcast.org/articles/model.html#overview)
shows these pieces for one person, and
[`vignette("model")`](https://epidisttree.epinowcast.org/articles/model.md)
gives the maths.

You will need:

- `epidisttree`, `epidist`, `ggplot2`, `ggdist`, `dplyr` and `tidyr`
  installed;
- a few minutes for the model to fit.

Code

``` r

library(epidisttree)
library(epidist)
library(dplyr)
library(tidyr)
library(ggplot2)
library(ggdist)
set.seed(101)
```

## 1 Specify the delays

We consider two *pathways*, the sets of events a person can have. In the
community pathway people have an onset and a report. In the hospital
pathway they also have a hospital admission and a death. Each row of
[`epidisttree_delays()`](https://epidisttree.epinowcast.org/reference/epidisttree_delays.md)
is a delay between two events, with the pathways it applies to.

Code

``` r

delays <- epidisttree_delays(
  from = c("onset", "onset", "hosp"),
  to = c("report", "hosp", "death"),
  pathway = list(c("community", "hospital"), "hospital", "hospital")
)
delays |>
  select(from, to, name)
#>    from     to        name
#> 1 onset report onsetreport
#> 2 onset   hosp   onsethosp
#> 3  hosp  death   hospdeath
```

The onset to report delay applies to both pathways and has one set of
parameters. If it differed between pathways we would say so in its
formula, for example `mu ~ pathway`.

## 2 Simulate a line list

We simulate a line list whose dates can be wrong or missing, and whose
later events are cut off by the extraction date.
[`simulate_epidisttree()`](https://epidisttree.epinowcast.org/reference/simulate_epidisttree.md)
draws true event dates and then records them with errors and missing
dates.

Code

``` r

truth <- data.frame(
  delay = c("onset to report", "onset to hosp", "hosp to death"),
  mean = c(3, 4, 8),
  sd = c(2, 2, 4),
  stringsAsFactors = FALSE
)
sim <- simulate_epidisttree(
  1000, delays,
  mean = pull(truth, mean), sd = pull(truth, sd),
  start = as.Date("2025-01-01"), end = as.Date("2025-03-01"),
  pgrowth = 0.02, pmiss = 0.2, perror = 0.05,
  obs_date = as.Date("2025-03-01"), max_delay = 25
)
head(sim$observed)
#>   id   pathway      onset       hosp     report      death
#> 1  1  hospital 2025-02-14 2025-02-18 2025-02-15 2025-02-24
#> 2  2 community 2025-02-28       <NA>       <NA>       <NA>
#> 3  3  hospital       <NA> 2025-01-30 2025-01-28 2025-02-04
#> 4  4 community 2025-01-30       <NA>       <NA>       <NA>
#> 5  5  hospital 2025-02-20 2025-02-26       <NA>       <NA>
#> 6  6 community 2025-02-18       <NA> 2025-02-19       <NA>
```

Each date is missing with probability 0.2 and wrong with probability
0.05. We draw each wrong date uniformly over the outbreak. The line list
is extracted on 1 March, so some events have not happened yet. We
simulate lognormal delays, but
[`simulate_epidisttree()`](https://epidisttree.epinowcast.org/reference/simulate_epidisttree.html)
supports any family that `epidist` supports.
[`epidisttree_family()`](https://epidisttree.epinowcast.org/reference/epidisttree_family.html)
sets a different family for each delay.

Some dates are missing and, in the hospital pathway, some later events
have not happened by 1 March. The simulation also returns the true dates
and which recorded dates are wrong.

Code

``` r

events <- c("onset", "report", "hosp", "death")
sim$error |>
  select(all_of(events)) |>
  colSums(na.rm = TRUE)
#>  onset report   hosp  death
#>     49     34     12     16
```

111 of the 2124 recorded dates are wrong, about one in twenty as
simulated.

## 3 Prepare the data

[`as_epidist_tree_model()`](https://epidisttree.epinowcast.org/reference/as_epidist_tree_model.md)
converts the line list into an `epidist` model object. We give the
pathway column, the date the line list was extracted (`obs_date`) and
`date_min`, the first day a wrong date can fall on.

Code

``` r

data <- as_epidist_tree_model(
  sim$observed, delays,
  pathway = "pathway",
  obs_date = as.Date("2025-03-01"), date_min = as.Date("2025-01-01"),
  id = "id"
)
```

By default we assume that a wrong date is equally likely to fall on any
day from `date_min` to `obs_date`. We also assume that the date of each
person’s first event follows a smooth curve over time, which is
estimated with the delays. Each delay has a longest possible value,
`max_delay`, set by default from its recorded delays. Here these are 15
days for onset to report, 15 days for onset to hosp and 24 days for hosp
to death.

To read more:

- [`?as_epidist_tree_model`](https://epidisttree.epinowcast.org/reference/as_epidist_tree_model.md)
  for `date_min` and `max_delay`;
- the [real-time
  article](https://epidisttree.epinowcast.org/articles/real-time.html)
  for how `obs_date` handles events that have not happened yet;
- the [model
  vignette](https://epidisttree.epinowcast.org/articles/model.html#root)
  for the curve and how to change it;
- the [growth-rates
  article](https://epidisttree.epinowcast.org/articles/growth-rates.html)
  for when a flat prior in place of the curve gives the same delays.

## 4 Fit the model

We now fit the model. It estimates every delay, and the probabilities
that a date is missing or wrong, at the same time.

Code

``` r

fit <- epidist(
  data,
  formula = mu ~ 1,
  family = lognormal(),
  chains = 2, cores = 2, iter = 1000, refresh = 0
)
```

We fit lognormal delays, with an intercept for each parameter
(`mu ~ 1`). We run two short chains to keep this vignette quick. For an
analysis, run more chains and iterations.

To read more:

- [`epidisttree_family()`](https://epidisttree.epinowcast.org/reference/epidisttree_family.html)
  to give each delay its own family;
- the [README](https://epidisttree.epinowcast.org/#installation) for the
  `cmdstanr` backend, which needs CmdStan and gives other algorithms
  such as `algorithm = "pathfinder"`;
- [`brms::threading()`](https://paulbuerkner.com/brms/reference/threading.html)
  to run each chain on several cores. It helps for large line lists,
  about 1.3 times faster at 7000 cases in our runs, and slows small
  ones, about 0.6 times as fast at 500 cases.

We then check that the chains agree.

Code

``` r

summary(fit)
#>  Family: tree
#>   Links: mu = identity; lroot = identity; sigma = log; muonsethosp = identity; sigmaonsethosp = log; muhospdeath = identity; sigmahospdeath = log; perror = logit; pmiss = logit
#> Formula: y | vreal(n) + vint(edt_pathway, edt_tobs, edt_tcens, edt_tref, edt_win, edt_ewin, edt_d1, edt_d2, edt_d3, edt_d4, edt_stratum, edt_curve, edt_u1, edt_u2, edt_u3, edt_u4, edt_paths, edt_unit) ~ 1
#>          lroot ~ s(root_day, k = 4)
#>          sigma ~ 1
#>          muonsethosp ~ 1
#>          sigmaonsethosp ~ 1
#>          muhospdeath ~ 1
#>          sigmahospdeath ~ 1
#>          perror ~ 1
#>          pmiss ~ 1
#>          perroronset = 0
#>          perrorhosp = 0
#>          perrorreport = 0
#>          perrordeath = 0
#>          pmissonset = 0
#>          pmisshosp = 0
#>          pmissreport = 0
#>          pmissdeath = 0
#>          ppathhospital = 0
#>    Data: structure(list(y = c(1L, 1L, 1L, 1L, 1L, 1L, 1L, 1 (Number of observations: 782)
#>   Draws: 2 chains, each with iter = 1000; warmup = 500; thin = 1;
#>          total post-warmup draws = 1000
#>
#> Smoothing Spline Hyperparameters:
#>                        Estimate Est.Error l-95% CI u-95% CI Rhat Bulk_ESS
#> sds(lroot_sroot_day_1)     0.52      0.45     0.02     1.64 1.00      280
#>                        Tail_ESS
#> sds(lroot_sroot_day_1)      356
#>
#> Regression Coefficients:
#>                          Estimate Est.Error l-95% CI u-95% CI Rhat Bulk_ESS
#> Intercept                    0.94      0.03     0.89     1.00 1.00      847
#> sigma_Intercept             -0.45      0.04    -0.53    -0.36 1.00      908
#> muonsethosp_Intercept        1.26      0.03     1.20     1.32 1.00     1178
#> sigmaonsethosp_Intercept    -0.80      0.06    -0.91    -0.69 1.00      881
#> muhospdeath_Intercept        1.98      0.03     1.92     2.03 1.00     1034
#> sigmahospdeath_Intercept    -0.90      0.06    -1.01    -0.79 1.00     1026
#> perror_Intercept            -2.85      0.12    -3.11    -2.63 1.00      776
#> pmiss_Intercept             -1.33      0.06    -1.45    -1.23 1.01      787
#> lroot_Intercept              0.00      0.00     0.00     0.00   NA       NA
#> lroot_sroot_day_1            4.13      0.80     2.56     5.98 1.00      520
#>                          Tail_ESS
#> Intercept                     801
#> sigma_Intercept               534
#> muonsethosp_Intercept         735
#> sigmaonsethosp_Intercept      790
#> muhospdeath_Intercept         645
#> sigmahospdeath_Intercept      785
#> perror_Intercept              703
#> pmiss_Intercept               611
#> lroot_Intercept                NA
#> lroot_sroot_day_1             233
#>
#> Further Distributional Parameters:
#>               Estimate Est.Error l-95% CI u-95% CI Rhat Bulk_ESS Tail_ESS
#> perroronset       0.00      0.00     0.00     0.00   NA       NA       NA
#> perrorhosp        0.00      0.00     0.00     0.00   NA       NA       NA
#> perrorreport      0.00      0.00     0.00     0.00   NA       NA       NA
#> perrordeath       0.00      0.00     0.00     0.00   NA       NA       NA
#> pmissonset        0.00      0.00     0.00     0.00   NA       NA       NA
#> pmisshosp         0.00      0.00     0.00     0.00   NA       NA       NA
#> pmissreport       0.00      0.00     0.00     0.00   NA       NA       NA
#> pmissdeath        0.00      0.00     0.00     0.00   NA       NA       NA
#> ppathhospital     0.00      0.00     0.00     0.00   NA       NA       NA
#>
#> Draws were sampled using sampling(NUTS). For each parameter, Bulk_ESS
#> and Tail_ESS are effective sample size measures, and Rhat is the potential
#> scale reduction factor on split chains (at convergence, Rhat = 1).
```

The parameters of the second and third delays are suffixed with their
names, `onsethosp` and `hospdeath`. The largest R-hat is 1.01, so the
chains agree. The root curve has the lowest effective sample sizes, so
check them there first.

## 5 Delays

We now check how well the model recovers the delays we simulated. We
draw each delay’s parameters from the fit, with its mean and standard
deviation.

Code

``` r

draws <- epidisttree_delay_summary_draws(fit)
head(draws)
#> # A tibble: 6 × 13
#>    .row .chain .iteration .draw delay    from  to    delay_pathways family    mu
#>   <int>  <int>      <int> <int> <chr>    <chr> <chr> <chr>          <chr>  <dbl>
#> 1     1      1          1     1 onset t… onset repo… community, ho… logno… 0.941
#> 2     1      1          2     2 onset t… onset repo… community, ho… logno… 0.893
#> 3     1      1          3     3 onset t… onset repo… community, ho… logno… 0.910
#> 4     1      1          4     4 onset t… onset repo… community, ho… logno… 0.936
#> 5     1      1          5     5 onset t… onset repo… community, ho… logno… 0.942
#> 6     1      1          6     6 onset t… onset repo… community, ho… logno… 0.954
#> # ℹ 3 more variables: sigma <dbl>, mean <dbl>, sd <dbl>
```

We plot the posterior density of each delay’s parameters, with the
values we simulated as dashed lines.

Code

``` r

plot(draws, true_values = truth)
```

![Posterior density of each delay's parameters, with the median and 90%
credible interval. The dashed lines show the values used to simulate the
data.](figures/epidisttree-param-plot-1.png)

Figure 5.1: Posterior density of each delay’s parameters, with the
median and 90% credible interval. The dashed lines show the values used
to simulate the data.

The true mean of every delay sits within its 90% credible interval
(Figure [5.1](#fig:param-plot)).

We can also plot the delay distributions these parameters imply.

Code

``` r

plot(draws, type = "delay", true_values = truth)
```

![Posterior density of each continuous delay, with its median and 90%
credible interval. The dashed lines show the delays used to simulate the
data.](figures/epidisttree-delay-plot-1.png)

Figure 5.2: Posterior density of each continuous delay, with its median
and 90% credible interval. The dashed lines show the delays used to
simulate the data.

`type = "delay"` plots each delay before daily censoring. The draws are
in the long format of `tidybayes`, so `ggdist` and `tidybayes` summaries
work on them directly.

[`epidisttree_prob_draws()`](https://epidisttree.epinowcast.org/reference/epidisttree_prob_draws.html)
gives draws of the probabilities that a date is wrong or missing. The
[missing and wrong dates
article](https://epidisttree.epinowcast.org/articles/missing-and-wrong-dates.html)
plots them and shows how to let them differ by event or covariate.

## 6 Correct the dates

The model also gives each person’s true dates, including those that are
missing or wrong. We draw them from the fit. Each draw gives every
person a full set of dates that fit together.

Code

``` r

draws <- epidisttree_date_draws(fit, data, ndraws = 100)
head(draws)
#> # A tibble: 6 × 10
#>    .row .chain .iteration .draw    id pathway  event recorded   date       error
#>   <int>  <int>      <int> <int> <int> <chr>    <chr> <date>     <date>     <lgl>
#> 1     1     NA         NA     1     1 hospital onset 2025-02-14 2025-02-14 FALSE
#> 2     1     NA         NA     2     1 hospital onset 2025-02-14 2025-02-14 FALSE
#> 3     1     NA         NA     3     1 hospital onset 2025-02-14 2025-02-14 FALSE
#> 4     1     NA         NA     4     1 hospital onset 2025-02-14 2025-02-14 FALSE
#> 5     1     NA         NA     5     1 hospital onset 2025-02-14 2025-02-14 FALSE
#> 6     1     NA         NA     6     1 hospital onset 2025-02-14 2025-02-14 FALSE
```

Each row is one person, event and draw, with the sampled true `date` and
whether the recorded date is wrong in that draw (`error`).

### 6.1 One person

We start with one person, to see how their dates vary from draw to draw.

Click to expand for code to plot one person’s dates

Code

``` r

one_id <- first(pull(draws, id))
m <- 10
person <- draws |>
  filter(id == one_id, .draw %in% head(unique(.draw), m))
p_linelist <- person |>
  ggplot(aes(x = date, y = factor(.draw), colour = event)) +
  geom_point(na.rm = TRUE) +
  labs(x = "Date", y = "Draw", colour = "Event")
```

Code

``` r

p_linelist
```

![One person's true dates in each of 10 posterior
draws.](figures/epidisttree-linelist-1.png)

Figure 6.1: One person’s true dates in each of 10 posterior draws.

4 of this person’s 4 events have the same date in all 10 draws (Figure
[6.1](#fig:linelist)).

We summarise their draws as the probability that each recorded date is
wrong, and the median and 95% interval of each true date.

Code

``` r

summarise_dates <- function(draws) {
  out <- draws |>
    group_by(id, event, recorded) |>
    summarise(
      p_error = mean(error),
      estimate = median(date),
      lower = quantile(date, 0.025, type = 1),
      upper = quantile(date, 0.975, type = 1),
      .groups = "drop"
    )
  return(out)
}
draws |>
  filter(id == one_id) |>
  summarise_dates()
#> # A tibble: 4 × 7
#>      id event  recorded   p_error estimate   lower      upper
#>   <int> <chr>  <date>       <dbl> <date>     <date>     <date>
#> 1     1 death  2025-02-24    0.02 2025-02-24 2025-02-24 2025-02-24
#> 2     1 hosp   2025-02-18    0    2025-02-18 2025-02-18 2025-02-18
#> 3     1 onset  2025-02-14    0    2025-02-14 2025-02-14 2025-02-14
#> 4     1 report 2025-02-15    0.01 2025-02-15 2025-02-15 2025-02-15
```

### 6.2 Everyone

We summarise every person’s draws in the same way, and check how well
the model finds the wrong dates we simulated.

Code

``` r

dates <- summarise_dates(draws)
```

Click to expand for code to match the flags with the simulated errors

Code

``` r

sim_err <- sim$error |>
  select(id, onset, report, hosp, death) |>
  pivot_longer(-id, names_to = "event", values_to = "error")
check <- dates |>
  inner_join(sim_err, by = c("id", "event")) |>
  filter(!is.na(recorded)) |>
  summarise(
    errors = sum(error),
    found = sum(p_error >= 0.5 & error),
    correct = sum(!error),
    false_flags = sum(p_error >= 0.5 & !error)
  )
```

Of the 111 simulated errors, 70 have an error probability of at least
0.5. So do 14 of the 2013 correct dates. Errors that land close to the
true date are hard to detect, as they fit the delays almost as well.

We plot the corrected dates of the people with a likely error.

Code

``` r

plot_epidisttree_dates(draws, obs_date = as.Date("2025-03-01"))
```

![Dates of people with a likely error. Grey crosses are likely wrong
recorded dates, with arrows to their estimates. Estimates and imputed
dates have thin 95% intervals. Open triangles mark events that have
probably not happened by the observation time, the dashed
line.](figures/epidisttree-dates-plot-1.png)

Figure 6.2: Dates of people with a likely error. Grey crosses are likely
wrong recorded dates, with arrows to their estimates. Estimates and
imputed dates have thin 95% intervals. Open triangles mark events that
have probably not happened by the observation time, the dashed line.

Of the 81 people with at least one likely error, Figure
[6.2](#fig:dates-plot) shows the first 30, each wrong date moved to its
estimate.
[`plot_epidisttree_dates()`](https://epidisttree.epinowcast.org/reference/plot_epidisttree_dates.md)
summarises the draws itself. A likely error has an error probability of
at least 0.5, and *not yet happened* marks unrecorded events that
probably had not happened by the observation time.

### 6.3 Imputed line lists

Each draw is one imputed line list. To analyse them, we drop the events
that have not happened by the observation date and put each draw’s dates
in columns.

Code

``` r

imputed <- draws |>
  filter(date <= as.Date("2025-03-01")) |>
  select(.draw, id, pathway, event, date) |>
  pivot_wider(names_from = event, values_from = date)
head(imputed)
#> # A tibble: 6 × 7
#>   .draw    id pathway  onset      hosp       report     death
#>   <int> <int> <chr>    <date>     <date>     <date>     <date>
#> 1     1     1 hospital 2025-02-14 2025-02-18 2025-02-15 2025-02-24
#> 2     2     1 hospital 2025-02-14 2025-02-18 2025-02-15 2025-02-24
#> 3     3     1 hospital 2025-02-14 2025-02-18 2025-02-15 2025-02-24
#> 4     4     1 hospital 2025-02-14 2025-02-18 2025-02-15 2025-02-24
#> 5     5     1 hospital 2025-02-14 2025-02-18 2025-02-15 2025-02-24
#> 6     6     1 hospital 2025-02-14 2025-02-18 2025-02-15 2025-02-24
```

There is no single corrected line list. Run your analysis on each
imputed line list and pool the results, for example with Rubin’s rules
as in `mice::pool()`.

## 7 Check the model

We now replicate the line list from the fit and compare its delays and
recorded shares with the line list. Replicated dates can be missing,
wrong or not yet happened, so comparing them with the line list checks
the whole model.

Code

``` r

pred <- epidisttree_predicted_draws(fit, ndraws = 50)
```

[`epidisttree_predicted_draws()`](https://epidisttree.epinowcast.org/reference/epidisttree_predicted_draws.md)
replicates every person’s recorded dates for a set of posterior draws.
It is the line list version of
[`tidybayes::add_predicted_draws()`](https://mjskay.github.io/tidybayes/reference/add_predicted_draws.html),
which `epidist` uses for [posterior predictive
checks](https://epidist.epinowcast.org/articles/faq.html#how-can-i-perform-posterior-predictive-checks).

Each row is one person, event and draw, with the `recorded` date and its
replicate `.prediction`.

Click to expand for code to plot the checks

Code

``` r

recorded <- filter(pred, .draw == min(.draw))
compare <- function(rep, obs) {
  return(bind_rows(Replicated = rep, Recorded = obs, .id = "data"))
}

delay_days <- function(x, date) {
  out <- x |>
    select(id, .draw, event, date = {{ date }}) |>
    pivot_wider(names_from = event, values_from = date) |>
    transmute(
      .draw,
      `onset to report` = report - onset,
      `onset to hosp` = hosp - onset,
      `hosp to death` = death - hosp
    ) |>
    pivot_longer(
      -.draw,
      names_to = "delay", values_to = "days", values_drop_na = TRUE
    ) |>
    mutate(days = as.numeric(days), delay = factor(delay, unique(delay)))
  return(out)
}
check_delays <- compare(
  delay_days(pred, .prediction), delay_days(recorded, recorded)
)
p_delays_check <- ggplot(
  check_delays,
  aes(x = days, colour = data, group = interaction(data, .draw))
) +
  geom_freqpoly(
    aes(y = after_stat(density)),
    data = filter(check_delays, data == "Replicated"),
    binwidth = 1, alpha = 0.2
  ) +
  geom_freqpoly(
    aes(y = after_stat(density)),
    data = filter(check_delays, data == "Recorded"),
    binwidth = 1, linewidth = 1
  ) +
  facet_wrap(vars(delay), scales = "free_y") +
  coord_cartesian(xlim = c(-5, 30)) +
  labs(x = "Days between recorded dates", y = "Density", colour = NULL) +
  scale_colour_epidist() +
  theme_epidist()

share_recorded <- function(x, date) {
  out <- x |>
    group_by(event, .draw) |>
    summarise(share = mean(!is.na({{ date }})), .groups = "drop")
  return(out)
}
check_missing <- compare(
  share_recorded(pred, .prediction), share_recorded(recorded, recorded)
)
p_missing_check <- ggplot(check_missing, aes(x = share, y = event)) +
  stat_pointinterval(
    aes(colour = data),
    data = filter(check_missing, data == "Replicated")
  ) +
  geom_point(
    aes(colour = data),
    data = filter(check_missing, data == "Recorded"),
    shape = 4, size = 3, stroke = 1.5
  ) +
  scale_y_discrete(limits = rev(c("onset", "report", "hosp", "death"))) +
  labs(x = "Share of dates recorded", y = NULL, colour = NULL) +
  scale_colour_epidist() +
  theme_epidist()
```

Code

``` r

p_delays_check
```

![Days between each pair of recorded dates in the line list (thick line)
and in 50 replicated line lists (thin lines). Wrong dates give the
tails, which are cut off beyond 30
days.](figures/epidisttree-delays-check-1.png)

Figure 7.1: Days between each pair of recorded dates in the line list
(thick line) and in 50 replicated line lists (thin lines). Wrong dates
give the tails, which are cut off beyond 30 days.

The median recorded delay from hospitalisation to death is 7 days, and
the replicates give 6 to 7 days (90% interval), so the recorded median
lies inside the replicates (Figure [7.1](#fig:delays-check)).

Code

``` r

p_missing_check
```

![Share of each event's dates that are recorded, among people whose
pathway includes it. Crosses show the line list and intervals the 50
replicates.](figures/epidisttree-missing-check-1.png)

Figure 7.2: Share of each event’s dates that are recorded, among people
whose pathway includes it. Crosses show the line list and intervals the
50 replicates.

Later events are recorded less often because some have not happened by 1
March (Figure [7.2](#fig:missing-check)). Deaths are recorded for 55% of
people in the hospital pathway, and the replicates give 52% to 58% (90%
interval), so the recorded share lies inside the replicates.

## 8 Learning more

- See
  [`vignette("model")`](https://epidisttree.epinowcast.org/articles/model.md)
  for the likelihood.
- Any distributional parameter takes a `brms` formula, for example
  `brms::bf(mu ~ 1, perror ~ site, muhospdeath ~ age)`.
- Every event shares one error and one missingness probability by
  default. Name an event’s offset in the formula to let it differ, for
  example `brms::bf(mu ~ 1, pmissdeath ~ 1)`.
- For a line list defined by a later event, such as hospital admission,
  give that event as `entry` in
  [`as_epidist_tree_model()`](https://epidisttree.epinowcast.org/reference/as_epidist_tree_model.md).
- See the [Ebola case
  study](https://epidisttree.epinowcast.org/articles/ebola.html) for a
  fit to real data.
- See the [real-time
  article](https://epidisttree.epinowcast.org/articles/real-time.html)
  for fits to the data available at each date of a simulated outbreak,
  with and without the right censoring and truncation adjustment.
- See the [real-time
  article](https://epidisttree.epinowcast.org/articles/real-time.html#project)
  for
  [`epidisttree_projected_draws()`](https://epidisttree.epinowcast.org/reference/epidisttree_projected_draws.md),
  which projects the line list to a later date.

### References
