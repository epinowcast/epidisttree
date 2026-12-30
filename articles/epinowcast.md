# epidisttree, epinowcast and EpiNow2

## 1 Introduction

This page is for users of `epinowcast` or `EpiNow2` who also have a line
list (for a first fit, see the [getting started
article](https://epidisttree.epinowcast.org/articles/epidisttree.html)).

`epinowcast` ([Abbott et al. 2024](#ref-epinowcast)) and `epidisttree`
deal with many of the same surveillance biases, such as reporting
delays, right truncation and missing dates. `epinowcast` follows an
epidemic over time from counts, and does much more than nowcast. It
estimates incidence, reporting delays, growth and reproduction numbers
in one model, and forecasts. It corrects for reporting delays, right
truncation, missing dates and cases that are never reported. You can
choose its delay, infection and observation models, and give each a
formula with covariates, random effects and changes over time. `EpiNow2`
([Abbott et al. 2026](#ref-epinow2)) estimates infections, reproduction
numbers and growth rates from case counts, and forecasts. `epidisttree`
estimates the delays and true dates of the people in a line list (Table
[2.1](#tab:compare)).

## 2 The models side by side

|  | `epinowcast` | `EpiNow2` | `epidisttree` |
|----|----|----|----|
| Data | Counts by date of event and date of report. | Counts by date. | Each person’s dates. |
| Main results | Nowcasts, incidence, reproduction numbers, reporting delays and forecasts. | Infections, reproduction numbers, growth rates and forecasts. | Delays, true dates and pathway probabilities. |
| Delays | The delay from event to report. It can differ by group, over time and by day of the week, and need not follow a named distribution. | Given with uncertainty. The delay to report can be estimated from past snapshots of the counts. | Several delays linked by shared events, with covariates. |
| Wrong dates | Taken as correct. | Taken as correct. | Each recorded date has a probability of being wrong. |
| Missing dates | Cases with a date of report and no date of event. | Not modelled. | Any date of a person. |
| Incidence | Modelled, with a renewal process as an option. | Modelled, with a renewal process by default. | A smooth curve for the dates of first events, used as a prior. |

Table 2.1: `epinowcast`, `EpiNow2` and `epidisttree`. {.table}

## 3 Where the models differ

### 3.1 What each can nowcast

`epinowcast` nowcasts counts. It estimates how many events have
happened, including those of people nobody has reported yet. `EpiNow2`
also corrects recent counts for cases still to be reported.

`epidisttree` nowcasts the line list.
[`epidisttree_projected_draws()`](https://epidisttree.epinowcast.org/reference/epidisttree_projected_draws.md)
gives the dates still to be reported for each person already in it, such
as a death or a discharge. It does not add people who are not in the
line list yet (see the [real-time
article](https://epidisttree.epinowcast.org/articles/real-time.html#project)).

### 3.2 Delays that change over time

`epinowcast` models a reporting delay that changes over time or by day
of the week, by date of event and by date of report. In `epidisttree` a
delay can change with a covariate, such as the two-month period of a
person’s first date (see the [Ebola article on delays over
time](https://epidisttree.epinowcast.org/articles/ebola-covariates.html)).
It has no effect of the day of report.

## 4 Using them together

### 4.1 An incidence curve for epidisttree

A curve from `epinowcast` or `EpiNow2` can be the prior for the dates of
first events. Give a data frame with columns `date` and `incidence` as
the `root_curve` argument of
[`as_epidist_tree_model()`](https://epidisttree.epinowcast.org/reference/as_epidist_tree_model.md).

- It must be the incidence of the first event, such as cases by date of
  onset.
- It must be positive on every day the first event could fall on.
- Only its shape is used, and it is treated as known.

### 4.2 Delays for EpiNow2

[`epidisttree_delay_parameter_draws()`](https://epidisttree.epinowcast.org/reference/epidisttree_delay_parameter_draws.md)
gives posterior draws of each delay’s parameters. Their means and
standard deviations can be the priors of a delay in `EpiNow2`. There is
no function for this step. Set the maximum of the delay in `EpiNow2` to
the `max_delay` of the fit.

## 5 When to use each

Use `epinowcast` to estimate how many cases there were this week, or
when the reporting delay changes over time or by day of the week.

Use `EpiNow2` when you have counts by date alone and want infections,
reproduction numbers or forecasts.

Use `epidisttree` when you have a line list and want its delays or the
true dates of its people.

## References

Abbott, Sam, Joel Hellewell, Katharine Sherratt, et al. 2026. *EpiNow2:
Estimate Real-Time Case Counts and Time-Varying Epidemiological
Parameters*. <https://doi.org/10.5281/zenodo.3957489>.

Abbott, Sam, Adrian Lison, Sebastian Funk, et al. 2024. *Epinowcast:
Flexible Hierarchical Nowcasting*.
<https://doi.org/10.5281/zenodo.5637165>.
