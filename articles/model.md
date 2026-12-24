# The marginal model

## 1 Introduction

This page is for users who want to know what `epidisttree` assumes and
how it computes the likelihood (for a first fit, see the [getting
started
article](https://epidisttree.epinowcast.org/articles/epidisttree.html)).

### 1.1 What are we going to do

We describe the marginal model, which `epidisttree` fits to the output
of
[`as_epidist_tree_model()`](https://epidisttree.epinowcast.org/reference/as_epidist_tree_model.md):

1.  The delays between events, arranged as a tree.
2.  How true dates become recorded dates: errors, missing dates and the
    observation time.
3.  When each person’s first event happens.
4.  Who is in the line list, and people whose pathway is not known.
5.  The likelihood, and how it is computed.
6.  How the true dates are recovered after the fit.
7.  How the fit projects what is still to be reported (a nowcast).

### 1.2 What you will learn

- What the likelihood assumes about each recorded date.
- How one observation time handles right censoring and right truncation.
- How the model nowcasts the line list, person by person.
- What each part of the model assumes and cannot do, in a box at the end
  of its section.

### 1.3 What might I need to know

The page assumes you know what a delay distribution is and why censoring
and truncation matter (see the `epidist` [model
vignette](https://epidist.epinowcast.org/articles/model.html)).

## 2 Overview

![The model for one person. A: events are linked by delays on a tree
with one root. B: each event has a true date, which is never observed
directly. A recorded date can be correct or wrong, an event can be
missing, and an event can be unrecorded because it has not happened by
the observation time.](figures/model-schematic.svg)

Figure 2.1: The model for one person. A: events are linked by delays on
a tree with one root. B: each event has a true date, which is never
observed directly. A recorded date can be correct or wrong, an event can
be missing, and an event can be unrecorded because it has not happened
by the observation time.

- The events that can happen to a person, such as onset, report,
  hospital admission and death, are linked by delays (Figure
  [2.1](#fig:schematic)). The delays form a tree, in which every event
  after the first follows exactly one earlier event, its *parent*.
- Each event has a true date. A child’s true date is its parent’s true
  date plus a delay drawn from that delay’s distribution.
- The line list holds the recorded dates. A recorded date is either
  correct or wrong. A wrong date can fall on any day in a fixed range.
- An event with no recorded date is missing, has not happened yet, or
  happened after the person’s last contact.
- The first event in a person’s pathway, which every other event follows
  from, is the *root* event. Nothing comes before it to date it from. So
  the model needs a starting assumption about when first events happen,
  by default a smooth curve of how many happen each day. It matters most
  for people whose first date is missing.

People may follow different pathways, such as dying or recovering, and
the pathway may not be known. A line list may also hold only people who
have had one event, its *entry event*, such as hospital admission.

The delay distributions and the error and missingness probabilities are
estimated from what was recorded for everyone in the line list. The
likelihood adds up the probability of the recorded dates over every
possible set of true dates. The true dates and error indicators are
summed out rather than sampled, so only the model parameters are
sampled. The latent model,
[`as_epidist_tree_latent_model()`](https://epidisttree.epinowcast.org/reference/as_epidist_tree_latent_model.md),
samples a time for every event instead (see the [latent model
page](https://epidisttree.epinowcast.org/articles/latent-model.html)).
After the fit, the true dates can be drawn for each person, and so can
the dates still to be reported for them (Section [13](#nowcast)). The
model is fitted through `epidist` ([Howes et al. 2026](#ref-epidist))
and `brms` ([Bürkner 2017](#ref-brms)).

## 3 Notation

Each individual \\i\\ follows a *pathway* \\g_i\\, the set of events
\\\mathcal{E}\_g\\ that can happen to them. For example, a “hospital”
pathway might hold onset, report, hospital admission and death. A
“community” pathway might hold only onset and report. How often people
take each pathway can be of interest in itself, such as the share who
die (Section [8](#pathways)).

Within a pathway the events form a tree.

- There is one root event \\r\\, usually onset, which every other event
  follows from.
- Every other event \\e\\ has one parent \\\pi(e)\\ and is reached from
  it by a delay \\k(e)\\.
- \\\mathcal{C}(e)\\ is the set of events that follow directly from
  \\e\\, its *children*.

Each event has a true date \\t_e\\, counted in whole days. The line list
holds a recorded date \\y_e\\ for some events and nothing for the rest.
The *observation time* \\T\\ is the day the line list was extracted. By
default it is the latest recorded date.

A delay may apply to several pathways. It then has one set of parameters
in all of them. Its parameters can differ between pathways by depending
on a covariate.

In the package,
[`as_epidist_tree_model()`](https://epidisttree.epinowcast.org/reference/as_epidist_tree_model.html)
sets \\T\\.

## 4 The delays between events

Each delay \\k\\ has a continuous distribution with density \\f_k\\. Its
family can be any that both `epidist` and `primarycensored` ([Abbott,
Brand, et al. 2026](#ref-primarycensored)) support. These are the
lognormal, gamma, Weibull, exponential and generalised gamma. Each delay
can have its own family.

Dates are recorded to the day, so the model uses a daily version of each
delay. Let \\p_k(d)\\ be the probability that the child event falls
\\d\\ days after the day of its parent: \\ p_k(d) = \Pr\left(\lfloor
t^\*\_e \rfloor - \lfloor t^\*\_{\pi(e)} \rfloor = d\right), \quad d =
0, \dots, D_k - 1, \tag{4.1} \\ where \\t^\*\\ are the continuous event
times.

This is the probability mass function (pmf) of a delay whose two dates
are each known only to the day, as computed by `primarycensored`. The
parent’s time within its day is uniform by default. Alternatively it
follows exponential growth at rate \\\rho\\. Each delay has its own
maximum \\D_k\\, and its pmf is truncated and normalised over \\0,
\dots, D_k - 1\\. By default \\D_k\\ is `obs_time_threshold` (2 unless
set) times the 95th percentile of the delay between recorded dates, plus
one (see
[`as_epidist_tree_model()`](https://epidisttree.epinowcast.org/reference/as_epidist_tree_model.html)).

**Limits**

A recorded delay longer than its maximum can only be read as a wrong
date.

### 4.1 Delays in a chain

A pathway with several delays chains them along the tree. In Figure
[2.1](#fig:schematic)A the onset to death time is the onset to hospital
admission delay followed by the hospital admission to death delay. Each
delay has its own distribution and parameters.

The likelihood sums over the true date of every event in between, so a
missing or wrong hospital admission date is handled by trying every day
it could have been.

Branches are independent given their parent’s date. The report date and
the hospital admission date both depend on the onset date, but not on
each other.

By default the delays into and out of an event do not share its time
within the day (Section [10.5](#quadrature)).

In the package,
[`epidisttree_family()`](https://epidisttree.epinowcast.org/reference/epidisttree_family.html)
sets each delay’s family, and
[`as_epidist_tree_model()`](https://epidisttree.epinowcast.org/reference/as_epidist_tree_model.html)
sets the distribution of the parent’s time within its day and each
maximum delay.

## 5 How dates are recorded (the observation model)

The line list may hold the right date of an event, a wrong date, a range
of days or nothing. Each row has an observation time \\T\\, and every
piece below is set relative to it.

### 5.1 Wrong dates

A recorded date is correct with probability \\1 - \epsilon\\. Otherwise
it is wrong, and an *error family* sets where it falls. Given a true
date \\t\\ and that the event is recorded, the probability of the
recorded date \\y\\ is \\ \Pr(y \mid t) = (1 - \epsilon)\\ \mathbb{1}(y
= t) + \epsilon\\ f(y \mid t), \tag{5.1} \\ where \\f\\ is the error
family. The error families are:

- `"uniform"`: \\f(y \mid t) = 1 / N\\ over the \\N\\ days from
  `date_min` to the observation time \\T\\, so \\N\\ is set row by row.
  It applies whatever the true date is, so a wrong date can fall on it.
- `"laplace"`: a *kernel*, a curve that is highest next to the true date
  and falls away on each side. A wrong date falls \\k\\ days from \\t\\,
  for \\1 \le \|k\| \le M\\, with probability proportional to
  \\\exp(-\|k\| / s)\\. The scale \\s\\ is in days.
- `"normal"`: as `"laplace"`, with weights \\\exp\\-k^2 / (2
  \sigma_e^2)\\\\ and standard deviation \\\sigma_e\\.

The error family does not depend on the root prior. When a record is
wrong, the root prior and the delays set which true dates are likely.
The days a root can fall on and the range of wrong dates both start at
`date_min`, so changing it changes both.

A kernel allows a wrong date to fall at most \\M\\ days from its true
date, and only between `date_min` and \\T\\. Its weights are rescaled to
sum to one over those days. \\M\\ is where the kernel falls below 1% of
its peak, with its scale at the 90th percentile of its prior.

Several error families form a *mixture*. For example with a uniform and
a Laplace family a wrong date can be near its true date or anywhere in
the range. The weights of the families add up to one, and each family
after the first has a parameter for its log-odds against the first.

The default family is uniform (Figure [5.1](#fig:errors)). `date_min`
defaults to the earliest recorded date less the longest sum of maximum
delays along a path, the furthest a root can fall before a recorded
date.

![The default uniform error family for one recorded date. With
probability \$1 - \epsilon\$ the date is the true date. Otherwise it is
uniform over the \$N\$ days from \`date_min\` to
\$T\$.](figures/model-errors.svg)

Figure 5.1: The default uniform error family for one recorded date. With
probability \\1 - \epsilon\\ the date is the true date. Otherwise it is
uniform over the \\N\\ days from `date_min` to \\T\\.

Figure [5.1](#fig:errors) shows the uniform family: the true date takes
weight \\1 - \epsilon\\ plus \\\epsilon / N\\, and every other day
\\\epsilon / N\\. A longer range makes each wrong date less likely, so
an outlying date is more often explained by a longer delay than by an
error. In the package,
[`epidisttree_family()`](https://epidisttree.epinowcast.org/reference/epidisttree_family.html)
chooses the error family (see the [missing and wrong dates
article](https://epidisttree.epinowcast.org/articles/missing-and-wrong-dates.html)).

**Limits**

One error family covers all of a person’s events. A swapped day and
month fits none of the families.

### 5.2 Dates known to a range of days

Some events are known only to a range of days, such as an onset recorded
as a week. The record then gives a first day \\a\\ and a last day \\b\\
in place of one date. What a record says about the true date is its
*evidence*, the probability of the record for each day the true date
could be.

![Two panels. Panel A has two bar charts of the evidence about the true
date. For a single date one day stands high above a low band over every
day. For a range the seven days from a to b form a flat block of the
same height above the same low band. Panel B shows the days of the range
weighted by the delay to a later report. Their shares rise from 5% on
day a to 21% on day b, and the few days outside the range have small
shares.](figures/model-ranges.svg)

Figure 5.2: A date known to a range of days. A: the evidence about the
true date \\t\\ from a single date \\y\\ and from a range \\a\\ to
\\b\\, under the uniform error family. Every day of the range has the
evidence that the one day \\y\\ has. Every other day has the evidence of
a wrong record, \\\epsilon / N\\. B: the range in A times the
probability of the delay from \\t\\ to a recorded report, scaled to sum
to one. The later days of the range become likelier. The dashed line is
the evidence alone, scaled in the same way. The delay is gamma with mean
5 and standard deviation 3 days. Both panels use \\\epsilon = 0.65\\ and
\\N = 20\\, so that \\\epsilon / N\\ is large enough to see.

#### 5.2.1 What a range means

If the record is right, the true date \\t\\ is one of the days from
\\a\\ to \\b\\. If it is wrong, \\t\\ can be any day, as for a single
date. Under the uniform error family the evidence about \\t\\ from
Equation [(5.1)](#eq:error) becomes \\ (1 - \epsilon)\\ \mathbb{1}(a \le
t \le b) + \epsilon / N. \\ Under a kernel the second term is
\\\epsilon\\ times the mean of \\f\\ over the days of the range. A range
of one day is a single date.

#### 5.2.2 Where the date falls in its range

The record does not favour any day of its range. This is *interval
censoring*: each day has the full evidence of a right record, not a
share of it (Figure [5.2](#fig:ranges)A). The delays and the root prior
then make some days likelier than others. In Figure [5.2](#fig:ranges)B
the delay to a recorded report favours the later days of the range.

#### 5.2.3 In the package

[`as_epidist_tree_model()`](https://epidisttree.epinowcast.org/reference/as_epidist_tree_model.html)
reads the first day from the event’s own column and the last day from
the column that `upper` names for it, or from `<event>_upr` by default
(see the [interval dates
article](https://epidisttree.epinowcast.org/articles/interval-dates.html)).
A last day after the observation time \\T\\ is set to \\T\\. A range
that starts after \\T\\ is an error.

### 5.3 Missing dates and the observation time

An event with no recorded date is either missing or has not happened
yet. The observation time helps to tell the two apart (Figure
[5.3](#fig:obs-time)).

![The observation time and the last contact. For an early case every
event has happened by \$T\$, so an unrecorded date is missing. For a
recent case an unrecorded death may be missing or may not have happened
yet. For a person last contacted at \$C\$, before \$T\$, an unrecorded
death may be missing or may fall on any day after
\$C\$.](figures/model-observation-time.svg)

Figure 5.3: The observation time and the last contact. For an early case
every event has happened by \\T\\, so an unrecorded date is missing. For
a recent case an unrecorded death may be missing or may not have
happened yet. For a person last contacted at \\C\\, before \\T\\, an
unrecorded death may be missing or may fall on any day after \\C\\.

An event that has happened by \\T\\ is unrecorded with probability
\\\mu\\. An event after \\T\\ cannot be recorded. Recorded dates,
correct or not, are on or before \\T\\.

By default every event shares one \\\mu\\ and one \\\epsilon\\. Events
can be missing or wrong at different rates, so each event \\e\\ can move
them by an *offset*, a shift on the logit scale, such as \\\mu_e =
\text{logit}^{-1}(\text{logit}(\mu) + \delta_e)\\ (see the [missing and
wrong dates
article](https://epidisttree.epinowcast.org/articles/missing-and-wrong-dates.html)).
An offset is zero unless it is estimated. Covariates on \\\mu\\ and
\\\epsilon\\ apply to every event, and covariates on an offset to its
event alone.

Each event \\e\\ has an *evidence* function \\\ell_e(t)\\, the
probability of what was recorded for it given its true date \\t\\. For a
recorded event, \\ \ell_e(t) = \mathbb{1}(t \le T)\\ (1 - \mu)
\left\[(1 - \epsilon)\\ \mathbb{1}(y_e = t) +
\frac{\epsilon}{N}\right\]. \tag{5.2} \\ For an unrecorded event, \\
\ell_e(t) = \mu\\ \mathbb{1}(t \le T) + \mathbb{1}(t \> T). \tag{5.3} \\
The second term corrects for right censoring of the delay into that
event. The person is in the line list, but the event has not happened by
\\T\\. It applies to every delay in the pathway, not only the first.

With \\T = \infty\\ there is no right censoring or truncation, and an
unrecorded event can only be missing (see the [real-time
article](https://epidisttree.epinowcast.org/articles/real-time.html)).
The \\\mu\\ terms then do not depend on the true dates, so when pathways
are known \\\mu\\ cannot move the delays, \\\epsilon\\ or the true dates
drawn after the fit.

**Assumptions**

Missingness does not depend on how long ago the event happened. A date
that will be filled in later is therefore read as missing.

### 5.4 People lost to follow-up

Some people are last seen before the line list is extracted. Their *last
contact date* \\C\\ is the last day their events could be recorded (see
the [real-time
article](https://epidisttree.epinowcast.org/articles/real-time.html#contact)).
Events can still happen after \\C\\, but they are not recorded. So an
unrecorded event after \\C\\ says nothing about the delays (Figure
[5.3](#fig:obs-time)).

\\C\\ takes the place of \\T\\ in the evidence for every event, except
in the record of the event that puts the person in the line list
(Section [7](#entry)). For a recorded event, \\ \ell_e(t) = \mathbb{1}(t
\le C)\\ (1 - \mu) \left\[(1 - \epsilon)\\ \mathbb{1}(y_e = t) +
\frac{\epsilon}{N_C}\right\], \tag{5.4} \\ where \\N_C\\ is the number
of days from `date_min` to \\C\\, as a wrong date cannot fall after
\\C\\ either. A kernel is rescaled over the same days. For an unrecorded
event, \\ \ell_e(t) = \mu\\ \mathbb{1}(t \le C) + \mathbb{1}(t \> C).
\tag{5.5} \\ With no last contact date \\C = T\\, and these are
Equations [(5.2)](#eq:ev-obs) and [(5.3)](#eq:ev-miss). In the package,
the `last_contact` argument of
[`as_epidist_tree_model()`](https://epidisttree.epinowcast.org/reference/as_epidist_tree_model.html)
names the column that holds \\C\\.

**Assumptions**

The last contact date depends only on recorded information. The delays
are biased if it depends on when an unrecorded event happened.

## 6 When first events happen (the root event)

The *root event* is the first event in a person’s pathway, which every
other event follows from. It is usually onset. Every other event is
dated by a delay from the event before it, but nothing comes before the
root, so its date needs a prior. The prior matters most when the root
date is missing, as the date is then worked out back from a later one. A
flat prior puts these dates too early while cases grow and too late
while they fall.

![The root curve. A: the default curve over the root window, from
\`date_min\` to \$T\$, against the flat prior, which puts \$1/W\$ on
every day. Recorded root dates inform its shape. B: one row with a
missing root date and a recorded report date. Each possible root day is
weighted by the delay to the report. With the curve it is also weighted
by \$q(s)\$, which is rising here, so later days gain weight. C: a
recorded root date informs the curve at its date. A missing root date
takes its weights from the curve and spreads them over its possible
days.](figures/model-root-curve.svg)

Figure 6.1: The root curve. A: the default curve over the root window,
from `date_min` to \\T\\, against the flat prior, which puts \\1/W\\ on
every day. Recorded root dates inform its shape. B: one row with a
missing root date and a recorded report date. Each possible root day is
weighted by the delay to the report. With the curve it is also weighted
by \\q(s)\\, which is rising here, so later days gain weight. C: a
recorded root date informs the curve at its date. A missing root date
takes its weights from the curve and spreads them over its possible
days.

The prior on the root date is \\q(t_r)\\ (Figure
[6.1](#fig:root-curve)). It is set with `primary`:

- `"curve"`, the default, is a smooth curve over calendar time,
  estimated with the delays.
- `"uniform"` is flat.
- `"expgrowth"` follows exponential growth at rate \\\rho\\.

The curve can instead be fixed, for example at one estimated by
`epinowcast` ([Abbott et al. 2024](#ref-epinowcast)) or `EpiNow2`
([Abbott, Hellewell, et al. 2026](#ref-epinow2)).

The prior is zero outside the *root window*, the \\W\\ days from
`date_min` to \\T\\. With exponential growth, \\ q(t_r) =
\frac{\exp\\\rho (t_r - T)\\}{\sum\_{j = 0}^{W - 1} \exp(-\rho j)}. \\

The bias of a flat prior comes from the direction of the delay. Looking
back from a later event gives the backward delay, which differs from the
forward delay of the model when incidence changes: it is shorter while
cases grow and longer while they fall ([Britton and Scalia Tomba
2019](#ref-britton2019estimation); [Park et al.
2021](#ref-park2021forward), [2024](#ref-park2024estimating)). With a
flat prior the two are the same, which biases the imputed root dates and
the delays.

Neither a flat nor a growth prior can follow an outbreak that rises and
then falls. The default curve can (Figure [6.1](#fig:root-curve)A). It
is shared by everyone, \\ q(t) = \frac{\exp\\\eta(t)\\}{\sum\_{s}
\exp\\\eta(s)\\}, \\ where the sum runs over the root window. The log
curve \\\eta\\ is a smooth of the day counted from `date_min`. By
default it is a thin plate spline with \\k = 8\\ basis functions,
`s(root_day, k = 8, fx = TRUE)`. A root window of four to seven days has
one basis function for each day. The curve’s bends are not penalised, so
there is no standard deviation to estimate. Its \\k - 1\\ terms share a
prior on growth per day (Table [11.1](#tab:priors)). A window of one to
three days is too short for a curve, so the prior is then flat. A long
outbreak with several waves may need a larger \\k\\, such as
`s(root_day, k = 15, fx = TRUE)`. In our simulations of outbreaks
turning over or declining, the curve’s intervals for growth in the last
week nearly always held the true growth.

The curve needs no case counts. The expected number of root events on
day \\t\\, among people who would be in the line list, is proportional
to \\\exp\\\eta(t)\\\\. Given how many people are in the line list, each
person’s root date follows \\q(t)\\ restricted to those who are in it by
\\T\\. This is the likelihood in Section [9](#likelihood), with the
normalisation in Equation [(7.1)](#eq:entry) taken over the curve. Only
the shape of \\\eta\\ enters, so its level is fixed. Rows with a
recorded root date inform the curve at that date. A row with a missing
root date has a range of possible root days, weighted by the curve and
by the delays to its recorded dates (Figure [6.1](#fig:root-curve)B). It
informs the curve only through that spread (Figure
[6.1](#fig:root-curve)C). In the package,
[`as_epidist_tree_model()`](https://epidisttree.epinowcast.org/reference/as_epidist_tree_model.html)
sets the root prior and the curve (see the [growth-rate
article](https://epidisttree.epinowcast.org/articles/growth-rates.html)).

**Limits**

A fixed curve is treated as known. The estimated curve flattens sharp
peaks, and is uncertain near the observation time and when many first
dates are missing. With the default \\k = 8\\ it may miss some waves of
a long outbreak with several. In a steady decline with long delays,
people first recorded in the last weeks with no root date can have it
filled in several days too early on average. It is not a model of
transmission, so use [`EpiNow2`](https://epiforecasts.io/EpiNow2/) or
[`epinowcast`](https://package.epinowcast.org) for incidence.

## 7 Who is in the line list (the entry event)

A line list leaves people out, and the likelihood has to allow for them.
Who is left out depends on how the line list was built.

By default an individual enters the line list at their first recorded
date. This suits a line list that adds events as they are reported. Many
line lists are defined by one event instead. For example, a hospital
line list holds people once they have been admitted. Such a line list is
truncated on its entry event as well.

With such an entry event, each individual’s likelihood is divided by the
probability that their entry event happened by \\T\\, which corrects
this right truncation: \\ \Pr(t\_{\text{entry}} \le T) = \sum\_{u =
0}^{W - 1} q(T - u)\\ F\_{\text{path}}(u), \tag{7.1} \\ where
\\F\_{\text{path}}\\ is the cumulative distribution function (cdf) of
the sum of the delays on the path from the root to the entry event. An
unrecorded entry event must have happened by \\T\\, so its evidence is
zero after \\T\\.

The entry event, or the root event if none is named, is the exception to
the last contact date (Section [5.4](#contact)). Its record is what puts
the person in the line list, so a wrong record of it is limited by \\T\\
and not by \\C\\. A last contact date is known only for people in the
line list, so it does not change the probability of being in it.

**Assumptions**

The line list is defined by the first recorded date or by one entry
event, not by several.

## 8 People whose pathway is not known

An individual’s pathway may not be known. A case with no outcome
recorded by \\T\\ may yet die or recover. The model keeps such people
and estimates how often each pathway is taken (Figure
[8.1](#fig:pathways)).

![Unknown pathways. A: cases branch after onset into died, with
probability \$\pi\_{\text{died}}\$ (the case fatality ratio), and
recovered. At \$T\$ a case known to have died contributes
\$\pi\_{\text{died}}\$, one known to have recovered contributes \$1 -
\pi\_{\text{died}}\$, and one with no outcome yet contributes both,
weighted by the time since onset. B: a person with onset and
hospitalisation recorded and no outcome by \$T\$ could have died or
recovered. Each pathway has a probability and a likelihood, and the
person's likelihood sums the two products. C: the person becomes one row
per possible pathway, each with its own value of the outcome covariate.
The parameters of each row follow from its covariates, and the
likelihood mixes the rows with the pathway
probabilities.](figures/model-pathways.svg)

Figure 8.1: Unknown pathways. A: cases branch after onset into died,
with probability \\\pi\_{\text{died}}\\ (the case fatality ratio), and
recovered. At \\T\\ a case known to have died contributes
\\\pi\_{\text{died}}\\, one known to have recovered contributes \\1 -
\pi\_{\text{died}}\\, and one with no outcome yet contributes both,
weighted by the time since onset. B: a person with onset and
hospitalisation recorded and no outcome by \\T\\ could have died or
recovered. Each pathway has a probability and a likelihood, and the
person’s likelihood sums the two products. C: the person becomes one row
per possible pathway, each with its own value of the outcome covariate.
The parameters of each row follow from its covariates, and the
likelihood mixes the rows with the pathway probabilities.

Such an individual has a set \\\mathcal{G}\_i\\ of *possible pathways*,
those that agree with what is recorded. Pathway \\g\\ has probability
\\\pi_g\\, and these add up to one. Each pathway after the first has a
log-odds against the first, which can depend on covariates. The
likelihood of the individual sums over its possible pathways, \\\sum\_{g
\in \mathcal{G}\_i} \pi_g L\_{i,g}\\, where \\L\_{i,g}\\ is Equation
[(9.1)](#eq:lik) under pathway \\g\\. An individual whose pathway is
known contributes \\\pi\_{g_i} L\_{i,g_i}\\.

With a “died” and a “recovered” pathway, \\\pi\_{\text{died}}\\ is the
case fatality ratio (CFR). A case with no outcome yet counts towards
each pathway in proportion to how likely it is, given the time since
onset and the delay to each outcome. This corrects the CFR in real time
when deaths and recoveries both have dates (see the [cfrnow
article](https://epidisttree.epinowcast.org/articles/cfrnow.html)). If
recoveries are never recorded and deaths can go unreported, a case with
no outcome could be either, and the CFR then depends on the prior for
missing deaths.

A covariate can be derived from the pathway, such as the outcome. For an
individual with several possible pathways it takes a different value
under each. So the individual’s parameters under pathway \\g\\ come from
pathway \\g\\’s value of the covariate.

**Limits**

The pathway probabilities and the missingness of every outcome cannot
all be estimated, as a case with no outcome long after onset may be a
death or a recovery with its date missing. At most one outcome can have
its own missingness, and the other shares \\\mu\\ with the events every
pathway has.

## 9 The likelihood

The likelihood is the probability of what was recorded for a person,
given the parameters. We build it for one individual.

First, multiply the root prior, each delay and each event’s evidence,
and add over every set of true dates: \\ L_i = \sum\_{\\t_e\\} q(t_r)\\
\ell_r(t_r) \prod\_{e \ne r} p\_{k(e)}\\\left(t_e - t\_{\pi(e)}\right)
\ell_e(t_e). \tag{9.1} \\ The error indicators are already summed out in
Equations [(5.2)](#eq:ev-obs) and [(5.3)](#eq:ev-miss).

Second, condition on being in the line list. With an entry event, divide
\\L_i\\ by Equation [(7.1)](#eq:entry).

Third, condition on at least one recorded date. An individual with no
recorded date is not in the line list. So \\L_i\\ is divided instead by
the probability that the entry event happened by \\T\\ and at least one
date is recorded. That is Equation [(7.1)](#eq:entry) less the same sum
with every date unrecorded. There an unrecorded event contributes
\\\mu\\ if it happened by \\T\\ and \\1\\ otherwise. This term is the
same for every individual in a pathway with the same parameters and root
window. With unknown pathways (Section [8](#pathways)) the normalising
term is averaged over every pathway, \\\sum_g \pi_g P_g\\, as any
pathway could have led to the individual being in the line list. With
\\T = \infty\\ it is one less the probability that every event is
missing.

## 10 How the likelihood is computed

The likelihood is a sum over every combination of true dates, which is
too many to add one by one. `epidisttree` gets the same sum faster by
computing Equation [(9.1)](#eq:lik) one event at a time, starting from
the events that nothing follows and working back to the root (Figure
[10.1](#fig:messages)). How much work an event takes depends on what
follows it in the person’s pathway.

- If no other event follows from it, nothing recorded later depends on
  its true date. The sum over that date is then a simple formula
  (Section [10.3](#leaves)).
- If other events follow from it, their records also depend on its true
  date. The sum then has to go through the days one by one (Section
  [10.4](#convolution)).
- The root event is last. Its sum also uses the prior on when first
  events happen (Equation [(10.2)](#eq:root)).

Only days near the recorded dates are summed one by one (Section
[10.2](#grid)), and work that is the same for several people is done
once (Section [10.1](#messages)).

### 10.1 Adding up over the true dates

The sum over every combination of dates splits into one small sum for
each event (Figure [10.1](#fig:messages)).

![Adding up over the true dates for the pathway in the overview. Each
arrow passes back the probability of the dates recorded for an event and
for every event that follows from it, given the day of the event before
it. Nothing follows from the report or the death, so each has a formula.
The root multiplies what it receives by its own evidence and prior, and
sums over its days.](figures/model-messages.svg)

Figure 10.1: Adding up over the true dates for the pathway in the
overview. Each arrow passes back the probability of the dates recorded
for an event and for every event that follows from it, given the day of
the event before it. Nothing follows from the report or the death, so
each has a formula. The root multiplies what it receives by its own
evidence and prior, and sums over its days.

Let \\m_e(s)\\ be the probability of what was recorded for event \\e\\
and for every event that follows from it, given that the event before
\\e\\ fell on day \\s\\. It sums over the delay \\d\\ into \\e\\: \\
m\_{e}(s) = \sum\_{d = 0}^{D\_{k(e)} - 1} p\_{k(e)}(d)\\ \ell_e(s + d)
\prod\_{c \in \mathcal{C}(e)} m\_{c}(s + d). \tag{10.1} \\ The
likelihood is then a sum over the root’s date: \\ L_i = \sum\_{s} q(s)\\
\ell_r(s) \prod\_{c \in \mathcal{C}(r)} m\_{c}(s). \tag{10.2} \\ This is
known as the sum-product algorithm.

Each \\m_e(s)\\ depends only on the gaps between a person’s dates, not
on when in the outbreak they fall. So people with the same gaps, pathway
and covariates share it, and only the sum over the root’s date is done
for each person. People whose dates are near their observation time
share it only with others the same number of days from theirs. People
with the same dates, pathway, covariates and observation time are
combined into one row, whose log-likelihood is multiplied by their
number. The probabilities of each delay (Equation [(4.1)](#eq:pmf)) are
computed once for each set of covariates.

### 10.2 Which days are summed over

Most days in the root window are far from a person’s recorded dates. The
root can only have fallen on one of them if every recorded date after
the root’s is wrong, which is unlikely. So only the days near the
recorded dates are summed one by one, and the rest are added in one step
(Figure [10.2](#fig:grid)).

![Which days are summed over. A: for one person, the days in the shaded
band are summed one by one. The band covers the recorded dates and stops
at \$T\$. A root before or after the band makes every date after it
wrong. Its probability is then the same for every day before the band,
and depends only on the days to \$T\$ after it. B: an event can fall
after the band when nothing is recorded for it or for any event that
follows from it. That probability is one minus the delay's
cdf.](figures/model-grid.svg)

Figure 10.2: Which days are summed over. A: for one person, the days in
the shaded band are summed one by one. The band covers the recorded
dates and stops at \\T\\. A root before or after the band makes every
date after it wrong. Its probability is then the same for every day
before the band, and depends only on the days to \\T\\ after it. B: an
event can fall after the band when nothing is recorded for it or for any
event that follows from it. That probability is one minus the delay’s
cdf.

The days summed one by one run from \\\min_e y_e - h - d\\ to \\\max_e
y_e + h + d\\, over the recorded dates of the events after the root, and
stop at \\T\\. Here \\h\\ is the latest an event can fall after the
root, the longest sum of \\D_k - 1\\ along a path of the pathway, and
\\d\\ is the largest number of delays on such a path.

- Before these days, every event has happened and every date after the
  root’s is wrong. The probability is the same for each root day, so it
  is multiplied by the prior on all of them together.
- After these days, the probability depends only on how many days are
  left to \\T\\.
- If the root’s own recorded date is outside these days, the one day on
  which it is right is added.
- An event can fall after these days if nothing is recorded for it or
  for any event that follows from it. This adds one minus the delay’s
  cdf.

A row with a date known to a range of days (Section [5.2](#intervals))
or a last contact before \\T\\ (Section [5.4](#contact)) sums over every
day of its root window instead.

### 10.3 Events with nothing after them

In Figure [10.1](#fig:messages) no other event follows from the report
or from the death. This depends on the pathway, as hospital admission
would be such an event if death did not follow it. The true date of one
of these events affects only its own delay and its own record. So we can
add up over that date with a formula, and do not need to go through it
day by day.

Let \\F_k\\ be the cdf of the daily delay \\p_k\\, and \\s\\ the day of
the event before it. If the event has a recorded date \\y_e\\, \\ m_e(s)
= (1 - \mu) \left\[(1 - \epsilon)\\ p\_{k}(y_e - s) + \frac{\epsilon}{N}
F\_{k}(T - s)\right\]. \\ The first term is a right record, so the delay
is the gap between the two dates. The second is a wrong one, so the
event only has to have happened by \\T\\. If the event is unrecorded, \\
m_e(s) = \mu F\_{k}(T - s) + 1 - F\_{k}(T - s). \\ The first term is an
event that happened by \\T\\ and was missed, and the rest is one that
had not happened yet. With a last contact date, \\C\\ and \\N_C\\ take
the place of \\T\\ and \\N\\ (Section [5.4](#contact)).

### 10.4 Events in the middle of a pathway

Death follows from hospital admission in Figure [10.1](#fig:messages),
so the record of the death also depends on the day of admission. The
formula above no longer works, and the sum has to go through each day
the admission could have been. Let \\ b_e(t) = \ell_e(t) \prod\_{c \in
\mathcal{C}(e)} m_c(t) \\ be the probability of what was recorded for
the event and for every event that follows from it, if the event fell on
day \\t\\. Equation [(10.1)](#eq:msg) then multiplies \\b_e(t)\\ by the
probability of a delay of \\t - s\\ days and adds up over \\t\\ from
\\s\\ to \\s + D\_{k(e)} - 1\\.

### 10.5 Events shared by several delays

An event that ends one delay and starts another, or starts several, has
one time within its day, which those delays share. By default
(`quad_nodes = 1`) each delay has its own time within the day. The
estimated standard deviations of short delays are then too low when the
shared event is often unrecorded. Set `quad_nodes = 5` when delays have
a standard deviation of about a day or less and a shared event is often
unrecorded (see the [shared events
article](https://epidisttree.epinowcast.org/articles/shared-events.html)
for the size of the bias and how much longer the fit takes).

The bias arises because each daily pmf averages over the time within the
day on its own. If the shared event is unrecorded and dates on at least
two sides of it are recorded, this adds variance to the total delay. The
estimated standard deviations are then too low (Figure
[10.3](#fig:nodes)A).

![An unrecorded event with a record on each side. A: summing each
delay's daily pmf gives the delay into the event and the delay out of it
each their own time within the day, which adds about \$1/12\$ day\$^2\$
of variance to the total delay. B: the event has one time \$u\$ within
its day, and the sum runs over \$Q\$ nodes \$u_j\$ with weights \$g_j\$,
shared by both delays.](figures/model-nodes.svg)

Figure 10.3: An unrecorded event with a record on each side. A: summing
each delay’s daily pmf gives the delay into the event and the delay out
of it each their own time within the day, which adds about \\1/12\\
day\\^2\\ of variance to the total delay. B: the event has one time
\\u\\ within its day, and the sum runs over \\Q\\ nodes \\u_j\\ with
weights \\g_j\\, shared by both delays.

With `quad_nodes` set to \\Q\\, the sum for such an unrecorded event
also runs over \\Q\\ times within its day, \\u_j \in \[0, 1)\\ with
weights \\g_j\\, which all its delays share (Figure
[10.3](#fig:nodes)B). These are the nodes of Gauss-Legendre quadrature,
a rule for integrating with few points. The probability of a delay
between two nodes is the difference of its cdf over a narrow cell around
them. With an exponential growth prior, the weights of the root’s nodes
also follow the growth within the day. All other rows use the daily
probabilities of Equation [(4.1)](#eq:pmf). The latent model,
[`as_epidist_tree_latent_model()`](https://epidisttree.epinowcast.org/reference/as_epidist_tree_latent_model.md),
samples one time for each event, so its delays share it in every row.

**Limits**

If the shared event is recorded, each delay’s pmf is right on its own,
but their product is not quite the joint probability of the dates.
`quad_nodes` does not change this.

## 11 Priors

Every parameter has a default prior (see
[`epidist_prior()`](https://epidist.epinowcast.org/reference/epidist_prior.html)
to list them, and change them with the `prior` argument of
[`epidist()`](https://epidist.epinowcast.org/reference/epidist.html)).
Table [11.1](#tab:priors) gives them for the intercept of each
parameter, on the scale the formula works on and on the natural scale.

| For | Parameter | Scale | Default prior | Natural scale | Median (95% interval) |
|----|----|----|----|----|----|
| Lognormal and generalised gamma delays | `mu` | identity | \\\text{Normal}(1, 1)\\ | \\\exp(\mu)\\ in days, the median of a lognormal delay | 2.7 (0.38 to 19) |
|  | `sigma` | log | \\\text{Normal}(-0.7, 0.4)\\ | sd of the log delay for a lognormal | 0.50 (0.23 to 1.1) |
| Generalised gamma delays | `Q` | identity | \\\text{Normal}(0, 0.5)\\ | shape | 0 (-0.98 to 0.98) |
| Gamma, Weibull and exponential delays | `mu` | log | \\\text{Normal}(1.5, 1)\\ | mean delay in days | 4.5 (0.63 to 32) |
| Gamma and Weibull delays | `shape` | log | \\\text{Normal}(0, 1)\\ | shape | 1 (0.14 to 7.1) |
| Error probability | `perror` | logit | \\\text{Normal}(-3, 1)\\ | probability | 0.047 (0.007 to 0.26) |
| Missingness probability | `pmiss` | logit | \\\text{Normal}(-2, 1.5)\\ | probability | 0.12 (0.007 to 0.72) |
| Intercept of the offset for one event | `perror<event>`, `pmiss<event>` | logit | \\\text{Normal}(0, 1)\\ | multiplies the odds | 1 (0.14 to 7.1) |
| Error kernel scale | `errorscale`, `errorsd` | log | \\\text{Normal}(\log 3, 0.5)\\ | days | 3 (1.1 to 8.0) |
| Error mixture weight | `errortheta<family>` | log-odds | \\\text{Logistic}(0, 1)\\ | weight, with two families | 0.5 (0.025 to 0.975) |
| Pathway probability | `ppath<pathway>` | log-odds | \\\text{Logistic}(0, 1)\\ | probability, with two pathways | 0.5 (0.025 to 0.975) |
| Growth rate | `pgrowth` | identity | \\\text{Normal}(0, 0.25)\\ | per day | 0 (-0.49 to 0.49) |
| Growth of the root curve | `b` of `lroot` | identity | \\\text{Normal}(0, 0.15)\\, on the day where the curve can be steepest | per day | 0 (-0.29 to 0.29) |
| Standard deviation of a root curve smooth without `fx = TRUE` | `sds` of `lroot` | identity | \\\text{Normal}(0, 1)\\, above zero | log curve | 0.67 (0.031 to 2.2) |

Table 11.1: The default priors. The first delay uses the parameter names
as shown, and each later delay adds its own name to them. {.table
style="width:100%;"}

For the root curve, growth of 0.15 a day, one standard deviation of its
prior, doubles incidence every 4.6 days, and growth of 0.3 a day does so
every 2.3 days. This prior is for the curve as a whole, whatever its
basis or \\k\\, so its terms share it. It does not count the bends of a
penalised smooth, Gaussian processes or group effects, which add to it.
An offset is zero unless a formula names it. The curve’s intercept, and
any term that only moves its level, is fixed at zero, as only its shape
matters.

As in `brms`, the effect of a covariate has a flat prior unless you set
one. This includes each level in a formula with no intercept, such as
`pmissoutcome ~ 0 + place`. Always set a prior on the effects of a
covariate on an offset, for example
`prior(normal(0, 1), class = "b", dpar = "pmissoutcome")`. Without one
the posterior can be improper when the data say little about a level. In
real time this happens when every unrecorded outcome of a level could be
still to come or belong to a pathway with no outcome, as for community
cases in the [Ebola real-time
article](https://epidisttree.epinowcast.org/articles/ebola-real-time.html#ebola-other).
The estimates for that level then rest on the prior you set.

## 12 Reconstructing the true dates

The fit gives draws of the parameters but not of the true dates. For
each of these we then draw a set of true dates for each person that fits
those parameters and what was recorded. We draw the first event’s date,
then each later event’s date given the one before it. Each step takes
account of everything recorded for the event and for those that follow
it, so the dates of a person agree with each other.

1.  Work out how well each day fits what was recorded, which is
    \\b_e(t)\\ for every event (Section [10.4](#convolution)).
2.  Draw the first event’s date, with probability proportional to
    \\q(s)\\ b_r(s)\\.
3.  Draw the date of each event that follows, given the date of the
    event before it: \\\Pr(t_e = t\_{\pi(e)} + d) \propto p\_{k(e)}(d)\\
    b_e(t\_{\pi(e)} + d)\\.
4.  Compare each recorded date with the true date drawn for it. If they
    differ, the record is wrong. If they match, it is still wrong with
    probability \\(\epsilon / N) / \\(1 - \epsilon) + \epsilon / N\\\\,
    as a uniform wrong date can fall on the true date. With several
    error families, \\\epsilon\\ here is \\\epsilon\\ times the uniform
    family’s weight, as a kernel never gives the true date.

Each draw is an imputed line list (see
[`epidisttree_date_draws()`](https://epidisttree.epinowcast.org/reference/epidisttree_date_draws.html)).

## 13 Nowcasting the line list

Some events of the people in a line list are still to be reported when
it is extracted. The model projects which of them will be reported by a
later date \\T'\\, and with what dates (Figure [13.1](#fig:nowcast)).

![Nowcasting one person with an onset and a report recorded by \$T\$ and
no death. Each draw gives the death a true date. In draw 1 it falls
between \$T\$ and \$T'\$ and is reported. In draw 2 it falls after
\$T'\$, so it is not reported by then. In draw 3 it fell before \$T\$
and its date is missing, so it stays
unrecorded.](figures/model-nowcast.svg)

Figure 13.1: Nowcasting one person with an onset and a report recorded
by \\T\\ and no death. Each draw gives the death a true date. In draw 1
it falls between \\T\\ and \\T'\\ and is reported. In draw 2 it falls
after \\T'\\, so it is not reported by then. In draw 3 it fell before
\\T\\ and its date is missing, so it stays unrecorded.

For each draw of the parameters, a recorded date is kept as it is. Each
unrecorded event is given a true date \\t_e\\, drawn as in Section
[12](#postprocess). An event that had happened while the person was
followed up was missed, and a later one can still be reported. The date
\\\tilde{y}\_e\\ projected for it is \\ \tilde{y}\_e = \begin{cases} t_e
& \text{with probability } (1 - \mu)(1 - \epsilon) \text{ if } C \< t_e
\le T', \\ \text{a wrong date} & \text{with probability } (1 - \mu)\\
\epsilon \text{ if } C \< t_e \le T', \\ \text{none} & \text{otherwise.}
\end{cases} \\ Here \\C\\ is the last contact date, which is \\T\\ for a
person without one (Section [5.4](#contact)). A wrong date is drawn from
the error family over the days from `date_min` to \\T'\\. An event on or
before \\C\\ stays unrecorded, because it is then missing.

Each draw gives one projected line list. Counting its dates by event and
day gives a nowcast of the counts. With unknown pathways each draw also
gives each person a pathway, so it gives how many of the current cases
will die. A nowcast of counts, as in `epinowcast`, also estimates the
people still to be reported, but does not say which person each event
belongs to (see the [real-time
article](https://epidisttree.epinowcast.org/articles/real-time.html#project)).
In the package,
[`epidisttree_projected_draws()`](https://epidisttree.epinowcast.org/reference/epidisttree_projected_draws.html)
returns the projected line lists.

**Limits**

People who are not yet in the line list are not added. A person past
their last contact date is taken to be followed up again until \\T'\\,
so their events after it can be reported.

## References

Abbott, Sam, Sam Brand, James Mba Azam, Carl Pearson, Sebastian Funk,
and Kelly Charniga. 2026. *Primarycensored: Primary Event Censored
Distributions*. <https://doi.org/10.5281/zenodo.13632839>.

Abbott, Sam, Joel Hellewell, Katharine Sherratt, et al. 2026. *EpiNow2:
Estimate Real-Time Case Counts and Time-Varying Epidemiological
Parameters*. <https://doi.org/10.5281/zenodo.3957489>.

Abbott, Sam, Adrian Lison, Sebastian Funk, et al. 2024. *Epinowcast:
Flexible Hierarchical Nowcasting*.
<https://doi.org/10.5281/zenodo.5637165>.

Britton, Tom, and Gianpaolo Scalia Tomba. 2019. “Estimation in Emerging
Epidemics: Biases and Remedies.” *Journal of the Royal Society
Interface* 16 (150): 20180670. <https://doi.org/10.1098/rsif.2018.0670>.

Bürkner, Paul-Christian. 2017. “brms: An R Package for Bayesian
Multilevel Models Using Stan.” *Journal of Statistical Software* 80 (1):
1–28. <https://doi.org/10.18637/jss.v080.i01>.

Howes, Adam, Sang Woo Park, and Sam Abbott. 2026. *Epidist: Estimate
Epidemiological Delay Distributions with ’Brms’*.
<https://doi.org/10.5281/zenodo.14213017>.

Park, Sang Woo et al. 2021. “Forward-Looking Serial Intervals Correctly
Link Epidemic Growth to Reproduction Numbers.” *Proceedings of the
National Academy of Sciences* 118 (2): e2011548118.
<https://doi.org/10.1073/pnas.2011548118>.

Park, Sang Woo et al. 2024. “Estimating Epidemiological Delay
Distributions for Infectious Diseases.” *medRxiv*, ahead of print.
<https://doi.org/10.1101/2024.01.12.24301247>.
