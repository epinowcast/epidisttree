# The epidisttree model

## 1 Introduction

This page is for users who want to know what `epidisttree` assumes and
how it computes the likelihood.

### 1.1 What are we going to do

We set out the model `epidisttree` fits, one piece at a time.

1.  The delays between events, arranged as a tree.
2.  How true dates become recorded dates: errors, missing dates and the
    observation time.
3.  The prior on the date of each person’s first event.
4.  The likelihood, and how it is computed.
5.  How the true dates are recovered after the fit.

### 1.2 What you will learn

- What the likelihood assumes about each recorded date.
- How one observation time handles right censoring and right truncation.
- What the model cannot do.

### 1.3 What might I need to know

The page assumes you know what a delay distribution is and why censoring
and truncation matter. The `epidist` [model
vignette](https://epidist.epinowcast.org/articles/model.html) covers
both for a single delay. To fit a model first, read the [getting started
article](https://epidisttree.epinowcast.org/articles/epidisttree.html).
For how this model differs from `chronofix` ([Knock and Nash
2026](#ref-chronofix)), read [epidisttree and
chronofix](https://epidisttree.epinowcast.org/articles/chronofix.html).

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

Figure [2.1](#fig:schematic) shows the pieces of the model.

- The events that can happen to a person, such as onset, report,
  hospital admission and death, are linked by delays. The delays form a
  tree. One *root* event starts it, and every other event follows
  exactly one earlier event, its *parent*.
- Each event has a true date. A child’s true date is its parent’s true
  date plus a delay drawn from that delay’s distribution.
- The line list holds the recorded dates. A recorded date is either
  correct or wrong. A wrong date can fall on any day in a fixed range.
- An event with no recorded date is either missing or has not happened
  yet.

The model asks which delay distributions and error and missingness
probabilities best explain what was recorded for everyone in the line
list. It adds up the probability of the recorded dates over every
possible set of true dates. The true dates and error indicators are
summed out rather than sampled, so only the model parameters are
sampled.
[`as_epidist_tree_latent_model()`](https://epidisttree.epinowcast.org/reference/as_epidist_tree_latent_model.md)
instead samples a time for every event, and sums out only whether each
date is wrong and whether each unrecorded event was missed or has not
happened yet. The model is fitted through `epidist` ([Howes et al.
2026](#ref-epidist)) and `brms` ([Bürkner 2017](#ref-brms)).

## 3 Notation

Each individual \\i\\ follows a *pathway* \\g_i\\, the set of events
\\\mathcal{E}\_g\\ that can happen to them. For example, a “hospital”
pathway might hold onset, report, hospital admission and death. A
“community” pathway might hold only onset and report. How often people
take each pathway can be of interest in itself, such as the share who
die (Section [5.6](#pathways)).

Within a pathway the events form a tree.

- There is one root event \\r\\, usually onset.
- Every other event \\e\\ has one parent \\\pi(e)\\ and is reached from
  it by a delay \\k(e)\\.
- \\\mathcal{C}(e)\\ is the set of children of \\e\\.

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

## 4 The delays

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

This is the double censored probability mass function of
`primarycensored`, with a primary and a secondary window of one day
each. The parent’s time within its day is uniform by default.
Alternatively it follows exponential growth at rate \\\rho\\. Each delay
has its own maximum \\D_k\\, and its pmf is truncated and normalised
over \\0, \dots, D_k - 1\\. By default \\D_k\\ is `obs_time_threshold`
times the 95th percentile of the delay’s recorded values, plus one. The
threshold is 2 unless it is set. `epidist`’s marginal model treats
observation times beyond `obs_time_threshold` times the longest delay as
untruncated. The percentile stands in for the longest value, so that a
few wrong dates do not set it. A wrong date makes a delay negative about
as often as it makes it long, so the percentile is taken without as many
of the longest delays as there are negative ones. Short delays then stay
cheap to compute when another delay is long.

### 4.1 Several delays

A pathway with several delays chains them along the tree. In Figure
[2.1](#fig:schematic)A the onset to death time is the onset to hospital
admission delay followed by the hospital admission to death delay. Each
delay has its own distribution and parameters.

The model never needs the distribution of the total time. It sums over
the true date of every event in between. A missing or wrong hospital
admission date is therefore handled by trying every day it could have
been.

Branches are independent given their parent’s date. The report date and
the hospital admission date both depend on the onset date, but not on
each other.

An event in the middle of a chain has one time within its day. That time
ends the delay into the event and starts the delay out of it. Each
delay’s pmf integrates over the time within the day on its own, so the
two delays do not share it. This slightly widens the total delay through
that event, whether or not its date is recorded. The effect is small
when delays are several days long, and grows as delays approach a day.

In the package,
[`epidisttree_family()`](https://epidisttree.epinowcast.org/reference/epidisttree_family.html)
sets each delay’s family, and
[`as_epidist_tree_model()`](https://epidisttree.epinowcast.org/reference/as_epidist_tree_model.html)
sets the distribution of the parent’s time within its day and each
maximum delay.

## 5 The observation model

Each row of the line list has an observation time \\T\\. Every piece of
the observation model below is set relative to it.

### 5.1 Errors

This section sets out the general error model, then its uniform setting,
the default.

A recorded date is correct with probability \\1 - \epsilon\\. Otherwise
it is wrong, and an *error family* sets where it falls. Given a true
date \\t\\ and that the event is recorded, the probability of the
recorded date \\y\\ is \\ \Pr(y \mid t) = (1 - \epsilon)\\ \mathbb{1}(y
= t) + \epsilon\\ f(y \mid t), \tag{5.1} \\ where \\f\\ is the error
family. There are three error families.

- `"uniform"`: \\f(y \mid t) = 1 / N\\ over the \\N\\ days from
  `date_min` to the observation time \\T\\, so \\N\\ is set row by row.
  It applies whatever the true date is, so a wrong date can fall on it.
- `"laplace"`: a *kernel* centred on the true date. A wrong date falls
  \\k\\ days from \\t\\, for \\1 \le \|k\| \le M\\, with probability
  proportional to \\\exp(-\|k\| / s)\\. The scale \\s\\ is in days.
- `"normal"`: as `"laplace"`, with weights \\\exp\\-k^2 / (2
  \sigma_e^2)\\\\ and standard deviation \\\sigma_e\\.

A kernel allows a wrong date to fall at most \\M\\ days from its true
date, and only between `date_min` and \\T\\. Its weights are rescaled to
sum to one over those days. We set \\M\\ where the kernel falls below 1%
of its peak, with its scale at the 90th percentile of its prior. Under
the default priors \\M\\ is 27 days for `"laplace"` and 18 days for
`"normal"`. A wider prior on the scale gives a larger \\M\\. A wrong
date more than \\M\\ days from its true date has no probability under a
kernel. If \\M\\ is longer than the days from `date_min` to \\T\\, we
use that length instead.

Several error families form a *mixture*. For example a uniform and a
Laplace family read a wrong date as near its true date or as anywhere in
the range. Each family after the first has a mixing weight, on the scale
of a softmax with the first family as reference.

The default family is uniform (Figure [5.1](#fig:errors)). `date_min`
defaults to the earliest recorded date less the longest sum of maximum
delays along a path, the furthest a root can fall before a recorded
date. The uniform family is also the fastest. With a kernel each record
spreads its evidence over \\2M\\ days, so each gradient is slower.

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
error. The [missing and wrong dates
article](https://epidisttree.epinowcast.org/articles/missing-and-wrong-dates.html)
compares the error families and per-event error probabilities on
simulated line lists. In the package,
[`epidisttree_family()`](https://epidisttree.epinowcast.org/reference/epidisttree_family.html)
chooses the error family.

### 5.2 Dates known to a range of days

Some events are known only to a range of days, such as an onset recorded
as a week. A range gives a first day \\a\\ and a last day \\b\\ in place
of one date. We read it as an interval censored date. If the record is
right, the true date \\t\\ is one of the days from \\a\\ to \\b\\, and
the record gives no more about where in the range it falls. The evidence
about \\t\\ replaces the single-date evidence of Equation
[(5.1)](#eq:error) with \\ (1 - \epsilon)\\ \mathbb{1}(a \le t \le b) +
\epsilon / N, \\ so each day of the range has the evidence of a recorded
date and the rest have that of a wrong one. The delays and the root
prior then weight the days of the range, so the prior spreads the
evidence. A range of one day is a single date, and gives the same
likelihood.

The weight of each day is one, not one over the length of the range.
This is interval censoring, in which the record is certain to hold the
true date if it is right, whatever the length of the range. It is not a
record that picks one of its days at random. We take the evidence as
uniform over the range. Another weighting of the days would be a prior
on where the true date falls in its range.

A row with a range takes the grid with every root of its window summed,
as a row censored before its observation time does, and shares nothing
with other rows. A wrong record of a range has the evidence of a kernel
error at the mean over the range’s days, which for a uniform family is
the same \\\epsilon / N\\ on every day. A range of one day gives the
kernel evidence of a single date. A last day after the observation time
is set to it, and a range that starts after it is an error.

### 5.3 Missing dates and the observation time

![The observation time. For an early case every event has happened by
\$T\$, so an unrecorded date is missing. For a recent case an unrecorded
death may be missing or may not have happened
yet.](figures/model-observation-time.svg)

Figure 5.2: The observation time. For an early case every event has
happened by \\T\\, so an unrecorded date is missing. For a recent case
an unrecorded death may be missing or may not have happened yet.

An unrecorded event is either missing or has not happened yet. An event
that has happened by \\T\\ is unrecorded with probability \\\mu\\. An
event after \\T\\ cannot be recorded. Recorded dates, correct or not,
are on or before \\T\\.

By default every event shares one \\\mu\\ and one \\\epsilon\\. Each
event \\e\\ can move them by an *offset*, a shift on the logit scale, so
that \\\mu_e = \text{logit}^{-1}(\text{logit}(\mu) + \delta_e)\\. An
offset is zero unless it is estimated. Covariates on \\\mu\\ and
\\\epsilon\\ apply to every event, and covariates on an offset to its
event alone.

Events are often missing at different rates. One shared \\\mu\\ would
read the extra unrecorded dates of the most often missing event as not
yet happened, and so lengthen the delays into it. The [missing and wrong
dates
article](https://epidisttree.epinowcast.org/articles/missing-and-wrong-dates.html)
shows this bias on a simulated line list and how to avoid it. There the
shift in the delays was small against their posterior width, and
per-event offsets recovered each event’s missing rate.

Each event \\e\\ has an *evidence* function \\\ell_e(t)\\, the
probability of what was recorded for it given its true date \\t\\. For a
recorded event, \\ \ell_e(t) = \mathbb{1}(t \le T)\\ (1 - \mu)
\left\[(1 - \epsilon)\\ \mathbb{1}(y_e = t) +
\frac{\epsilon}{N}\right\]. \tag{5.2} \\ For an unrecorded event, \\
\ell_e(t) = \mu\\ \mathbb{1}(t \le T) + \mathbb{1}(t \> T). \tag{5.3} \\
The second term corrects for right censoring of the delay into that
event. The person is in the line list, but the event has not happened by
\\T\\. It applies to every delay in the tree, not only the first. For a
row whose dates are all long before \\T\\, as for the early case in
Figure [5.2](#fig:obs-time), no event can fall after \\T\\, so the
second term drops out. Let \\h\\ be the latest an event can fall after
the root, the longest sum of \\D_k - 1\\ along a path of the pathway.
This holds for any row whose latest recorded date is at least \\h\\ days
before \\T\\, unless all its dates are wrong. So these rows are fitted
as if \\T = \infty\\.

A pathway with one event cannot inform \\\mu\\, as its one date is
always recorded. There the prior on \\\mu\\ alone sets it.

With \\T = \infty\\ there is no right censoring or truncation. Every
event has happened, so an unrecorded event is missing. Then \\\ell_e(t)
= (1 - \mu) \left\[(1 - \epsilon)\\ \mathbb{1}(y_e = t) + \epsilon /
N\right\]\\ for a recorded event and \\\ell_e(t) = \mu\\ otherwise. The
\\\mu\\ terms do not depend on the true dates, so \\\mu\\ cannot move
the delays, \\\epsilon\\ or the imputed dates. When every row has \\T =
\infty\\, \\\mu\\ is fixed and leaves the model, unless it or one of its
offsets is estimated. With unknown pathways (Section [5.6](#pathways))
\\\mu\\ stays in the model, as each pathway leaves its own number of
events unrecorded, so when pathways differ in length \\\mu\\ moves the
pathway probabilities. \\N\\ then ends at the latest recorded date, or
at the latest finite observation time of other rows. The root window
ends earlier, at the 99th percentile of the rows’ first recorded dates,
as a root falls on or before its row’s first recorded date unless that
date is wrong. Late events and wrong dates then do not stretch the root
window past the last possible root, which would flatten an exponential
growth prior. The [real-time
article](https://epidisttree.epinowcast.org/articles/real-time.html)
fits a line list with and without this correction.

### 5.4 The root event

![The root curve. A: the default curve over the root window, from
\`date_min\` to \$T\$, against the flat prior, which puts \$1/W\$ on
every day. Recorded root dates inform its shape. B: one row with a
missing root date and a recorded report date. Each possible root day is
weighted by the delay to the report. With the curve it is also weighted
by \$q(s)\$, which is rising here, so later days gain weight. C: a
recorded root date pins the curve at its date. A missing root date takes
its weights from the curve and spreads them over its possible
days.](figures/model-root-curve.svg)

Figure 5.3: The root curve. A: the default curve over the root window,
from `date_min` to \\T\\, against the flat prior, which puts \\1/W\\ on
every day. Recorded root dates inform its shape. B: one row with a
missing root date and a recorded report date. Each possible root day is
weighted by the delay to the report. With the curve it is also weighted
by \\q(s)\\, which is rising here, so later days gain weight. C: a
recorded root date pins the curve at its date. A missing root date takes
its weights from the curve and spreads them over its possible days.

The root event’s date has a prior \\q(t_r)\\ (Figure
[5.3](#fig:root-curve)). It takes one of three forms.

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

The prior matters because a missing root date is imputed back from a
later recorded date. Looking back from a later event gives the backward
delay, which differs from the forward delay of the model when incidence
changes: it is shorter while cases grow and longer while they fall
([Britton and Scalia Tomba 2019](#ref-britton2019estimation); [Park et
al. 2021](#ref-park2021forward), [2024](#ref-park2024estimating)). A
flat prior treats the two as the same, which biases the imputed root
dates and the delays.

Neither a flat nor a growth prior can follow an outbreak that rises and
then falls. The default curve can (Figure [5.3](#fig:root-curve)A). It
is shared by everyone, \\ q(t) = \frac{\exp\\\eta(t)\\}{\sum\_{s}
\exp\\\eta(s)\\}, \\ where the sum runs over the root window. The log
curve \\\eta\\ is a smooth of the day counted from `date_min`. By
default it has \\k = 4\\ basis functions, and the standard deviation of
the smooth has a \\\text{Normal}(0, 1)\\ prior. A window of one to three
days is too short for a curve, so the prior is then flat.

This default lets the growth rate change over the window, but slowly,
and keeps the fit fast. More basis functions or a looser prior follow
sharper changes, but fit more slowly and give a noisier curve.

The curve needs no case counts. Root events of the people who would be
in the line list form a point process with intensity proportional to
\\\exp\\\eta(t)\\\\. Given how many people are in the line list, each
person’s root date follows \\q(t)\\ restricted to those who are in it by
\\T\\. This is the likelihood in Section [6](#likelihood), with the
normalisation in Equation [(5.4)](#eq:entry) taken over the curve. Only
the shape of \\\eta\\ enters, so its level is fixed. Rows with a
recorded root date inform the curve at that date. A row with a missing
root date has a range of possible root days, weighted by the curve and
by the delays to its recorded dates (Figure [5.3](#fig:root-curve)B). It
informs the curve only through that spread (Figure
[5.3](#fig:root-curve)C). Section [10](#limitations) sets out what the
curve can and cannot do. In the package,
[`as_epidist_tree_model()`](https://epidisttree.epinowcast.org/reference/as_epidist_tree_model.html)
sets the root prior, and the [growth-rate
article](https://epidisttree.epinowcast.org/articles/growth-rates.html)
shows how to change the curve.

### 5.5 Entry to the line list

By default an individual enters the line list at their first recorded
date. This suits a line list that adds events as they are reported. Many
line lists are defined by one event instead. For example, a hospital
line list holds people once they have been admitted. Such a line list is
truncated on its entry event as well.

With such an entry event, each individual’s likelihood is divided by the
probability that their entry event happened by \\T\\, which corrects
this right truncation: \\ \Pr(t\_{\text{entry}} \le T) = \sum\_{u =
0}^{W - 1} q(T - u)\\ F\_{\text{path}}(u), \tag{5.4} \\ where
\\F\_{\text{path}}\\ is the cdf of the sum of the delays on the path
from the root to the entry event.

### 5.6 Unknown pathways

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

Figure 5.4: Unknown pathways. A: cases branch after onset into died,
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

An individual’s pathway may not be known. A case with no outcome
recorded by \\T\\ may yet die or recover. Such an individual has a set
\\\mathcal{G}\_i\\ of *possible pathways*, those that agree with what is
recorded. Pathway \\g\\ has probability \\\pi_g\\, a softmax with the
first pathway as reference. Each later pathway has a log-odds against
the first, which can depend on covariates. The likelihood of the
individual sums over its possible pathways, \\\sum\_{g \in
\mathcal{G}\_i} \pi_g L\_{i,g}\\, where \\L\_{i,g}\\ is Equation
[(6.1)](#eq:lik) under pathway \\g\\. An individual whose pathway is
known contributes \\\pi\_{g_i} L\_{i,g_i}\\ (Figure
[5.4](#fig:pathways)).

So the model estimates which pathway people take as well as their delays
(Figure [5.4](#fig:pathways)). With a “died” and a “recovered” pathway,
\\\pi\_{\text{died}}\\ is the case fatality ratio (CFR). A case with no
outcome yet counts towards each pathway in proportion to how likely it
is, given the time since onset and the delay to each outcome. This
corrects the CFR in real time, as `cfrnow` does. The [cfrnow
article](https://epidisttree.epinowcast.org/articles/cfrnow.html)
compares the two.

A covariate can be derived from the pathway, such as the outcome. For an
individual with several possible pathways it takes a different value
under each. So the individual’s parameters under pathway \\g\\ come from
pathway \\g\\’s value of the covariate.

With open pathways, the missingness of an event that only some pathways
have is confounded with the pathway probabilities. A case with no
outcome recorded long after onset may be a death with its date missing
or a recovery with its date missing. More deaths with missing dates fit
as well as more recoveries with missing dates. So \\\pi\\ and an offset
for each outcome cannot all be estimated from the data. At most one
outcome can have its own missingness, and the other shares \\\mu\\ with
the events every pathway has, as those events inform \\\mu\\. Where both
outcomes may be missing at their own rates, the data alone cannot
separate them from \\\pi\\.

## 6 The likelihood

We build the likelihood of one individual in three steps.

First, multiply the root prior, each delay and each event’s evidence,
and add over every set of true dates: \\ L_i = \sum\_{\\t_e\\} q(t_r)\\
\ell_r(t_r) \prod\_{e \ne r} p\_{k(e)}\\\left(t_e - t\_{\pi(e)}\right)
\ell_e(t_e). \tag{6.1} \\ The error indicators are already summed out in
Equations [(5.2)](#eq:ev-obs) and [(5.3)](#eq:ev-miss).

Second, condition on being in the line list. With an entry event, divide
\\L_i\\ by Equation [(5.4)](#eq:entry).

Third, condition on at least one recorded date. An individual with no
recorded date is not in the line list. So \\L_i\\ is divided instead by
the probability that the entry event happened by \\T\\ and at least one
date is recorded. That is Equation [(5.4)](#eq:entry) less the same sum
with every date unrecorded. There an unrecorded event contributes
\\\mu\\ if it happened by \\T\\ and \\1\\ otherwise. This term is the
same for every individual in a pathway with the same parameters and root
window. With unknown pathways (Section [5.6](#pathways)) the normalising
term is averaged over every pathway, \\\sum_g \pi_g P_g\\, as any
pathway could have led to the individual being in the line list. With
\\T = \infty\\ it is one less the probability that every event is
missing.

`epidisttree` follows the marginal model of `epidist` and uses the daily
pmfs of `primarycensored`. The `epidist` marginal model keeps only
completed delays, so it needs a right truncation adjustment only.
`epidisttree` keeps people whose pathways have not finished, so it needs
both right censoring and right truncation. [epidisttree and the
epinowcast
ecosystem](https://epidisttree.epinowcast.org/articles/ecosystem.html)
sets out how, and what `epidisttree` uses from each package.

## 7 Computation

Equation [(6.1)](#eq:lik) is a sum over every combination of true dates.
`epidisttree` computes it exactly, one event at a time, from the bottom
of the tree up (Figure [7.1](#fig:messages)). For each event it computes
the probability of the dates recorded at or below that event, given the
day of the event before it.

- A *leaf* has no children, like report and death in Figure
  [7.1](#fig:messages). Its probability is its delay times the evidence
  for its date, which has a closed form (Section [7.3](#leaves)).
- An *inner event* has a parent and children, like hospital admission.
  Its probability sums over its own day, weighting its delay by what its
  children recorded (Section [7.4](#convolution)).
- The *root* has no parent, like onset. It combines its children’s
  probabilities with the root prior (Equation [(7.2)](#eq:root)).

Each is computed over a grid of days near the recorded dates (Section
[7.2](#grid)). Work that does not change between individuals is done
once (Section [7.6](#sharing)).

### 7.1 Summing up the tree

![Summing up the tree for the pathway in the overview. Each event passes
up the probability of the dates recorded at or below it, given its
parent's day. Leaves have closed forms. The root combines its children's
probabilities with the root prior.](figures/model-messages.svg)

Figure 7.1: Summing up the tree for the pathway in the overview. Each
event passes up the probability of the dates recorded at or below it,
given its parent’s day. Leaves have closed forms. The root combines its
children’s probabilities with the root prior.

The sum over true dates factorises along the tree. Let \\m_e(s)\\ be the
probability of the dates recorded at or below event \\e\\, given that
its parent falls on day \\s\\. This is the sum-product, or message
passing, algorithm, and \\m_e\\ is called a message. It is computed from
the leaves up (Figure [7.1](#fig:messages)): \\ m\_{e}(s) = \sum\_{d =
0}^{D\_{k(e)} - 1} p\_{k(e)}(d)\\ \ell_e(s + d) \prod\_{c \in
\mathcal{C}(e)} m\_{c}(s + d). \tag{7.1} \\ The likelihood is then a sum
over the root’s date: \\ L_i = \sum\_{s} q(s)\\ \ell_r(s) \prod\_{c \in
\mathcal{C}(r)} m\_{c}(s). \tag{7.2} \\ This is the sum-product
algorithm on a tree.

### 7.2 The grid

![The grid. A: for one person, the sums run day by day over the shaded
band, which covers the recorded dates and stops at \$T\$. A root before
or after the band makes every date below it wrong, so its probability is
constant before the band and a closed form of the days to \$T\$ after
it. B: an event with nothing recorded at or below it can fall past the
grid end, and that probability is one minus the delay's
cdf.](figures/model-grid.svg)

Figure 7.2: The grid. A: for one person, the sums run day by day over
the shaded band, which covers the recorded dates and stops at \\T\\. A
root before or after the band makes every date below it wrong, so its
probability is constant before the band and a closed form of the days to
\\T\\ after it. B: an event with nothing recorded at or below it can
fall past the grid end, and that probability is one minus the delay’s
cdf.

The messages in Figure [7.1](#fig:messages) are functions of the
parent’s day. The root can fall on any day of the root window. Near the
recorded dates the sums run over a daily grid (Figure [7.2](#fig:grid)).
The grid runs from \\\min_e y_e - h - d\\ to \\\max_e y_e + h + d\\ over
the recorded dates below the root. Here \\h\\ is the latest an event can
fall after the root (Section [5.3](#missing)) and \\d\\ is the depth of
its tree. It stops at \\T\\. The root’s own record is added to the
root’s message day by day.

A root before the grid or after the latest of these dates makes every
date below it wrong. Before the grid every event has happened, so the
root’s message is a constant. After the latest of these dates it depends
only on the days to \\T\\, and is computed as for the probability of no
recorded date. A recorded root date off the grid adds the one day on
which it is right.

An event with nothing recorded at or below it can fall after the end of
the grid. It and everything below it are then unrecorded with
probability one. That mass is added to the message in closed form, as
one minus the delay’s cdf.

### 7.3 Leaves in closed form

A leaf, like report or death in Figure [7.1](#fig:messages), has no
children. The product over children in Equation [(7.1)](#eq:msg) is then
empty, and the sum over \\d\\ has a closed form. Let \\F_k\\ be the cdf
of \\p_k\\. For a recorded leaf, \\ m_e(s) = (1 - \mu) \left\[(1 -
\epsilon)\\ p\_{k}(y_e - s) + \frac{\epsilon}{N} F\_{k}(T - s)\right\].
\\ For an unrecorded leaf, \\ m_e(s) = \mu F\_{k}(T - s) + 1 -
F\_{k}(T - s). \\ With \\T = \infty\\, \\F_k(T - s)\\ is one. These
messages are constant except within \\D_k\\ days of \\y_e\\ or of \\T\\,
so only those days are computed.

A row whose latest recorded date is at least \\h\\ days before \\T\\ is
treated as not censored, as `epidist` treats a row as not truncated.
Because each delay is capped at \\D_k - 1\\ days, this gives the same
value at lower cost. Its roots up to \\h\\ days before \\T\\ see no
censoring, so their messages are those for \\T = \infty\\ times the
\\\mu\\ terms. For later roots every recorded date is wrong, so their
sum depends only on the pathway and which events are recorded. It is
computed once per draw for each such pattern.

### 7.4 Inner events

An inner event, like hospital admission in Figure [7.1](#fig:messages),
has children. Its message has no closed form, so it is computed with the
full convolution in Equation [(7.1)](#eq:msg). Call \\b_e(t) = \ell_e(t)
\prod\_{c \in \mathcal{C}(e)} m_c(t)\\ the *evidence* for the event
falling on day \\t\\, from its own date and from the dates recorded
below it. For each parent day \\s\\, the message is one dot product of
the delay pmf with the evidence on days \\s\\ to \\s + D - 1\\. The
evidence is first scaled by its maximum to avoid underflow.

This follows the dot-product convolution in
[`EpiNow2`](https://github.com/epiforecasts/EpiNow2/blob/v1.9.0/inst/stan/functions/convolve.stan)
([Abbott, Hellewell, et al. 2026](#ref-epinow2)). `EpiNow2` convolves
forward in time with a reversed pmf. Here the message runs back from a
child’s date to its parent’s, so the forward pmf is used and no reversal
is needed.

### 7.5 Events shared by several delays

![An unrecorded event with a record on each side. A: summing each
delay's daily pmf gives the delay into the event and the delay out of it
each their own time within the day, which adds about \$1/12\$ day\$^2\$
of variance to the total delay. B: the event has one time \$u\$ within
its day, and the sum runs over \$Q\$ nodes \$u_j\$ with weights \$g_j\$,
shared by both delays.](figures/model-nodes.svg)

Figure 7.3: An unrecorded event with a record on each side. A: summing
each delay’s daily pmf gives the delay into the event and the delay out
of it each their own time within the day, which adds about \\1/12\\
day\\^2\\ of variance to the total delay. B: the event has one time
\\u\\ within its day, and the sum runs over \\Q\\ nodes \\u_j\\ with
weights \\g_j\\, shared by both delays.

An event with a parent and children has one time within its day, shared
by the delay into it and the delays out of it. When the event is
unrecorded and dates on at least two sides of it are recorded, summing
daily pmfs treats the time within its day as independent for each delay,
which biases the delay sds down (Figure [7.3](#fig:nodes)A). For these
events the messages through it integrate over the time \\u \in \[0, 1)\\
at \\Q\\ Gauss-Legendre nodes \\u_j\\ with weights \\g_j\\ (Figure
[7.3](#fig:nodes)B). The delay between two nodes is the difference of
its cdf over a narrow cell around them, and the nodes of a root are
tilted by the growth of its primary. All other rows keep the daily
likelihood, which is exact for them.

### 7.6 Sharing work across individuals

Dates are stored relative to each individual’s earliest recorded date.

1.  Rows are aggregated. Individuals with the same pathway, dates,
    covariates and observation time share a row with a weight \\n\\. The
    likelihood of a row is \\n \log L_i\\.
2.  Delay pmfs are built once per stratum. A *stratum* is a set of rows
    with the same covariates, and so the same distributional parameters.
    Each delay’s pmf in Equation [(4.1)](#eq:pmf) is computed once per
    stratum rather than once per row. The entry probability in Equation
    [(5.4)](#eq:entry) is computed once per stratum and pathway.
3.  Messages are built once per pattern. A *pattern* is a set of rows in
    a stratum with the same pathway and relative dates, and the same
    observation time where it is near enough to censor them. Below the
    root, every message depends only on these, not on where the row
    falls in calendar time. So the messages are computed once per
    pattern, and each row only sums the root’s date over its own root
    window, Equation [(7.2)](#eq:root). Under a root curve that is one
    dot product with the curve. Under a flat or growing prior it is one
    lookup of running sums.
4.  The message of a child of the root is built once per stratum. A
    child of the root and the leaf below it, such as hospital admission
    and death, send a message that depends only on their delays and on
    how many days apart their records are. It does not depend on the
    other dates of the row. So patterns that differ only in another
    date, such as the report date, read one table of that message
    instead of computing it again. For a row near its observation time
    the message also depends on the days from the child’s first record
    to that time, so patterns share it when those match. With a kernel
    error the message also depends on how far each record is from the
    ends of the root window and from the observation time, up to twice
    the kernel’s reach. Beyond that the cut does not change the kernel,
    so rows away from the window’s ends share tables and patterns. The
    same holds for pathways the closed form does not cover. A child of
    the root and everything below it, at any depth, send one message
    that depends only on their dates relative to each other and to the
    observation time. A pattern’s messages on the grid are the sum of
    its children’s tables. An unrecorded event shared by several delays
    has one value of the message per quadrature node. Its table then has
    a column for each node, and rows share it in the same way.

## 8 Priors

Each delay takes its default priors from `epidist` for its family. The
intercept of the error probability has a \\\text{Normal}(-3, 1)\\ prior
on the logit scale. The intercepts of the kernel scales have
\\\text{Normal}(\log 3, 0.5)\\ priors on the log scale, and those of the
mixing weights \\\text{Logistic}(0, 1)\\ priors, as in `brms`. The
intercept of the missingness probability has a \\\text{Normal}(-2,
1.5)\\ prior on the logit scale. The intercept of each per-event offset
that a formula names has a \\\text{Normal}(0, 1)\\ prior, which shrinks
the event towards the shared probability. The growth rate has a
\\\text{Normal}(0, 0.25)\\ prior. The standard deviation of the root
curve’s smooth has a \\\text{Normal}(0, 1)\\ prior. The curve’s
intercept is fixed at zero, as only its shape enters the likelihood.

The table shows the priors on the intercepts of the error and
missingness probabilities on the probability scale.

| Prior on the logit scale | Median | 95% interval | Probability above 0.5 |
|----|----|----|----|
| Error probability, \\\text{Normal}(-3, 1)\\ | 0.047 | 0.007 to 0.261 | 0.001 |
| Missingness probability, \\\text{Normal}(-2, 1.5)\\ | 0.119 | 0.007 to 0.719 | 0.091 |

## 9 Reconstructing the true dates

The fit gives posterior draws of the parameters but not of the true
dates. They are recovered for each draw by forward filtering, backward
sampling.

1.  Run the upward pass of Equation [(7.1)](#eq:msg) and keep each
    event’s belief \\b_e(t) = \ell_e(t) \prod\_{c} m_c(t)\\.
2.  Draw the root date from \\q(s)\\ b_r(s)\\.
3.  Moving down the tree, draw each event’s date given its parent’s:
    \\\Pr(t_e = t\_{\pi(e)} + d) \propto p\_{k(e)}(d)\\
    b_e(t\_{\pi(e)} + d)\\.
4.  A recorded date is an error if it differs from the drawn true date.
    If they match it is still an error with probability \\(\epsilon / N)
    / \\(1 - \epsilon) + \epsilon / N\\\\. Under a mixture \\\epsilon\\
    is replaced by \\\epsilon\\ times the uniform family’s weight, as a
    kernel never records the true date.

Each draw is an imputed line list. Summaries such as the probability
each recorded date is wrong, the posterior median and 95% interval of
every true date and the probability that an unrecorded event has
happened are taken over the draws afterwards. Dates are flagged as
possible, likely and highly likely errors at error probabilities of
0.05, 0.5 and 0.95, as in `chronofix`. In the package,
[`epidisttree_date_draws()`](https://epidisttree.epinowcast.org/reference/epidisttree_date_draws.html)
returns the draws and
[`plot_epidisttree_dates()`](https://epidisttree.epinowcast.org/reference/plot_epidisttree_dates.html)
flags the errors.

## 10 Assumptions and limitations

- A pathway that is not known is one of a set of possible pathways that
  agree with what is recorded (Section [5.6](#pathways)). The pathway
  probabilities and the missingness of events that only some pathways
  have cannot all be estimated from the data.
- True dates are whole days. An event in the middle of a chain has one
  time within its day. When it is unrecorded but dates on at least two
  sides of it are recorded, the messages through it integrate over that
  time at \\Q\\ Gauss-Legendre nodes, with `quad_nodes` setting \\Q\\.
  Elsewhere the delays into and out of it integrate over that time on
  their own, which is exact for each delay.
- Each delay is truncated at its maximum \\D_k\\. A recorded delay
  longer than \\D_k - 1\\ days can only be explained as a wrong date.
- The line list is defined by its root event, or by one entry event. The
  entry probability uses the root prior, so it is only as good as that
  prior and the earliest possible root date.
- Missingness does not depend on how long ago the event happened. In
  practice a date can be missing at one extraction and recorded at a
  later one, such as an onset filled in after follow-up. The model reads
  such a date as missing at random, not as a date still to be recorded.
- One error family applies to every event of an individual. Each event
  can have its own error probability through its offset (Section
  [5.3](#missing)). Errors such as swapped day and month fall neither
  near the true date nor uniformly.
- A date known to a range of days has no prior on where it falls in the
  range, other than the delays and the root prior (Section
  [5.2](#intervals)).
- Individuals with no recorded date are dropped, and the likelihood is
  conditioned on at least one recorded date. The probability of that
  uses the root prior over the root window, as entry conditioning does.

### 10.1 The root prior

A root prior that does not match the incidence of root events biases the
imputed root dates and the delays (Section [5.4](#root)). Each choice of
prior has its own limits.

- A flat prior assumes constant incidence, and an exponential growth
  prior a constant growth rate. Neither can follow an outbreak that
  rises and then falls.
- A fixed curve is treated as known, with no uncertainty.
- The estimated curve is a smooth of the log daily number of line-listed
  root events. It has no renewal process, no reproduction number and no
  link to infections.
- How fast its growth rate can change is set by the number of basis
  functions and the prior on the standard deviation of the smooth. With
  few basis functions it smooths sharp peaks and fast changes in growth,
  so imputed root dates near a sharp peak are pulled towards its flanks.
- The basis functions spread over the whole root window. The same number
  of basis functions therefore gives a smoother curve over a longer
  window.
- Near \\T\\ the curve is a nowcast from the line list alone. Recent
  root events are mostly not yet in the line list, so the last week or
  two of the curve is uncertain and leans on the smooth’s trend. The
  start of the window, before the earliest recorded date, is also
  informed by little data.
- When many root dates are missing, few rows pin the curve down. The
  curve then rests on the later recorded dates and the delays, so the
  two can trade off. For example, a curve that peaks later with shorter
  delays can fit the later dates almost as well. Rows with both a root
  date and later dates limit this.
- Fits with the estimated curve are slower than with a flat prior.

The curve’s job is to impute root dates and correct the delays. For
incidence itself, renewal models such as
[`EpiNow2`](https://epiforecasts.io/EpiNow2/) and nowcasting models such
as [`epinowcast`](https://package.epinowcast.org) use case counts and a
model of transmission, and are the better tool. `EpiNow2` fits a time
series of case counts, often by report date, and takes the delays as
fixed or as priors. Missing onset dates then do not enter it.
`epidisttree` estimates the curve and the delays together from the line
list, so missing root dates weaken both.

The [growth-rate
article](https://epidisttree.epinowcast.org/articles/growth-rates.html)
shows how each root prior performs on simulated line lists that grow,
stay flat, decline, or rise and fall.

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

Knock, Ed, and Rebecca Nash. 2026. *Chronofix: Probabilistic Line List
Date Correction and Delay Estimation*.
<https://github.com/epic-ic/chronofix>.

Park, Sang Woo et al. 2021. “Forward-Looking Serial Intervals Correctly
Link Epidemic Growth to Reproduction Numbers.” *Proceedings of the
National Academy of Sciences* 118 (2): e2011548118.
<https://doi.org/10.1073/pnas.2011548118>.

Park, Sang Woo et al. 2024. “Estimating Epidemiological Delay
Distributions for Infectious Diseases.” *medRxiv*, ahead of print.
<https://doi.org/10.1101/2024.01.12.24301247>.
