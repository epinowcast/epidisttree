# The latent model

## 1 Introduction

This page is for users who know the [marginal
model](https://epidisttree.epinowcast.org/articles/model.html) and want
to know what the latent model does instead (for a first fit, see the
[getting started
article](https://epidisttree.epinowcast.org/articles/epidisttree.html)).

The marginal model,
[`as_epidist_tree_model()`](https://epidisttree.epinowcast.org/reference/as_epidist_tree_model.md),
sums over the true date of every event. The latent model,
[`as_epidist_tree_latent_model()`](https://epidisttree.epinowcast.org/reference/as_epidist_tree_latent_model.md),
samples a time for every event. Both have the same delays between
events, observation model, prior on first events and other priors, and
this page uses the notation of the [model
page](https://epidisttree.epinowcast.org/articles/model.html#notation).

## 2 What is sampled

![Two panels, each with a row of days for onset, hospital admission and
death. The recorded days of onset and death are marked. Panel A has a
bar on every day, tall on the recorded days and spread over several days
for hospital admission. Panel B has one dot in each row, joined by
arrows labelled delay 1 and delay 2.](figures/latent-schematic.svg)

Figure 2.1: One person with a recorded onset and death and no recorded
hospital admission. A: the marginal model adds up over the days each
event could fall on. Taller bars are likelier days. B: the latent model
has one time for each event, and each delay is the gap between two
times.

Every event of every person has a continuous time \\t^\*\_e\\, sampled
with the delay parameters (Figure [2.1](#fig:schematic)). Its day is
\\t_e = \lfloor t^\*\_e \rfloor\\.

For each person we still sum over:

- whether each recorded date is right or wrong
- whether each unrecorded event was missed or was too late to be
  recorded.

An event is too late if it falls after day \\T\\, or after the person’s
last contact date if they have one.

Stan cannot sample discrete parameters, so the model adds up the two
cases of each.

## 3 The density of one person

The density of one person’s times and records is \\ L_i(t^\*) =
q^\*(t^\*\_r)\\ \ell_r(t_r) \prod\_{e \ne r}
\tilde{f}\_{k(e)}\\\left(t^\*\_e - t^\*\_{\pi(e)}\right) \ell_e(t_e).
\tag{3.1} \\

- \\\ell_e\\ is the evidence of the [model
  page](https://epidisttree.epinowcast.org/articles/model.html#missing),
  which already sums over right and wrong, and over missed and too late.
- \\\tilde{f}\_k(x) = f_k(x) / F_k(D_k)\\ for \\0 \< x \< D_k\\ is the
  density of the delay, cut off at its maximum. Here \\F_k\\ is the
  cumulative distribution function of the continuous delay.
- \\q^\*\\ is the root prior in continuous time. With the curve or a
  flat prior it is \\q(t_r)\\, constant within each day. With
  exponential growth it also grows within the day.

The marginal likelihood has the same terms, with whole days in place of
times and the daily pmf \\p_k\\ in place of \\\tilde{f}\_k\\: \\ L_i =
\sum\_{\\t_e\\} q(t_r)\\ \ell_r(t_r) \prod\_{e \ne r}
p\_{k(e)}\\\left(t_e - t\_{\pi(e)}\right) \ell_e(t_e). \\

### 3.1 Where the two differ

Write each time as a day and a position within it, \\t^\*\_e = t_e +
v_e\\. The evidence depends only on the days, so integrating Equation
[(3.1)](#eq:latent) over the times gives, for a curve or flat root
prior, \\ \int L_i(t^\*)\\ dt^\* = \sum\_{\\t_e\\} q(t_r)\\ \ell_r(t_r)
\left\[\int\_{\[0, 1\]^{n}} \prod\_{e \ne r}
\tilde{f}\_{k(e)}\\\left(t_e + v_e - t\_{\pi(e)} - v\_{\pi(e)}\right)
dv\right\] \prod\_{e \ne r} \ell_e(t_e), \tag{3.2} \\ where \\n\\ is the
number of events. The marginal model replaces the integral in brackets
by a product of one integral for each delay, \\ \prod\_{e \ne r}
\int_0^1 \\\\ \int_0^1 \tilde{f}\_{k(e)}\\\left(t_e + v - t\_{\pi(e)} -
v'\right) dv\\ dv' . \\

With one delay these are the same. With several, an event that two
delays share has one position \\v_e\\ in the latent model. In the
marginal model each delay averages over that position on its own.
Setting `quad_nodes = 5` in the marginal model makes the delays share
the position of an unrecorded event, but not of a recorded one (see the
[model
page](https://epidisttree.epinowcast.org/articles/model.html#quadrature)).

The maximum delay also applies slightly differently. The latent model
cuts off the delay itself at \\D_k\\, and the marginal model cuts off
the number of days between the two dates. This matters only if delays
close to the maximum are likely.

## 4 How each time is placed

The model turns positions between 0 and 1 into times. Stan samples the
logit of each position, which has a standard logistic prior so that the
position has a flat one. It samples this logit divided by the square
root of the number of people. More people narrow the posterior of the
delay parameters but not of the positions, so this puts both on a
similar scale and shortens warm-up. Each event has two positions,
\\u_e\\ and \\w_e\\, one for each of its two cases. A recorded event
uses \\u_e\\ if its date is right and \\w_e\\ if it is wrong. An
unrecorded event uses \\u_e\\ if it was missed and \\w_e\\ if it was too
late.

Changing variables from a time to a position multiplies the density by
the *Jacobian*, the rate at which the time changes with the position.
Table [4.1](#tab:placement) gives the time and the Jacobian in each
case. There \\(l, h)\\ is the range of times the event could have. It
starts at the time of the event before it and ends at the maximum delay
after that. An event that was too late falls after day \\T\\, and any
other falls by the end of it. The range also ends before any later event
whose recorded date is right, or at the end of its recorded days if that
event is placed from the one before it.

| Case | Time | Jacobian |
|----|----|----|
| Right date \\y\\ | \\y + u\\ | \\1\\ |
| Right range of days, \\a\\ to \\b\\ | \\a + (b + 1 - a)\\ u\\ | \\b + 1 - a\\ |
| Root event with a right range of days | \\Q^{-1}\\Q_l + (Q_h - Q_l)\\ u\\\\ | \\(Q_h - Q_l) / q^\*(t^\*)\\ |
| Right date that can be at the same time as another | \\t^\*\_{\pi} + \tilde{F}^{-1}\\P_l + (P_h - P_l)\\ u\\\\ | \\(P_h - P_l) / \tilde{f}(t^\* - t^\*\_{\pi})\\ |
| Wrong date | \\l + (h - l)\\ w\\ | \\h - l\\ |
| Root event with a wrong date | \\Q^{-1}\\Q_l + (Q_h - Q_l)\\ w\\\\ | \\(Q_h - Q_l) / q^\*(t^\*)\\ |
| Unrecorded event | \\t^\*\_{\pi} + \tilde{F}^{-1}\\P_l + (P_h - P_l)\\ u\\\\, or with \\w\\ | \\(P_h - P_l) / \tilde{f}(t^\* - t^\*\_{\pi})\\ |

Table 4.1: The time of an event in each case. \\\tilde{F}\\ is the
cumulative distribution function of \\\tilde{f}\\, and \\P_l\\ and
\\P_h\\ are its values at the two ends of the range. \\Q\\, \\Q_l\\ and
\\Q_h\\ are the same for the root prior \\q^\*\\, and the range of a
right range of days is those days. {.table}

For an unrecorded event the delay’s density cancels with the Jacobian.
What is left is \\P_h - P_l\\, the probability that the delay ends in
the range. A root event that is unrecorded, wrong or recorded as a range
of days is placed in the same way, with the root prior in place of the
delay. With a root curve the prior jumps at each midnight. Placed evenly
over the range, the root would carry those jumps into the density, and
the sampler would take very short steps. With a kernel error family a
wrong root date is placed evenly over its range, as any other wrong date
is. If every error family is a kernel, a wrong date is placed only over
the days its kernel reaches.

Two right dates on the same day, or on ranges of days that overlap, can
be at the same time. The density of a delay with a shape below 1 is
infinite at zero, which is hard to sample. The later event is then
placed from the event before it, as an unrecorded event is, with its
recorded days as the range \\(l, h)\\. For example, an admission on the
day of onset is placed from the onset, and if the onset date is missing,
so is an admission on the day of report.

The density of a person’s positions is the sum over the cases of all
their events: \\ \sum\_{c} L\_{i,c}\\\left(t^\*\_c(u, w)\right) J_c(u,
w), \\ where \\c\\ gives the case of each event, \\L\_{i,c}\\ is
Equation [(3.1)](#eq:latent) with only the terms of those cases in
\\\ell_e\\, and \\J_c\\ is the product of the Jacobians. A position that
a case does not use has a flat density between 0 and 1, so it integrates
to one. The sum therefore has the same integral as Equation
[(3.1)](#eq:latent).

## 5 Who is in the line list

Each person’s density is divided by the probability of being in the line
list, as in the [marginal
model](https://epidisttree.epinowcast.org/articles/model.html#entry).
That probability does not depend on the person’s own times, so it is not
sampled. It is computed at `quad_nodes` points within each day, 5 by
default, while the marginal model computes it from the daily delay pmfs.
The probability of each day of a delay is exact, and the points only
place an event within its day. For a person with no observation date
every event has happened, so both models use the probabilities of a
missing date only.

A last contact date \\C\\ takes the place of \\T\\ in the evidence and
in the ranges above, except for a wrong record of the entry event (see
the [model
page](https://epidisttree.epinowcast.org/articles/model.html#contact)).
The entry event and the events before it have happened by the end of day
\\T\\. If one of them has no recorded date, it was either missed or
happened after \\C\\ and by the end of day \\T\\. Without a last contact
date it can only have been missed.

If a person’s pathway is not known, their density is summed over their
possible pathways, weighted by the pathway probabilities (see the [model
page](https://epidisttree.epinowcast.org/articles/model.html#pathways)).

**Limits**

When some pathways are unknown, delays and probabilities cannot differ
by pathway.

## 6 After the fit

[`log_lik()`](https://mc-stan.org/rstantools/reference/log_lik.html) and
[`loo()`](https://mc-stan.org/loo/reference/loo.html) use the marginal
likelihood with `quad_nodes = 5`, not the density of the sampled times.

**Limits**

[`posterior_predict()`](https://mc-stan.org/rstantools/reference/posterior_predict.html),
[`posterior_epred()`](https://mc-stan.org/rstantools/reference/posterior_epred.html)
and the `threads` argument are not supported.

## 7 When to use it

Start with the marginal model. It has no parameters for individual
people, while the latent model has two for each event of each person.
Consider the latent model when delays have a standard deviation of about
a day or less and share events, as it is then that the position within
the day matters (see the [shared events
article](https://epidisttree.epinowcast.org/articles/shared-events.html)).
If the shared events are mostly unrecorded, `quad_nodes = 5` in the
marginal model also corrects for this.
