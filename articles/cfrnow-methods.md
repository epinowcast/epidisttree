# epidisttree and cfrnow

## 1 Introduction

This page is for users who want a case fatality ratio (CFR) from a line
list and are choosing between `cfrnow` and `epidisttree` (for a first
fit, see the [getting started
article](https://epidisttree.epinowcast.org/articles/epidisttree.html)).

The CFR is the share of cases who die. In real time some cases are
*open*: they have neither died nor recovered yet.
[`cfrnow`](https://epiforecasts.io/cfrnow/), by Sebastian Funk,
estimates the CFR and the delay to death with open cases included.
`epidisttree` treats death and recovery as two pathways, and draws on
`cfrnow` for the idea of summing over an unknown outcome. Both are
`epidist` models (Table [2.1](#tab:compare)).

## 2 The models side by side

|  | `cfrnow` | `epidisttree` |
|----|----|----|
| CFR | The probability `prob` that a case dies. | The probability of the died pathway. |
| Dates needed | Onset and death. Recovery is optional. | Any events linked by delays, such as onset, admission, death and recovery. |
| Open cases | Die later, or do not die. With recovery dates, die later or recover later. | Follow any pathway that agrees with their recorded dates. |
| Delays | Onset to death, and onset to recovery if given. Each can be estimated or fixed. | Every delay on each pathway, estimated together. |
| Wrong dates | A case is dropped if its delay to death is negative or above a limit, or its recovery is before onset. Other dates are taken as correct. | Each recorded date has a probability of being wrong. |
| Missing dates | A case with no onset date is dropped. A case with no death date counts as not known to have died. | Estimated from the person’s other dates. |
| Lost to follow-up | A last contact date, or an estimated probability of loss. | A last contact date. |
| Covariates | On the CFR and the delay to death. | On the pathway probabilities, every delay, errors and missing dates. |

Table 2.1: `cfrnow` and `epidisttree`. {.table}

## 3 Where the models differ

### 3.1 Open cases

Both packages weigh an open case by the time since onset. A case that is
still open long after most deaths would have happened is less likely to
die.

By default `cfrnow` uses deaths alone. An open case then either dies
after the extraction date or does not die. With recovery dates and a
recovery delay, it times both outcomes. `epidisttree` always times each
pathway, and also uses events before the outcome, such as admission.

### 3.2 Missing and wrong dates

`cfrnow` reads the outcome from the dates, so a death with no date looks
like an open case. `epidisttree` can be told that a person died without
a date of death. It can also keep a person with no onset date, if
another date is recorded.

A wrong date that gives a possible delay is used as it stands in
`cfrnow`. `epidisttree` can move it, if it does not fit the person’s
other dates.

In `epidisttree` a case with no outcome long after onset may be an
outcome with a missing date. The CFR and the missingness of both
outcomes cannot all be estimated, so at most one outcome can have its
own (see the [model
article](https://epidisttree.epinowcast.org/articles/model.html#pathways)).

## 4 When to use each

Use `cfrnow` when:

- onset and death dates are nearly complete and correct, and the CFR is
  the main aim;
- recoveries are recorded poorly or not at all;
- the delay to death is known from another study and should be fixed;
- some outcomes are never recorded and there are no last contact dates,
  but recoveries are timed.

Use `epidisttree` when dates are often wrong or missing, or when you
also want the delays between other events (see the [simulation
study](https://epidisttree.epinowcast.org/articles/cfrnow.html) for both
fitted to the same line lists).
