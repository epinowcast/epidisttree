# epidisttree

Guidance for agents and contributors working on epidisttree. epidisttree
is an R package that extends epidist with a model for line lists with
wrong and missing dates. The documentation rules below follow the
[EpiAware package
standards](https://epiawarepackagetools.epiaware.org/stable/reference/standards),
adapted from Julia to R. Where this file and those standards disagree,
this file wins for epidisttree.

## Related packages

- [epidist](https://epidist.epinowcast.org): the model types, families
  and `brms` machinery epidisttree extends.
- [primarycensored](https://primarycensored.epinowcast.org): the double
  censored delay distributions in the likelihood.
- [EpiNow2](https://epiforecasts.io/EpiNow2/): delay convolution code
  worth reusing.
- [cfrnow](https://github.com/epiforecasts/cfrnow): marginalising an
  unknown outcome with a branch probability.
- [chronofix](https://epic-ic.github.io/chronofix/): another package for
  line lists with wrong and missing dates, compared in
  `vignettes/chronofix.Rmd`.

## Principles

1.  Keep the model simple and correct, and extend `brms` and epidist
    rather than building beside them.
2.  Before writing new code, look for it in epidist, `brms` and
    primarycensored, then EpiNow2 and cfrnow. For example, threading
    comes from `brms`, delay pmfs from primarycensored, and
    post-processing and plots from epidist, tidybayes and ggdist.
3.  The data set the observation model, as in epidist: every row has an
    observation time, the latest recorded date by default, and
    `obs_date = Inf` switches right censoring and truncation off.
4.  Follow epidist for the structure of the docs, its callouts and its
    API style, and link to its docs rather than restating them.
5.  Show results with plots rather than tables, and let numbers make the
    case for speed or accuracy without claims.

## Documentation layout

The articles fall into five groups, in this order in `_pkgdown.yml` and
in the Articles menu.

| Group | Holds | Where |
|----|----|----|
| Getting started | One worked fit to a simulated line list | `vignettes/epidisttree.Rmd.orig` |
| Methods | How the marginal and latent models work, with little code | `vignettes/` |
| Methods compared to other packages | How the methods differ from those of `epidist`, `chronofix`, `cfrnow` and `epinowcast`, with no fits | `vignettes/` |
| Case studies with real data | Worked fits to real line lists | `vignettes/articles/` |
| Simulation studies | Any article that fits simulated line lists, including those that compare packages | `vignettes/articles/` |

The README is the home page, and the function reference is grouped by
`@family`. A new article goes in the group that matches what it is for.
A group with no pages is left out. Every exported function appears in
the reference index.

## README

1.  The “Why” section is a list of 3 to 6 bullets, each one sentence on
    why a user needs the package. It is not a feature list and not
    prose.
2.  The headline example uses real executed output and shows a line list
    being corrected, not a bare call.
3.  Scope caveats and internal detail stay out of the Why section and
    the first example.
4.  A “Related packages” section has one bullet per sibling package, one
    sentence each, linked to its live docs.
5.  The getting started vignette links to the README’s Related packages
    section rather than repeating it.

## Prose

6.  Write in UK English with short sentences, one sentence per line in
    Markdown and R Markdown, and no adjective padding. Do not use these
    words: comprehensive, cornerstone, current approaches, facilitate,
    foster, framework, harness, landscape, leverage, multifaceted,
    novel, nuanced, overarching, pivotal, practitioner, robust,
    streamline, synergy, utilise, utilize. `framework` and `harness` are
    fine when they name a specific thing. No sentence is longer than 40
    words. Do not write of unspecified costs, such as “any cost it
    brings”. Say what is slower or biased and by how much, or leave it
    out. Do not say where or how a fit was run: no commits of this
    package, clusters, jobs or workflows. A section with the commands to
    reproduce a large study is the exception. Pinning the commit of
    another package is fine where users need it to install the same
    version. A table of how run time and sampling scale with the size of
    the line list is wanted beside its figure. Do not read numbers off a
    figure into the text. Say what the figure shows in a sentence, and
    give a number only when it is the main result or is not in the
    figure. Do not give a model, prior or figure a voice (“the prior
    says so”, “the fit sees”, “differences say something”). Do not
    announce what a page or section will say, and do not count the
    points it makes. Run `/humanizer` over new prose.
7.  A page opens with what it is for and who it is for, and points
    readers who need something else to the right page.
8.  A tutorial or how-to lists what it assumes (packages, CmdStan, data)
    before its first step.
9.  After each code block, one sentence says what the reader should take
    from it.
10. Asides get their own sentence, not dashes or brackets in the middle
    of an instruction.
11. A new term is italicised and defined in the sentence where it first
    appears. Do not coin terms. Describe the idea in plain words or use
    the standard term of the field.
12. Comments say why, not what. A comment records a decision or a
    constraint that the code does not show.
13. Comments, roxygen and docs say what is true now. They carry no issue
    or pull request numbers and no account of what the code used to do.
    `git blame` and the pull request hold that.
14. Release notes go in `NEWS.md` under the development version, one
    bullet per user-facing change, with the pull request linked.

## Articles

15. The heading says what a section is about, so a section opens with
    its first fact and not with “This section …”. Both “What are we
    going to do” and “What you will learn” hold no tables. “What are we
    going to do” describes the scenarios and fits in short sentences.
    “What you will learn” gives lessons with at most one number each. A
    results table goes in the results section, directly after the figure
    it summarises. Results are figure-led, with a few short findings
    after each figure that say what happens and why. A finding has at
    most one key number and does not repeat the table. Dense comparative
    numbers, such as estimates across fits, go in a table, not in prose.
    Cost, run time and compute results are plots. The model and methods
    vignette holds no results.
16. Every figure is cited in the text with one or two sentences that say
    what it shows, with numbers inline. Plots of delays show the spread
    as well as the mean. A schematic explains model detail better than
    prose.
17. Every model is named wherever its numbers are given. Report the
    default fit and the simpler setup side by side. `epidisttree` fitted
    with the assumptions of `chronofix` is “epidisttree, chronofix
    settings”, never an approximation.
18. Where `epidisttree` is strictly more general than an alternative,
    say so. Do not balance a comparison that the numbers do not balance.
    Compare with `chronofix` in facts with numbers, credit it first, and
    say where it does better. Describe differences as design choices,
    without “naive” or “wrong”.
19. No filler or hedging sentences, and keep paragraphs short. Leave out
    detail users do not need, such as convergence diagnostics (R-hat,
    divergences) and internals. Show the outputs a user looks at, such
    as `summary(fit)`.
20. Use the default `max_delay` and print its values inline. Do not set
    a lower one because of how a simulation was built.
21. Plots of several delays use free scales.
22. Every section follows the same order. A short, plain introduction
    says what we do and why, with no defaults, argument lists or links.
    The code follows. After the code, state the choices and defaults
    plainly, and say “we assume” only for modelling assumptions such as
    a prior or a date model and give signposts to other pages, ideally
    as one short list. Use a callout only for a genuine warning. Getting
    started is a tutorial, not a hub of signposts. Vignette code uses
    tidyverse wrangling and the post-processing functions of `epidist`,
    not base R or bespoke wrappers.

## Code

23. Every exported function has roxygen documentation with `@param`,
    `@return`, `@family` where it fits, and an `@examples` section that
    runs. Wrap examples that need CmdStan or a model fit in
    `@examplesIf` rather than `\dontrun{}`.
24. Code passes `lintr::lint_package()` with the repository’s `.lintr`.
    Keep lines under 80 characters.
25. Internal helpers start with `.edt_` and carry `@keywords internal`.
26. The Stan likelihood and its R reference
    ([`.edt_upward()`](https://epidisttree.epinowcast.org/reference/dot-edt_upward.md))
    change together. Every change to one is covered by a test that they
    agree.

## Compute

Model fits and Stan compiles are heavy, and this package is often worked
on by several agents on one machine. Check load with `uptime` before a
fit or benchmark, and wait if it exceeds the core count. Use one chain
on one core for checks. Pages that fit models live in
`vignettes/articles/`, so pkgdown runs them live and `R CMD check` does
not. Keep their fits small, and precompute one only if it is too slow to
run in the pkgdown workflow.
