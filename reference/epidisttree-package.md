# epidisttree: Real-Time Delay Estimation and Date Imputation from Error-Prone Line Lists

Estimates the delays between events in an epidemiological line list,
such as onset to hospital admission and admission to death, while
allowing for recorded dates that are wrong, dates that are missing and
events that have not happened yet. True event dates are linked by delays
on a tree, in which each event after the first follows one earlier
event, and each recorded date may be wrong or missing. It draws on Knock
and Nash (2026) <https://github.com/epic-ic/chronofix>, Ward et al.
(2022)
[doi:10.1136/bmj-2022-073153](https://doi.org/10.1136/bmj-2022-073153) ,
Funk (2026) <https://github.com/epiforecasts/cfrnow>, Funk and Abbott
(2026) <https://github.com/epiforecasts/andv-linelist-analysis> and
Abbott (2026) <https://github.com/EpiAware/ComposedDistributions.jl>. By
default the true dates and error indicators are marginalised out of the
likelihood, using censored delay distributions from 'primarycensored'
(Abbott et al. 2026)
[doi:10.5281/zenodo.13632839](https://doi.org/10.5281/zenodo.13632839) ,
which build on Park et al. (2024)
[doi:10.1101/2024.01.12.24301247](https://doi.org/10.1101/2024.01.12.24301247)
and Charniga et al. (2024)
[doi:10.1371/journal.pcbi.1012520](https://doi.org/10.1371/journal.pcbi.1012520)
. The model is an 'epidist' model type fitted with 'brms', so every
delay, the error probability and the missingness probability can take a
'brms' formula. By default we assume that the date of each person's
first event follows a smooth latent incidence curve, which reduces bias
in imputed dates when incidence is changing. Our method also allows for
real-time delay estimation, adjusting for right censoring of events that
have not yet happened and for right truncation of the line list on its
entry event. It can also nowcast the line list, giving the events still
to be reported for each person already in it.

## See also

Useful links:

- <https://epidisttree.epinowcast.org/>

- <https://github.com/epinowcast/epidisttree>

- Report bugs at <https://github.com/epinowcast/epidisttree/issues>

## Author

**Maintainer**: Sam Abbott <contact@samabbott.co.uk>
([ORCID](https://orcid.org/0000-0001-8057-8037)) \[copyright holder\]

Authors:

- Sam Abbott <contact@samabbott.co.uk>
  ([ORCID](https://orcid.org/0000-0001-8057-8037)) \[copyright holder\]
