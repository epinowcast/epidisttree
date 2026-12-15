# epidisttree: Real-Time Delay Estimation and Date Imputation from Error-Prone Line Lists

Estimates the delays between events in an epidemiological line list,
such as onset to hospital admission and admission to death, while
allowing for recorded dates that are wrong, dates that are missing and
events that have not happened yet. True event dates are linked by delays
on a tree, and each recorded date may be wrong or missing. It draws on
Knock and Nash (2026) <https://github.com/epic-ic/chronofix>, Ward et
al. (2022)
[doi:10.1136/bmj-2022-073153](https://doi.org/10.1136/bmj-2022-073153) ,
Funk (2026) <https://github.com/epiforecasts/cfrnow>, Funk and Abbott
(2026) <https://github.com/epiforecasts/andv-linelist-analysis> and
Abbott (2026) <https://github.com/EpiAware/ComposedDistributions.jl>.
The true dates and error indicators are summed out rather than sampled.
The model is an 'epidist' model type, so it is fitted with 'brms' and
every delay, the error probability and the missingness probability can
take a 'brms' formula. The date of the first event in each row has a
smooth latent incidence curve by default, which reduces bias in the
imputed dates when incidence changes. Right censoring of events that
have not happened yet and right truncation of the line list on its entry
event are accounted for, so it can be used in real-time outbreak
settings. The censored delay distributions come from 'primarycensored'
(Abbott et al. 2026)
[doi:10.5281/zenodo.13632839](https://doi.org/10.5281/zenodo.13632839) ,
building on Park et al. (2024)
[doi:10.1101/2024.01.12.24301247](https://doi.org/10.1101/2024.01.12.24301247)
and Charniga et al. (2024)
[doi:10.1371/journal.pcbi.1012520](https://doi.org/10.1371/journal.pcbi.1012520)
.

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
