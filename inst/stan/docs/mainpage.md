# epidisttree Stan functions

[![License: MIT](https://img.shields.io/badge/License-MIT-yellow.svg)](https://opensource.org/licenses/MIT)

`epidisttree` fits line lists with several event dates per individual, allowing for wrong, missing and not yet happened dates, as an `epidist` model fitted with `brms`.
This documentation covers its Stan functions.
The marginal model sums over the true event dates of each individual.
Its vectorised lpmf is in `tree_lpmf.stan`.
The latent model samples a time for every event.
Its lpmf is in `tree_latent_lpmf.stan`.
The R package fills in both for each model's delays and events.
The daily delay pmfs come from the [primarycensored](https://primarycensored.epinowcast.org/stan/) Stan functions.

Each function page gives its purpose, parameters, return value and call graph.
The sources the functions draw on are listed on the group page.

Click [here](https://epidisttree.epinowcast.org/) to return to the main website.
