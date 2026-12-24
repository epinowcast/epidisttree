# Checks of the default onset curve

Results for issue 919, which asks which onset curve samples well.
The rules and simulated line lists are in `../turning.R`.

- `fits/` has a summary of each of the 249 fits, from runs 51578225090 and 51603037609.
- `old-default/` has the old default on the ten steady declines, from run 51511587124. It keeps the draws of the curve for the last eight days only.
- The `.txt` files are the tables printed by the scripts of the same name.

To print the tables again, install the package from this commit and run these from its root.

```sh
Rscript inst/dev/bench/turning-read.R inst/dev/bench/turning-results/fits
Rscript inst/dev/bench/turning-extra.R inst/dev/bench/turning-results/fits inst/dev/bench/turning-results/old-default
Rscript inst/dev/bench/turning-k8.R inst/dev/bench/turning-results/fits inst/dev/bench/turning-results/old-default
Rscript inst/dev/bench/turning-counts.R
```
