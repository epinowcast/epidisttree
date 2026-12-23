# With the people's rows spread evenly over the window, is the growth prior of
# the unpenalised splines in curves.R the same for any number of people and on
# every machine? Design matrices only, no fit. The package puts these rows on
# day 0, so the data are made here.
suppressPackageStartupMessages(library(brms))
spread <- function(n, W) as.integer((seq_len(n) - 0.5) * W / n)
forms <- c(
  TF = "s(root_day, k = 4, fx = TRUE)",
  CF = "s(root_day, k = 4, bs = \"cr\", fx = TRUE)",
  TF8 = "s(root_day, k = 8, fx = TRUE)"
)
for (v in names(forms)) for (W in c(24, 71, 88, 120, 269)) {
  for (n in c(20, 30, 100, 295:303, 1000)) for (day0 in c(TRUE, FALSE)) {
    d <- data.frame(
      y = 0, root_day = c(if (day0) rep(0, n) else spread(n, W), 0:(W - 1))
    )
    x <- unclass(make_standata(as.formula(paste("y ~", forms[[v]])), d))$Xs
    growth <- diff(x[n + seq_len(W), ])
    growth <- 0.25 * sweep(growth, 2, apply(abs(growth), 2, max), "/")
    sd <- sqrt(rowSums(growth^2))[c(1, W %/% 2, W - 1)]
    cat(
      "RESULT", v, W, n, if (day0) "day0" else "spread",
      sprintf("%.8f", c(sd, sum(tcrossprod(growth)) / W^2)), "\n"
    )
  }
}
