# The basis of `bs = "tp"` as brms uses it, with the slope's share taken out of
# each bend over the distinct days. The penalty is the one of "tp", unchanged.
smooth.construct.oth.smooth.spec <- function(object, data, knots) {
  data <- as.data.frame(data[object$term]); spec <- object; class(spec) <- "tp.smooth.spec"; spec$by <- "NA"; spec$id <- NULL
  base <- mgcv::smoothCon(spec, data, knots, absorb.cons = TRUE, diagonal.penalty = TRUE)[[1]]
  S <- base$S[[1]]; free <- which(diag(S) < 1e-8 * max(diag(S))); stopifnot(length(free) == 1, max(abs(S - diag(diag(S)))) < 1e-10 * max(S))
  days <- sort(unique(data[[object$term]])); X <- mgcv::PredictMat(base, stats::setNames(data.frame(days), object$term)); X <- scale(X, scale = FALSE)
  turn <- diag(ncol(X)); turn[free, -free] <- -crossprod(X[, free], X[, -free]) / sum(X[, free]^2)
  object$base <- base; object$turn <- turn; object$X <- base$X %*% turn; object$S <- list(S)
  object$rank <- base$rank; object$null.space.dim <- 1; object$df <- ncol(object$X); object$C <- matrix(0, 0, ncol(object$X)); object$no.rescale <- TRUE
  class(object) <- "oth.smooth"; object
}
Predict.matrix.oth.smooth <- function(object, data) mgcv::PredictMat(object$base, data.frame(data[object$term])) %*% object$turn
registerS3method("smooth.construct", "oth.smooth.spec", smooth.construct.oth.smooth.spec, envir = asNamespace("mgcv"))
registerS3method("Predict.matrix", "oth.smooth", Predict.matrix.oth.smooth, envir = asNamespace("mgcv"))
