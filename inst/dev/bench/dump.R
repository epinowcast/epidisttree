suppressMessages(library(brms)); W <- 120; d <- data.frame(y=rep(0,W), root_day=seq_len(W))
saveRDS(standata(y ~ s(root_day, k=8, fx=TRUE), d)$Xs, commandArgs(TRUE)[1])
