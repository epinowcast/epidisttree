# Test branch only: run the fits of one chunk of the growth rates article.
x <- readLines("vignettes/articles/growth-rates.Rmd.orig")
chunk <- function(l) {
  i <- grep(paste0("^```\\{r ", l, "[,}]"), x)[1]
  j <- i + which(x[(i + 1):length(x)] == "```")[1]
  return(parse(text = x[(i + 1):(j - 1)]))
}
for (l in c("packages", "delays", "simulate-setup", "simulate",
            "summarise-fit", "fit-epidisttree", Sys.getenv("CHUNK"))) {
  eval(chunk(l), globalenv())
}
