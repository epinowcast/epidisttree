# Prints the tasks of the array for the runs picked by the `CC_*` variables,
# such as `31-60`, its time limit, and how many tasks run at once. A task is a
# row of `runs` in `design.R`. The limits are those of the largest line list
# picked. Fewer tasks run at once at 1000 people, as those fits slow down most
# on a busy node.
args <- commandArgs(FALSE)
here <- dirname(sub("^--file=", "", args[grepl("^--file=", args)][1]))
suppressPackageStartupMessages(source(file.path(here, "..", "design.R")))

picked <- selected_runs()
stopifnot("no runs picked" = nrow(picked) > 0)
spans <- split(picked$row, cumsum(c(1, diff(picked$row) != 1)))
tasks <- map_chr(spans, \(x) paste(unique(range(x)), collapse = "-"))

largest <- as.character(max(picked$size))
hours <- c("100" = 1, "300" = 3, "1000" = 8)[[largest]]
if ("latent" %in% tools) {
  # Room for one chain that is slow from start to end.
  latent_hours <- c("100" = 9, "300" = 33)
  if (!largest %in% names(latent_hours)) {
    stop("the latent model is only fitted to 100 and 300 people, set CC_SIZES")
  }
  hours <- hours + latent_hours[[largest]]
}
at_once <- c("100" = 16, "300" = 16, "1000" = 8)[[largest]]
cat(paste(tasks, collapse = ","), sprintf("%02d:00:00", hours), at_once, "\n")
