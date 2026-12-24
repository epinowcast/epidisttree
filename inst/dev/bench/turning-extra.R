# Rscript turning-extra.R RESULTS DECLINE. Two comparisons of the new default
# with the old one that were asked for after the results of turning.R were
# read, so they are not part of its rules. RESULTS is the folder of its results.
# DECLINE has the fits of decline.R, whose version S is the old default on the
# ten declining lists, fitted at an earlier commit with the same list and seed.
# - The size of the error in growth in the last week, paired by list.
# - The old default on the declining lists, by the rules of turning.R.
eval(parse("inst/dev/bench/turning.R"))
folder <- commandArgs(TRUE)
options(width = 200, digits = 3)
files <- list.files(folder[1], "[.]rds$", recursive = TRUE, full.names = TRUE)
all <- lapply(files, readRDS)
results <- function(what) bind_rows(lapply(all, `[[`, what))
interval <- function(x) {
  half <- stats::qt(0.975, length(x) - 1) * stats::sd(x) / sqrt(length(x))
  data.frame(
    lists = length(x), average = mean(x), lower = mean(x) - half,
    upper = mean(x) + half, higher_in = sum(x > 0)
  )
}

decline <- kinds[kinds$kind == "decline", ]
earlier <- lapply(decline$seeds[[1]], function(seed) {
  path <- function(end) {
    out <- list.files(
      folder[2], paste0("^decline-S-", seed, end, "$"),
      recursive = TRUE, full.names = TRUE
    )
    stopifnot(length(out) == 1)
    out
  }
  shown <- readRDS(path("-shown.rds"))
  m <- posterior::as_draws_matrix(readRDS(path(".rds")))
  m <- m[, grepl("^edt_lq", colnames(m))]
  lq <- matrix(as.numeric(m), nrow(m))
  stopifnot(ncol(lq) %in% c(8, 90)) # the saved copy has the last 8 days
  tag <- function(x) mutate(x, kind = "decline", seed = !!seed, version = "S")
  list(
    growth = tag(data.frame(
      what = "last week", quants(apply(lq, 1, last_week)), true = -0.05
    )),
    people = tag(shown$people), estimates = tag(shown$estimates)
  )
})
from_earlier <- function(what) bind_rows(lapply(earlier, `[[`, what))

growth <- bind_rows(results("growth"), from_earlier("growth")) |>
  filter(what == "last week", version != "U") |>
  mutate(
    error = median - true, size = abs(error), width = upper - lower,
    held = lower <= true & upper >= true
  )
growth <- bind_rows(
  growth, growth |> filter(grepl("^turn", kind)) |> mutate(kind = "turn, all")
)
cat("\n## Growth in the last week\n")
growth |>
  summarise(
    lists = n(), true = mean(true), median = mean(median),
    error = mean(error), size = mean(size), width = mean(width),
    held = sum(held), .by = c(kind, version)
  ) |>
  arrange(kind) |>
  as.data.frame() |>
  print(row.names = FALSE)
cat("\n## Size of the error in it, new less another version\n")
new <- filter(growth, version == "new")
growth |>
  filter(version != "new") |>
  inner_join(new, by = c("kind", "seed"), suffix = c("", ".new")) |>
  filter(n() > 1, .by = c(kind, version)) |>
  summarise(
    interval(size.new - size),
    only_new_held = sum(held.new & !held), only_other_held = sum(held & !held.new),
    .by = c(kind, version)
  ) |>
  as.data.frame() |>
  print(row.names = FALSE)

cat("\n## Declining lists: onsets, new less the old default\n")
people <- bind_rows(results("people"), from_earlier("people")) |>
  filter(kind == "decline", version %in% c("new", "S"))
onsets <- bind_rows(
  mutate(people, who = "everyone"), mutate(filter(people, late), who = "recent")
) |>
  summarise(
    error = mean(mean), size = mean(abs(mean)), covered = mean(covered),
    n = n(), .by = c(seed, version, who)
  )
onsets |>
  summarise(
    interval(error), size = mean(size), coverage = weighted.mean(covered, n),
    .by = c(version, who)
  ) |>
  print(row.names = FALSE)
both <- inner_join(
  filter(onsets, version == "new"), filter(onsets, version == "S"),
  by = c("seed", "who"), suffix = c(".new", ".S")
)
print(summarise(both, interval(size.new - size.S), .by = who), row.names = FALSE)
cat("Signed\n")
print(
  summarise(both, interval(error.new - error.S), .by = who),
  row.names = FALSE
)

cat("\n## Declining lists: distance of delays from the truth (sds)\n")
simulated <- c(
  "report mean" = 15, "report sd" = 10, "hosp mean" = 20, "hosp sd" = 12,
  perror = 0.05
)
distance <- bind_rows(
  filter(results("estimates"), kind == "decline", version == "new"),
  mutate(from_earlier("estimates"), what = sub("onset to ", "", what))
) |>
  mutate(distance = abs(median - simulated[what]) / sd)
stopifnot(!anyNA(distance$distance))
inner_join(
  filter(distance, version == "new"), filter(distance, version == "S"),
  by = c("seed", "what"), suffix = c(".new", ".S")
) |>
  summarise(
    interval(distance.new - distance.S),
    shift = mean((median.new - median.S) / sd.S), .by = what
  ) |>
  print(row.names = FALSE)
