# Rscript turning-k8.R RESULTS DECLINE. The cost of k = 8 against k = 4, and how it
# did in the declining lists, by the rules of turning.R. RESULTS has the results
# of turning.R and DECLINE the fits of decline.R, as in turning-extra.R.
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
    people = tag(shown$people), estimates = tag(shown$estimates),
    check = tag(shown$check)
  )
})
from_earlier <- function(what) bind_rows(lapply(earlier, `[[`, what))

group_of <- function(x) {
  bind_rows(
    x, x |> filter(grepl("^turn", kind)) |> mutate(kind = "turn, all")
  )
}
show <- function(title, x) {
  cat("\n##", title, "\n")
  print(as.data.frame(x), row.names = FALSE)
}
pairs <- function(x, by, value) {
  one <- filter(x, version == "new8") |> select(kind, seed, all_of(c(by, value)))
  x |>
    filter(version %in% c("new", "S")) |>
    inner_join(one, by = c("kind", "seed", by), suffix = c("", ".new8")) |>
    mutate(difference = .data[[paste0(value, ".new8")]] - .data[[value]])
}
used <- c("new", "new8", "S")

checks <- bind_rows(results("check"), from_earlier("check")) |>
  filter(version %in% used) |>
  mutate(
    bulk_per_1000 = 1000 * bulk / gradients,
    tail_per_1000 = 1000 * tail / gradients
  ) |>
  group_of()
show("Cost: lowest ESS of a fit, averaged over fits", checks |>
  summarise(
    fits = n(), good = sum(good), gradients = mean(gradients),
    bulk = mean(bulk), tail = mean(tail), bulk_per_1000 = mean(bulk_per_1000),
    tail_per_1000 = mean(tail_per_1000), .by = c(kind, version)
  ) |>
  filter(any(version == "new8"), .by = kind))
show("Fits of new8 that are not good", filter(checks, !good, version == "new8"))
ratios <- lapply(c("gradients", "bulk_per_1000", "tail_per_1000"), function(v) {
  checks[[v]] <- log(checks[[v]])
  pairs(checks, character(), v) |>
    filter(n() > 1, .by = c(kind, version)) |>
    summarise(interval(difference), .by = c(kind, version)) |>
    mutate(across(c(average, lower, upper), exp), what = v)
})
show("Ratio of new8 to another version, paired", bind_rows(ratios))

growth <- bind_rows(results("growth"), from_earlier("growth")) |>
  filter(what == "last week", version %in% used) |>
  mutate(
    error = median - true, size = abs(error), width = upper - lower,
    held = lower <= true & upper >= true
  ) |>
  group_of()
show("Growth in the last week", growth |>
  filter(any(version == "new8"), .by = kind) |>
  summarise(
    lists = n(), median = mean(median), error = mean(error),
    size = mean(size), width = mean(width), held = sum(held),
    .by = c(kind, version)
  ))
show("Size of the error in it, new8 less another", pairs(
  growth, character(), "size"
) |>
  filter(n() > 1, .by = c(kind, version)) |>
  summarise(interval(difference), .by = c(kind, version)))

people <- bind_rows(results("people"), from_earlier("people")) |>
  filter(version %in% used)
onsets <- bind_rows(
  mutate(people, who = "everyone"), mutate(filter(people, late), who = "recent")
) |>
  summarise(
    error = mean(mean), size = mean(abs(mean)), covered = sum(covered),
    n = n(), .by = c(kind, seed, version, who)
  ) |>
  group_of()
show("Onsets", onsets |>
  filter(any(version == "new8"), n() > 3, .by = c(kind, who)) |>
  filter(n() > 1, .by = c(kind, version, who)) |>
  summarise(
    interval(error), size = mean(size), coverage = sum(covered) / sum(n),
    .by = c(kind, version, who)
  ))
judged <- function(value) {
  pairs(onsets, "who", value) |>
    filter(n() > 1, .by = c(kind, version, who)) |>
    summarise(interval(difference), .by = c(kind, version, who))
}
show("Size of onset error, new8 less another", judged("size") |>
  mutate(
    limit = if_else(who == "recent", 1, 0.25),
    result = case_when(
      average > limit & lower > 0 ~ "WORSE",
      upper < limit ~ "not worse", .default = "not settled"
    )
  ))
show("Signed onset error, new8 less another", judged("error"))

simulated <- c(
  "report mean" = 15, "report sd" = 10, "hosp mean" = 20, "hosp sd" = 12,
  perror = 0.05
)
distance <- bind_rows(
  results("estimates"),
  mutate(from_earlier("estimates"), what = sub("onset to ", "", what))
) |>
  filter(kind == "decline", version %in% used) |>
  mutate(distance = abs(median - simulated[what]) / sd)
stopifnot(!anyNA(distance$distance))
show("Declining lists: distance of delays (sds), new8 less another", pairs(
  distance, "what", "distance"
) |>
  summarise(interval(difference), .by = c(version, what)) |>
  mutate(result = if_else(average > 0.5, "FLAG", "")))
