# Rscript turning-read.R FOLDER. Applies the rules of turning.R to its results.
eval(parse("inst/dev/bench/turning.R"))
files <- list.files(commandArgs(TRUE)[1], "[.]rds$",
  recursive = TRUE, full.names = TRUE
)
all <- lapply(files, readRDS)
results <- function(what) bind_rows(lapply(all, `[[`, what))
options(width = 200, digits = 3)
show <- function(title, x) {
  cat("\n##", title, "\n")
  print(as.data.frame(x), row.names = FALSE)
}

wanted <- bind_rows(lapply(seq_len(nrow(kinds)), function(i) {
  tidyr::expand_grid(
    kind = kinds$kind[i], seed = as.numeric(kinds$seeds[[i]]),
    version = kinds$versions[[i]]
  )
}))
checks <- left_join(wanted, results("check"), by = c("kind", "seed", "version"))
# The turn lists are read together, and also at each time after the peak.
grouped <- function(x) {
  turn <- grepl("^turn", x$kind)
  bind_rows(
    mutate(x, group = kind),
    if (any(turn)) mutate(x[turn, ], group = "turn, all")
  )
}

show("Fits with no result", filter(checks, is.na(good))[1:3])
show("Fits that are not good", filter(checks, !good))
show("Sampling", checks |>
  filter(!is.na(good)) |>
  grouped() |>
  summarise(
    fits = n(), good = sum(good), divergences = sum(divergent),
    most_gradients = max(gradients), .by = c(group, version)
  ))

interval <- function(x) {
  x <- x[!is.na(x)]
  half <- if (length(x) > 1) {
    stats::qt(0.975, length(x) - 1) * stats::sd(x) / sqrt(length(x))
  } else {
    NA
  }
  data.frame(
    lists = length(x), average = mean(x), lower = mean(x) - half,
    upper = mean(x) + half
  )
}

# Onsets: one row a list, for recent people and for everyone.
people <- results("people")
onsets <- bind_rows(
  mutate(people, who = "everyone"),
  mutate(filter(people, late), who = "recent")
) |>
  summarise(
    people = n(), error = mean(mean), size = mean(abs(mean)),
    covered = sum(covered), .by = c(kind, seed, version, who)
  ) |>
  grouped()
show("Onsets", onsets |>
  summarise(
    interval(error),
    size = mean(size), people = sum(people), coverage = sum(covered) / people,
    .by = c(group, version, who)
  ) |>
  arrange(who, group))

estimates <- results("estimates") |>
  mutate(
    signed = (median - true) / sd, distance = abs(signed),
    held = lower <= true & upper >= true
  ) |>
  grouped()
show("Delays and perror", estimates |>
  summarise(
    true = true[1], median = mean(median), interval(signed),
    held = sum(held), .by = c(group, version, what)
  ))

growth <- results("growth") |>
  mutate(held = lower <= true & upper >= true) |>
  grouped()
show("Growth a day", growth |>
  filter(version != "U") |>
  summarise(
    lists = n(), true = mean(true), median = mean(median),
    lower = mean(lower), upper = mean(upper), held = sum(held),
    .by = c(group, version, what)
  ) |>
  arrange(what, group))
show("Share of onsets on the wrong day", results("misplaced") |>
  grouped() |>
  summarise(misplaced = mean(misplaced), .by = c(group, version)))

# Paired differences, the first version less the second.
fast <- c("grow20", "grow30", "small20", "small30")
pairs <- bind_rows(
  tibble(
    group = c("decline", fast, "waves"), one = "new", two = "old"
  ),
  tibble(group = "waves", one = c("new8", "old8"), two = c("old8", "old")),
  tibble(group = fast, one = "new", two = "E"),
  tidyr::expand_grid(
    group = c("turn, all", paste0("turn", c(5, 10, 20, 30))), one = "new",
    two = c("new8", "S", "U")
  ),
  tibble(group = "long10", one = "new", two = c("S", "U"))
)
good <- filter(checks, good)
paired <- function(x, by, values) {
  bind_rows(lapply(seq_len(nrow(pairs)), function(i) {
    p <- pairs[i, ]
    a <- filter(x, group == p$group, version == p$one)
    b <- filter(x, group == p$group, version == p$two)
    out <- inner_join(a, b, by = c("group", "kind", "seed", by))
    if (nrow(out) == 0) return(NULL)
    for (v in values) {
      out[[v]] <- out[[paste0(v, ".x")]] - out[[paste0(v, ".y")]]
    }
    is_good <- function(v) {
      paste(out$kind, out$seed, v) %in%
        paste(good$kind, good$seed, good$version)
    }
    out$both_good <- is_good(p$one) & is_good(p$two)
    out$pair <- paste(p$one, "less", p$two)
    out
  }))
}
verdict <- function(group, lower, average, upper, limit) {
  case_when(
    is.na(lower) ~ "one list",
    group == "long10" ~ "described only",
    average > limit & lower > 0 ~ "WORSE",
    upper < limit ~ "not worse",
    .default = "not settled"
  )
}
judge_onsets <- function(x) {
  x |>
    summarise(
      interval(size),
      shift = mean(error), .by = c(group, pair, who)
    ) |>
    mutate(result = verdict(
      group, lower, average, upper, if_else(who == "recent", 1, 0.25)
    )) |>
    arrange(who)
}
d_onsets <- paired(onsets, "who", c("size", "error"))
show("Size of onset error, paired (days)", judge_onsets(d_onsets))
show(
  "The same, both fits good", judge_onsets(filter(d_onsets, both_good))
)
d_delays <- paired(estimates, "what", "distance") |>
  mutate(shift = (median.x - median.y) / sd.y)
judge_delays <- function(x) {
  x |>
    summarise(interval(distance), shift = mean(shift), .by = c(
      group, pair, what
    )) |>
    mutate(result = paste0(
      if_else(average > 0.5, "FLAG", ""),
      if_else(abs(shift) >= 0.3, " moves", "")
    ))
}
show("Distance of delays from the truth, paired (sds)", judge_delays(d_delays))
show("The same, both fits good", judge_delays(filter(d_delays, both_good)))
show("Growth a day, paired", paired(
  filter(growth, version != "U"), "what", "median"
) |>
  summarise(interval(median), .by = c(group, pair, what)) |>
  mutate(result = if_else(
    group %in% fast & what == "last week" & average < -0.02 &
      pair == "new less old", "PULLED DOWN", ""
  )))

# B: is each version right, on all lists, and where the end of the curve is not?
turn <- function(x) filter(x, group == "turn, all")
ends <- growth |>
  turn() |>
  filter(what == "last week") |>
  select(kind, seed, version, end_held = held)
right <- function(x, lists) {
  inner_join(turn(x), lists, by = c("kind", "seed", "version"))
}
show("End of the curve", ends |>
  summarise(
    lists = n(), held = sum(end_held), needed = 16, .by = version
  ) |>
  mutate(right = lists == 20 & held >= needed))
for (case in c("all lists", "end of the curve wrong", "end right")) {
  lists <- switch(case,
    "all lists" = ends,
    "end of the curve wrong" = filter(ends, !end_held),
    filter(ends, end_held)
  )
  if (nrow(lists) == 0) {
    cat("\n## No lists:", case, "\n")
    next
  }
  # 16 of 20, in proportion where there are fewer lists.
  show(paste("Delays right?", case), right(estimates, lists) |>
    summarise(
      lists = n(), held = sum(held), signed = mean(signed),
      .by = c(version, what)
    ) |>
    mutate(right = held >= 0.8 * lists & abs(signed) <= 0.5))
  show(paste("Onsets right?", case), right(onsets, lists) |>
    summarise(
      interval(error),
      coverage = sum(covered) / sum(people), .by = c(version, who)
    ) |>
    mutate(right = coverage >= 0.8 & (
      abs(average) <= if_else(who == "recent", 1, 0.5) |
        (!is.na(lower) & lower <= 0 & upper >= 0)
    )))
}
