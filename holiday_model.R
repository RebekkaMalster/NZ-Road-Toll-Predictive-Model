# ============================================================
# NZ holiday lead-up driver behaviour model
# Flags each holiday's lead-up as HIGH, LOW or within (± limits)
# and runs a pooled test across all holiday lead-ups
# ============================================================

library(MASS)
library(splines)
library(timeDate)   # holidayNZ()
library(dplyr)
library(tidyr)
library(readr)
library(lubridate)

set.seed(42)

# ---- 1. Settings ----
K    <- 3      # days in the lead-up window, including the holiday itself
Z    <- 1.96   # ± limit in SDs: 1.96 ≈ 95%, 2.58 ≈ 99%
NSIM <- 5000

# ---- 2. Load daily data ----
# Expected columns: date (YYYY-MM-DD), deaths (integer)
d <- read_csv("nz_daily_deaths.csv", show_col_types = FALSE) |>
  transmute(date = as.Date(date), deaths = as.integer(deaths)) |>
  arrange(date) |>
  mutate(
    t   = as.numeric(date - min(date)) / 365.25,
    dow = factor(wday(date)),
    mon = factor(month(date))
  )

# ---- 3. NZ public holidays and lead-up windows ----
yrs  <- year(min(d$date)):year(max(d$date))
hols <- as.Date(unlist(lapply(yrs, function(y) as.character(holidayNZ(y)))))

win <- tibble(hol = hols) |>
  rowwise() |>
  mutate(date = list(hol - (K - 1):0)) |>   # e.g. K = 3 gives hol-2, hol-1, hol
  ungroup() |>
  unnest(date)

d <- d |> mutate(in_window = date %in% win$date)

# ---- 4. Baseline model: normal calendar, excluding holiday windows ----
base_fit <- glm.nb(
  deaths ~ ns(t, df = 6) + dow + mon,
  data = filter(d, !in_window)
)

# ---- 5. ± limits for a set of days, from simulation ----
window_limits <- function(model, newdata, nsim = NSIM, z = Z) {
  tt <- delete.response(terms(model))
  mf <- model.frame(tt, newdata, na.action = na.pass, xlev = model$xlevels)
  X  <- model.matrix(tt, mf)

  b   <- MASS::mvrnorm(nsim, coef(model), vcov(model))
  mu  <- exp(X %*% t(b))                                   # days x nsim
  y   <- matrix(rnbinom(length(mu), size = model$theta, mu = mu), nrow = nrow(mu))
  tot <- colSums(y)                                        # window total per simulation

  centre <- mean(tot)
  half   <- z * sd(tot)
  c(expected = centre,
    low      = centre - half,
    high     = centre + half)
}

# ---- 6. Compare each holiday's lead-up with its limits ----
results <- lapply(split(win, win$hol), function(w) {
  nd  <- filter(d, date %in% w$date)
  lim <- window_limits(base_fit, nd)
  obs <- sum(nd$deaths)

  data.frame(
    holiday  = unique(w$hol),
    days     = nrow(nd),
    observed = obs,
    expected = round(lim["expected"], 1),
    low      = round(lim["low"], 1),
    high     = round(lim["high"], 1),
    flag     = case_when(
      obs > lim["high"] ~ "HIGH",
      obs < lim["low"]  ~ "LOW",
      TRUE              ~ "within"
    ),
    low_possible = lim["low"] > 0   # FALSE means a LOW flag cannot occur for this holiday
  )
})

holiday_report <- bind_rows(results) |>
  arrange(holiday) |>
  mutate(note = if_else(low_possible, "", "LOW not possible (lower limit below 0)"))

print(holiday_report)

# ---- 7. Pooled test: is the lead-up different overall? ----
d$pre_hol <- as.integer(d$in_window)

pooled <- glm.nb(deaths ~ ns(t, df = 6) + dow + mon + pre_hol, data = d)

est <- coef(summary(pooled))["pre_hol", ]
rr  <- exp(est["Estimate"])
ci  <- exp(est["Estimate"] + c(-1, 1) * 1.96 * est["Std. Error"])

pooled_result <- data.frame(
  rate_ratio = round(rr, 3),
  lo95       = round(ci[1], 3),
  hi95       = round(ci[2], 3),
  p_value    = signif(est["Pr(>|z|)"], 3)
)

print(pooled_result)

# ---- 8. Diagnostics ----
# Pearson dispersion of the baseline should be near 1
dispersion <- sum(residuals(base_fit, type = "pearson")^2) / base_fit$df.residual
cat("Baseline dispersion:", round(dispersion, 3), "\n")

# Overlapping windows: days counted more than once
cat("Window-days:", sum(d$in_window), " Unique days:", n_distinct(win$date), "\n")
