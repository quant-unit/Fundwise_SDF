# How early must the first public report of a venture fund be? Test on the licensed Preqin venture funds.
# Flows up to the first report are treated as unknown: only their totals are kept, later flows only as
# totals between September reports. The early flows are then spread out again in two ways:
#   even  evenly over all quarters since the start
#   irr   paid in over five years, payouts tilted so that the fund's IRR at the first report is matched
# With the later flows known, matching the lifetime IRR is the same condition.
# Run from r_project/: LANG=en_US.UTF-8 Rscript empirical/public/sources/first_report_test.R
suppressPackageStartupMessages({
  library(data.table)
  source("helper/public_cf_engine.R")
})
ff5 <- load_benchmark_factors("empirical/data_prepared_2026/ff5_factors.csv")
p <- fread("empirical/data_prepared_2026_c/preqin_cashflows_EW_NAV.csv")[type == "VC" & Vintage %in% 1985:2005]
p[, Date := as.Date(Date)]
p[, end := max(Date), by = Fund.ID]
p[is.na(NAV), NAV := 0]
quarters <- seq(as.Date("1980-01-01"), as.Date("2022-01-01"), by = "quarter") - 1
samples <- list("1985-2005" = 1985:2005, "1990-2005" = 1990:2005, "1985-1996" = 1985:1996, "1997-2005" = 1997:2005)
cores <- if (.Platform$OS.type == "unix") 8L else 1L

irr <- function(cf, age) tryCatch(uniroot(function(r) sum(cf * exp(-r * age)), c(-1, 5))$root, error = function(e) NA_real_)

estimate <- function(x, multiple = 1) {
  x <- copy(x)[Date == end, CF := CF + (multiple - 1) * NAV]
  x[, DIS := CF - CON]
  x <- x[Vintage %in% unique(x[, .(Vintage, Fund.ID)])[, .N, by = Vintage][N >= 2L, Vintage]]
  q <- build_cf_panel_quad(as.data.frame(x[, .(Fund.ID, Date, CF, NAV, CON, DIS, Vintage, type, Size)]))
  a <- run_cf_benchmark(q$ew, q$vyp_ew, ff5, "VC", label = "VC", dataset_id = "Preqin", weighting = "EW", beta_null = 0,
                        alpha_anchor = 0, H_override_yr = 12.5, do_curve = FALSE, do_fixed_beta = FALSE)$summary
  data.table(V = a$V, funds = a$n_units, beta = sprintf("%.2f (%.2f)", a$b1d_unorm, a$b1d_unorm_se))
}

hide_early_flows <- function(first, rule) {
  reports <- as.Date(paste0(1980:2025, "-09-30"))
  reports <- c(first, reports[reports > first])
  p[, {
    q <- quarters[quarters >= min(Date) & quarters <= max(Date)]
    last_nav <- NAV[Date == end]
    payout <- CF - CON
    payout[Date == end] <- payout[Date == end] - last_nav
    bin <- findInterval(as.integer(Date), as.integer(reports) + 1L)
    q_bin <- findInterval(as.integer(q), as.integer(reports) + 1L)
    con <- dis <- numeric(length(q))
    for (b in unique(bin)) {
      now <- bin == b
      w <- which(q_bin == b)
      paid <- rep(1 / length(w), length(w))
      out <- paid
      if (b == 0L && rule == "irr" && length(w) > 8L && sum(payout[now]) > 0) {
        age <- (seq_along(w) - 1) / 4
        paid <- (age < 5) / sum(age < 5)
        true_age <- as.numeric(Date[now] - min(Date)) / 365.25
        nav <- NAV[now][which.max(Date[now])]
        target <- irr(c(CON[now] + payout[now], nav), c(true_age, max(true_age)))
        tilt <- function(k) {
          z <- exp(k * (age - mean(age))) * (age >= 1)
          z / sum(z)
        }
        miss <- function(k) irr(c(sum(CON[now]) * paid + sum(payout[now]) * tilt(k), nav), c(age, max(age))) - target
        k <- tryCatch(uniroot(miss, c(-2, 2))$root, error = function(e) {
          m <- abs(vapply(c(-2, 0, 2), miss, numeric(1)))
          if (all(is.na(m))) 0 else c(-2, 0, 2)[which.min(m)]
        })
        out <- tilt(k)
      }
      con[w] <- sum(CON[now]) * paid
      dis[w] <- sum(payout[now]) * out
    }
    dis[length(q)] <- dis[length(q)] + last_nav
    nav <- NAV[match(q, Date)]
    .(Date = q, CF = con + dis, NAV = fifelse(is.na(nav), 0, nav), CON = con, end = end[1])
  }, by = .(Fund.ID, Vintage, type, Size)]
}

run <- function(panels) {
  jobs <- CJ(panel = names(panels), sample = names(samples), sorted = FALSE)
  r <- parallel::mclapply(seq_len(nrow(jobs)), function(i) {
    cbind(jobs[i], estimate(panels[[jobs$panel[i]]][Vintage %in% samples[[jobs$sample[i]]]]))
  }, mc.cores = cores)
  stopifnot(all(vapply(r, is.data.frame, logical(1))))
  dcast(rbindlist(r), factor(panel, names(panels)) ~ factor(sample, names(samples)), value.var = "beta")
}

cases <- CJ(first = c("1995-09-30", "1997-09-30", "1999-09-30", "2000-12-31", "2002-12-31", "2003-03-31"),
            rule = c("even", "irr"), sorted = FALSE)
panels <- c(list("all dates known" = p), setNames(parallel::mclapply(seq_len(nrow(cases)), function(i) {
  hide_early_flows(as.Date(cases$first[i]), cases$rule[i])
}, mc.cores = cores), cases[, paste(first, rule)]))
stopifnot(all(vapply(panels, function(x) abs(sum(x$CF) - sum(p$CF)) < 1e-6 && abs(sum(x$CON) - sum(p$CON)) < 1e-6, logical(1))))
options(width = 150)
print(run(panels))

cat("\nFinal NAV of active funds times 0, 1 and 2\n")
jobs <- CJ(sample = names(samples), multiple = 0:2, sorted = FALSE)
r <- rbindlist(parallel::mclapply(seq_len(nrow(jobs)), function(i) {
  cbind(jobs[i], estimate(p[Vintage %in% samples[[jobs$sample[i]]]], jobs$multiple[i]))
}, mc.cores = cores))
print(dcast(r, sample + V + funds ~ multiple, value.var = "beta"))
