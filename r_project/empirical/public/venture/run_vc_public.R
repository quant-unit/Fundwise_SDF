# Run only after prep_vc_public.R passes Gate 1. Outputs are aggregate tables.
suppressPackageStartupMessages({
  library(data.table)
  source("helper/public_cf_engine.R")
})
root <- "empirical/data_in/public_datasets/vc_public"
out <- "results/figures_public_vc"
cutoff <- as.Date("2017-09-30")
if (sum(fread(file.path(out, "gate1_counts.csv"))$meets_threshold) < 7L) {
  stop("Gate 1 failed. No beta estimates were run.")
}
ff5 <- load_benchmark_factors("empirical/data_prepared_2026/ff5_factors.csv")
cases <- c("Zero", "Pro_rata", "Borrowed", "High")
samples <- list(A = 1997:2005, B = 1998:2005, C = 1997:2008, D = 1984:2005)
terminal <- fread(file.path(root, "terminal_values.csv"))

public_panel <- function(timing, values) {
  f <- fread(file.path(root, paste0("flows_", timing, ".csv")))
  x <- merge(f, terminal[, .(source, key, end = as.Date(end), amount = get(values))], by = c("source", "key"))
  x[, Date := as.Date(Date)]
  # Report observations are normally quarter-ends. Keep the report's month
  # when the actual statement date falls between month-end factor observations.
  x[, Date := as.Date(format(Date, "%Y-%m-01"))]
  x[, Date := as.Date(format(Date + 32, "%Y-%m-01")) - 1]
  f <- x[, .(CON = sum(CON), DIS = sum(DIS)), by = .(source, key, vintage, size, Date)]
  ending <- unique(x[, .(source, key, vintage, size, Date = end, CON = 0, DIS = amount)])
  f <- rbindlist(list(f, ending))[, .(CON = sum(CON), DIS = sum(DIS)),
                                  by = .(source, key, vintage, size, Date)]
  f[ending, on = .(source, key, Date), NAV := i.DIS]
  f[is.na(NAV), NAV := 0]
  f[, .(Fund.ID = paste(source, key, sep = "_"), Date, CON = CON / size, DIS = DIS / size,
        CF = (CON + DIS) / size, NAV = NAV / size, Vintage = vintage, type = "VC", Size = size / 1e6)]
}

estimate <- function(panel, sample, timing, terminal_case, source) {
  panel <- panel[Vintage %in% samples[[sample]]]
  count <- unique(panel[, .(Vintage, Fund.ID)])[, .N, by = Vintage][N >= 2L]
  panel <- panel[Vintage %in% count$Vintage]
  if (nrow(count) < 2L) return(NULL)
  validate_cf_panel(panel, ff5)
  quad <- build_cf_panel_quad(panel)
  one <- function(beta) {
    run_cf_benchmark(quad$ew, quad$vyp_ew, ff5, "VC", label = sample, dataset_id = source,
                     weighting = "EW", beta_null = beta, alpha_anchor = 0, H_override_yr = 12.5,
                     do_curve = FALSE, do_fixed_beta = FALSE)$summary
  }
  a <- one(0)
  ans <- data.table(source, sample, timing, terminal_case, V = a$V, funds = a$n_units,
                    L2 = a$b1d_l2, U0 = a$b1d_u0, normalized_U = a$b1d_unorm,
                    SE = a$b1d_unorm_se, p_beta0 = a$b1d_p_score_bnull, p_beta1 = a$b1d_p_score_b1)
  print(ans)
  ans
}

jobs <- rbindlist(list(CJ(timing = "even", case = cases, sample = names(samples), sorted = FALSE),
                       CJ(timing = "late", case = cases, sample = "A", sorted = FALSE)))
results <- parallel::mclapply(seq_len(nrow(jobs)), function(i) {
  j <- jobs[i]
  estimate(public_panel(j$timing, j$case), j$sample, j$timing, j$case, "Public")
}, mc.cores = if (.Platform$OS.type == "unix") 4L else 1L)
stopifnot(all(vapply(results, is.data.frame, logical(1))))
public <- rbindlist(results)
fwrite(public, file.path(out, "beta_estimates.csv"))
delta <- public[sample == "A" & timing == "even", abs(normalized_U[terminal_case == "Zero"] -
                                                    normalized_U[terminal_case == "High"])]
fwrite(data.table(normalized_U_gap = delta, threshold = .2, pass = delta <= .2), file.path(out, "gate2.csv"))

licensed <- "empirical/data_prepared_2026_c/preqin_cashflows_EW_NAV.csv"
if (file.exists(licensed)) {
  p <- fread(licensed)[type == "VC" & Vintage %in% 1984:2008]
  p[, Date := as.Date(Date)]
  p[, original_end := max(Date), by = Fund.ID]
  # For funds already finished, CF includes any original terminal NAV. For
  # active funds, book exactly the cutoff NAV and require an observed stock.
  keep <- unique(p[original_end < cutoff | (Date == cutoff & is.finite(NAV)), Fund.ID])
  p <- p[Fund.ID %in% keep & Date <= cutoff]
  cols <- c("Fund.ID", "Date", "CF", "NAV", "CON", "DIS", "Vintage", "type", "Size")
  # Scale the cutoff NAV of active funds, as the Zero and High cases do for SERS.
  preqin <- function(multiple) {
    x <- copy(p)[Date == cutoff & original_end > cutoff, CF := CF + multiple * NAV]
    x[, DIS := CF - CON][, ..cols]
  }
  # Plausible SERS values: mean NAV / paid-in of active Preqin funds of the same
  # vintage. This public estimate is therefore not independent of Preqin.
  ratios <- merge(p[, .(paid_in = -sum(CON)), by = .(Fund.ID, Vintage)],
                  p[Date == cutoff & original_end > cutoff, .(Fund.ID, NAV)], by = "Fund.ID")
  ratios <- ratios[, .(active = .N, ratio = mean(NAV / paid_in)), keyby = Vintage]
  fwrite(ratios, file.path(root, "preqin_nav_ratios.csv"))
  terminal[, Plausible := as.numeric(Zero)]
  terminal[ratios, on = .(vintage = Vintage), Plausible := fifelse(is.na(active_paid_in), Zero, i.ratio * active_paid_in)]
  jobs <- list()
  add <- function(...) jobs[[length(jobs) + 1L]] <<- list(...)
  for (s in c("A", "B", "C", "D")) {
    used <- unique(public_panel("even", "Zero")[Vintage %in% samples[[s]], .(Vintage, Fund.ID)])[, .N, by = Vintage][N >= 2L, Vintage]
    add(preqin(1)[Vintage %in% used], s, "observed", "Reported", "Preqin")
  }
  for (s in c("A", "C")) {
    add(public_panel("even", "Plausible"), s, "even", "Plausible", "Public")
    add(preqin(0), s, "observed", "Zero", "Preqin")
    add(preqin(2), s, "observed", "High", "Preqin")
  }
  results <- parallel::mclapply(jobs, function(j) do.call(estimate, j),
                                mc.cores = if (.Platform$OS.type == "unix") 4L else 1L)
  stopifnot(all(vapply(results, is.data.frame, logical(1))))
  # Keep the optional licensed source's aggregate comparison with local inputs.
  fwrite(rbindlist(results), file.path(root, "preqin_aggregate.csv"))
}
