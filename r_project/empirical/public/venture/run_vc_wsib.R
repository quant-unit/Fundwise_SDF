# Estimates for the repeated venture test (plan and results: wsib_venture_test.md). Run after prep_vc_wsib.R.
# From r_project/: LANG=en_US.UTF-8 Rscript empirical/public/venture/run_vc_wsib.R
suppressPackageStartupMessages({
  library(data.table)
  source("helper/public_cf_engine.R")
})
root <- "empirical/data_in/public_datasets/vc_public"
out <- "results/figures_public_vc"
tables <- "../fund_library/data/tables"
cutoff <- as.Date("2017-09-30")
cores <- if (.Platform$OS.type == "unix") 8L else 1L
ff5 <- load_benchmark_factors("empirical/data_prepared_2026/ff5_factors.csv")
samples <- list(A = 1997:2005, C = 1997:2008, W = 1981:2001, L = 1985:2005, E = 1981:2005)
cases <- c("Zero", "Reference", "High", "All_zero", "All_double")

series <- fread(file.path(root, "wsib_test_series.csv"))[, as_of := as.Date(as_of)]
flows <- fread(file.path(root, "wsib_test_flows.csv"))[, Date := as.Date(Date)]
pilot <- fread(file.path(root, "flows_even.csv"))[vintage %between% c(1997, 2008)][, Date := as.Date(Date)]
pilot_end <- fread(file.path(root, "terminal_values.csv"))[vintage %between% c(1997, 2008)][, end := as.Date(end)]
pro_rata <- pilot_end[active_paid_in > 0, (Pro_rata / active_paid_in)[1]]
pos <- fread(file.path(tables, "positions.csv"), na.strings = "")
dollar <- fread(file.path(tables, "observations.csv"), na.strings = "", select = c("obs_id", "source_id", "position_key", "as_of", "paid_in", "nav"))
dollar[pos, on = .(source_id, position_key), `:=`(fund_id = i.fund_id, strategy = i.strategy, start_year = i.start_year)]
dollar[, as_of := as.Date(as_of)]

# ---- funds held by several investors count once --------------------------
fund_of <- function(source, key) {
  code <- c(sers = "pa_sers", mn = "mn_sbi", wsib = "wsib")[source]
  pos$fund_id[match(paste(code, key), paste(pos$source_id, pos$position_key))]
}
pilot_end[, fund_id := fund_of(source, key)]
wsib_funds <- unique(series[source == "wsib", .(id, strict)])[, fund_id := fund_of(rep("wsib", .N), id)]
pilot_end <- pilot_end[!fund_id %in% wsib_funds$fund_id]
pilot <- pilot[pilot_end[, .(source, key)], on = .(source, key), nomatch = NULL]

# ---- final values --------------------------------------------------------
near <- dollar[abs(as.integer(as_of - cutoff)) <= 100 & paid_in > 0 & !is.na(nav) & strategy == "venture" & source_id != "pa_sers"]
near[, gap := abs(as.integer(as_of - cutoff))]
setorder(near, fund_id, gap)
stake <- near[, .(ratio = nav[1] / paid_in[1], vintage = start_year[1]), by = fund_id]
reference <- function(v) vapply(v, function(y) stake[abs(vintage - y) <= 1, mean(ratio)], numeric(1))
unknown <- pilot_end[source == "sers" & !is.na(active_paid_in), .(source, key, vintage, fund_id, active_paid_in)]
unknown[stake, on = "fund_id", other_investor := i.ratio]
unknown[, reference := reference(vintage)]
old_sers <- series[source == "sers" & as_of == cutoff, .(source, key = id, vintage, active_paid_in = paid_in)]
if (nrow(old_sers)) unknown <- rbind(unknown, old_sers[, reference := reference(vintage)], fill = TRUE)
cat("Active SERS funds in September 2017:", nrow(unknown), "of them with another investor's value:", sum(!is.na(unknown$other_investor)), "\n")
print(merge(stake[vintage %between% c(1990, 2008), .(stakes = .N), keyby = .(vintage = as.integer(vintage))],
            data.table(vintage = 1990:2008, reference = round(reference(1990:2008), 3), twice_pro_rata = round(2 * pro_rata, 3)), by = "vintage", all.y = TRUE))

end_value <- function(case, data_end) {
  known <- series[source != "sers" & as_of <= if (data_end > cutoff) data_end else cutoff, .SD[.N], by = .(source, id)]
  known <- known[, .(source, key = id, end = as_of, value = nav, unknown = FALSE)]
  known <- rbind(known, pilot_end[source == "mn", .(source, key, end, value = Zero, unknown = FALSE)],
                 unknown[!is.na(other_investor), .(source, key, end = cutoff, value = other_investor * active_paid_in, unknown = FALSE)])
  open <- unknown[is.na(other_investor)]
  open[, value := switch(case, Zero = 0, All_zero = 0, Reference = reference * active_paid_in, High = 2 * pro_rata * active_paid_in,
                         All_double = 2 * reference * active_paid_in)]
  known[, value := value * switch(case, All_zero = 0, All_double = 2, 1)]
  rbind(known, open[, .(source, key, end = cutoff, value, unknown = TRUE)])
}

public_panel <- function(timing, case, only_wsib = FALSE, wide = FALSE, no_evergreen = FALSE, data_end = cutoff) {
  x <- flows[rule == timing & Date <= data_end]
  if (!wide) x <- x[strict == TRUE]
  if (no_evergreen) x <- x[evergreen == FALSE]
  x <- x[, .(source, key = id, vintage, size, Date, CON, DIS)]
  if (only_wsib) x <- x[source == "wsib"] else x <- rbind(x, pilot[, .(source, key, vintage, size, Date, CON, DIS)])
  x[, Date := quarter_month(Date)]
  ends <- merge(end_value(case, data_end), unique(x[, .(source, key, vintage, size)]), by = c("source", "key"))
  x <- rbind(x, ends[, .(source, key, vintage, size, Date = quarter_month(end), CON = 0, DIS = value)])
  x <- x[, .(CON = sum(CON), DIS = sum(DIS)), by = .(source, key, vintage, size, Date)]
  setorder(x, source, key, Date)
  x[ends[, .(source, key, Date = quarter_month(end), value)], on = .(source, key, Date), NAV := i.value]
  x[is.na(NAV), NAV := 0]
  x[, started := cumsum(CON != 0 | DIS != 0) > 0, by = .(source, key)]
  x[started == TRUE, .(Fund.ID = paste(source, key, sep = "_"), Date, CF = (CON + DIS) / size, NAV = NAV / size, CON = CON / size, DIS = DIS / size,
                       Vintage = vintage, type = "VC", Size = size / 1e6)]
}
quarter_month <- function(d) as.Date(format(as.Date(format(d, "%Y-%m-01")) + 32, "%Y-%m-01")) - 1

estimate <- function(panel, vintages, ..., info = list(...)) {
  panel <- panel[Vintage %in% vintages]
  count <- unique(panel[, .(Vintage, Fund.ID)])[, .N, by = Vintage][N >= 2L]
  panel <- panel[Vintage %in% count$Vintage]
  validate_cf_panel(as.data.frame(panel), ff5)
  quad <- build_cf_panel_quad(as.data.frame(panel))
  a <- run_cf_benchmark(quad$ew, quad$vyp_ew, ff5, "VC", label = "VC", dataset_id = "VC", weighting = "EW", beta_null = 0,
                        alpha_anchor = 0, H_override_yr = 12.5, do_curve = FALSE, do_fixed_beta = FALSE)$summary
  cbind(as.data.table(info), data.table(V = a$V, funds = a$n_units, L2 = a$b1d_l2, U0 = a$b1d_u0, normalized_U = a$b1d_unorm,
                                        SE = a$b1d_unorm_se, p_beta0 = a$b1d_p_score_bnull, p_beta1 = a$b1d_p_score_b1))
}
run <- function(jobs) {
  r <- parallel::mclapply(jobs, function(j) do.call(estimate, j), mc.cores = cores)
  bad <- !vapply(r, is.data.frame, logical(1))
  if (any(bad)) stop("failed: ", paste(which(bad), collapse = ", "), "\n", r[[which(bad)[1]]])
  rbindlist(r)
}
used_vintages <- function(panel, vintages) unique(panel[Vintage %in% vintages, .(Vintage, Fund.ID)])[, .N, by = Vintage][N >= 2L, Vintage]

# Each fund's flows must add up to its last reported totals plus the final value
check_totals <- function(timing) {
  p <- public_panel(timing, "All_zero", wide = TRUE)[, .(net = sum(CF) * Size[1] * 1e6), by = Fund.ID]
  last <- series[as_of <= cutoff, .SD[.N], by = .(source, id)][, .(Fund.ID = paste(source, id, sep = "_"), reported = distributed - paid_in)]
  last <- merge(p, last, by = "Fund.ID")
  stopifnot(nrow(last) > 50, max(abs(last$net - last$reported)) < 1)
}
check_totals("irr"); check_totals("even")

# ---- gate 1 --------------------------------------------------------------
full <- public_panel("irr", "Reference")
counts <- unique(full[Vintage %in% samples$E, .(Vintage, source = sub("_.*", "", Fund.ID), Fund.ID)])
counts <- dcast(counts, Vintage ~ source, value.var = "Fund.ID", fun.aggregate = length)[, funds := mn + sers + wsib][]
gate1 <- counts[Vintage %in% 1997:2005, sum(funds >= 5)]
fwrite(counts, file.path(out, "wsib_test_counts.csv"))
print(counts)

# ---- main estimates ------------------------------------------------------
jobs <- list()
for (s in names(samples)) for (case in cases) for (rule in c("irr", "even")) {
  if (s == "W" && case %in% c("Reference", "High")) next          # no unknown values in the WSIB sample
  jobs[[length(jobs) + 1L]] <- list(public_panel(rule, case, only_wsib = s == "W"), samples[[s]], source = "Public", sample = s, timing = rule, values = case)
}
main <- run(jobs)
options(width = 170)
print(main[, .(sample, timing, values, V, funds, L2 = round(L2, 2), U0 = round(U0, 2), normalized_U = round(normalized_U, 2), SE = round(SE, 2),
               p0 = round(p_beta0, 3), p1 = round(p_beta1, 3))])
fwrite(main, file.path(out, "wsib_test_estimates.csv"))

# ---- robustness ----------------------------------------------------------
jobs <- list()
add <- function(panel, vintages, sample, check) jobs[[length(jobs) + 1L]] <<- list(panel, vintages, source = "Public", sample = sample, check = check)
for (s in c("A", "L", "E", "W")) {
  only <- s == "W"
  add(public_panel("irr", "Reference", only), samples[[s]], s, "main")
  add(public_panel("irr", "Reference", only, wide = TRUE), samples[[s]], s, "with growth and multi-stage funds")
  if (s != "A") add(public_panel("irr", "Reference", only, no_evergreen = TRUE), samples[[s]], s, "without Evergreen partnerships")
  add(public_panel("irr", "Reference", only, data_end = as.Date("2026-06-30")), samples[[s]], s, "WSIB data to June 2026")
}
full <- public_panel("irr", "Reference")
for (rule in c("even", "irr3", "irr8")) for (s in c("L", "E", "W")) add(public_panel(rule, "Reference", s == "W"), samples[[s]], s, paste("timing rule", rule))
for (v in used_vintages(full, samples$L)) add(full, setdiff(samples$L, v), "L", paste("without vintage", v))
robust <- run(jobs)
cat("\nRobustness\n")
print(robust[, .(sample, check, V, funds, L2 = round(L2, 2), U0 = round(U0, 2), normalized_U = round(normalized_U, 2), SE = round(SE, 2))], nrows = 200)
fwrite(robust, file.path(out, "wsib_test_robustness.csv"))

# ---- shape of the criterion ----------------------------------------------
# U over a grid of betas, as a share of its range: shows whether the minimum is unique
curve <- function(panel, vintages, ...) {
  panel <- panel[Vintage %in% used_vintages(panel, vintages)]
  fp <- prepare_benchmark_fast(as.data.frame(build_cf_panel_quad(as.data.frame(panel))$ew), as.data.frame(build_cf_panel_quad(as.data.frame(panel))$vyp_ew), ff5, "VC")$fp_u
  size <- rep(1, fp$n.units)
  b0 <- fit_benchmark_u_1d(fp, size, 0)$beta
  A <- compute.A.ref(fp, 150L, ref = c(MKT = b0, Alpha = 0))
  b <- seq(-1, 4, by = 0.5)
  value <- function(H, A) vapply(b, function(x) fast.u.norm.criterion(c(MKT = x, Alpha = 0), fp, H, sizes = size, A.ref = A, loglin = FALSE), 0)
  data.table(..., beta = b, U0 = value(0L, NULL), normalized_U = value(150L, A))
}

# ---- Preqin, the same vintages and data end ------------------------------
licensed <- "empirical/data_prepared_2026_c/preqin_cashflows_EW_NAV.csv"
if (file.exists(licensed)) {
  p <- fread(licensed)[type == "VC" & Vintage %in% 1981:2008]
  p[, Date := as.Date(Date)]
  p[, original_end := max(Date), by = Fund.ID]
  keep <- unique(p[original_end < cutoff | (Date == cutoff & is.finite(NAV)), Fund.ID])
  p <- p[Fund.ID %in% keep & Date <= cutoff]
  preqin <- function(multiple) {
    x <- copy(p)[Date == cutoff & original_end > cutoff, CF := CF + multiple * NAV]
    x[, DIS := CF - CON][, .(Fund.ID, Date, CF, NAV, CON, DIS, Vintage, type, Size)]
  }
  both <- function(s) intersect(used_vintages(public_panel("irr", "Reference", only_wsib = s == "W"), samples[[s]]), used_vintages(preqin(1), samples[[s]]))
  jobs <- list()
  for (s in names(samples)) {
    v <- both(s)
    for (m in 0:2) jobs[[length(jobs) + 1L]] <- list(preqin(m), v, source = "Preqin", sample = s, timing = "observed", values = paste0("NAV x ", m))
    for (rule in c("irr", "even")) jobs[[length(jobs) + 1L]] <- list(public_panel(rule, "Reference", only_wsib = s == "W"), v, source = "Public", sample = s, timing = rule, values = "Reference")
  }
  same <- run(jobs)
  cat("\nSame vintages in both sources (two or more funds in each)\n")
  print(same[, .(source, sample, timing, values, V, funds, L2 = round(L2, 2), U0 = round(U0, 2), normalized_U = round(normalized_U, 2), SE = round(SE, 2),
                 p0 = round(p_beta0, 3), p1 = round(p_beta1, 3))])
  fwrite(same, file.path(root, "wsib_test_preqin.csv"))
  for (s in c("L", "A", "W")) {
    a <- curve(public_panel("irr", "Reference", only_wsib = s == "W"), both(s))
    q <- curve(preqin(1), both(s))
    cat("\nCriterion, sample", s, "\n")
    print(data.table(beta = a$beta, public_U0 = signif(a$U0, 3), public_norm = signif(a$normalized_U, 3), preqin_U0 = signif(q$U0, 3), preqin_norm = signif(q$normalized_U, 3)))
  }

  # Is the gap to Preqin more than sampling noise? Random Preqin samples with the public number of funds per vintage
  set.seed(20261212)
  draws <- 400L
  x <- preqin(1)
  noise <- rbindlist(lapply(c("A", "C", "L"), function(s) {
    v <- both(s)
    need <- unique(full[Vintage %in% v, .(Vintage, Fund.ID)])[, .N, keyby = Vintage]
    have <- unique(x[Vintage %in% v, .(Vintage, Fund.ID)])
    need[have[, .N, by = Vintage], on = "Vintage", available := i.N]
    cat("\nSample", s, ": vintages where Preqin has fewer funds than the public sample:", need[available < N, paste(Vintage, collapse = " ")], "\n")
    picks <- lapply(seq_len(draws), function(i) unlist(lapply(v, function(y) {
      f <- have[Vintage == y, Fund.ID]
      f[sample.int(length(f), min(length(f), need[Vintage == y, N]))]
    })))
    r <- run(lapply(picks, function(f) list(x[Fund.ID %in% f], v, sample = s)))
    mine <- same[source == "Public" & sample == s & timing == "irr"]
    rbindlist(lapply(c("L2", "U0", "normalized_U"), function(k) data.table(sample = s, estimator = k, public = mine[[k]],
      preqin_all = same[source == "Preqin" & sample == s & values == "NAV x 1"][[k]], p05 = quantile(r[[k]], .05), median = median(r[[k]]),
      p95 = quantile(r[[k]], .95), share_below_public = mean(r[[k]] < mine[[k]]))))
  }))
  print(noise[, lapply(.SD, function(z) if (is.numeric(z)) round(z, 2) else z)])
  fwrite(noise, file.path(root, "wsib_test_draws.csv"))
}
