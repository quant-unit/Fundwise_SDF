###############################################################################
# empirical/public/wsib/run_wsib_benchmark.R
# ==============================
# Open private equity benchmark: WSIB fund cash flows (prep_wsib.R), priced with
# the estimators of the paper and compared with Preqin buyout funds on the same
# vintages, factors and data end.
#
# Run from r_project/ (fetch_wsib.py and parse_wsib.py first):
#   1. Rscript empirical/public/wsib/prep_wsib.R
#   2. Rscript empirical/public/wsib/match_wsib_preqin.R    (licensed Preqin export)
#   3. Rscript empirical/public/wsib/run_wsib_benchmark.R
# table_wsib_main.tex needs public data only. The Preqin comparison
# (table_wsib_preqin.tex) is skipped without the licensed files.
###############################################################################

if (sys.nframe() == 0L) rm(list = ls())
suppressPackageStartupMessages({
  library(data.table)
  source("helper/public_cf_engine.R")
  source("helper/public_cf_exhibits.R")
})

PREP_DIR <- "empirical/data_in/public_datasets/wsib_pe/prepared"
PREQIN   <- "empirical/data_prepared_2026_c/preqin_cashflows_%s%s_NAV.csv"
OUT_DIR  <- "results/figures_public_wsib"
dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)

VINTAGES <- 1995:2015
H_PAPER  <- 12.5                      # fixed horizon of the paper
END_PREQIN <- as.Date("2021-12-31")   # last cash-flow date, Preqin North America buyout (all regions: 2022-03-31)
DRAWS <- 5000L

ff5 <- load_benchmark_factors("empirical/data_prepared_2026/ff5_factors.csv")
q5  <- load_benchmark_factors("empirical/data_prepared_2026/q_factors.csv")

wsib <- function(tag) fread(file.path(PREP_DIR, sprintf("wsib_EW_%s.csv", tag)), data.table = FALSE)

# End the panel at `end` and book the NAV of that date; needs the NC0 file (no terminal NAV in DIS)
cut_panel <- function(end) {
  d <- as.data.table(wsib("NC0"))[as.Date(Date) <= end]
  d[, last := Date == max(Date), by = Fund.ID]
  d[last == TRUE, DIS := DIS + NAV]
  as.data.frame(d[, CF := CON + DIS][, last := NULL])
}

# Public instrument with a fixed payout profile; its decay rate is varied in wsib_pathiv.csv
path_iv <- function(decay) function(fp_v, alpha_anchor, beta_null, T_eff_yr) {
  build_default_path_iv(fp_v, ref_alpha = alpha_anchor, ref_beta = beta_null, decay_rate = decay, max_lags = 12L)
}

# One cell: all estimates at alpha = 0, plus the joint fit. Vintages need at least two funds.
run_cell <- function(ew, type, spec, weighting = "EW", factors = ff5, vintages = VINTAGES, H = H_PAPER, decay = 0.25) {
  ew <- ew[ew$type == type & ew$Vintage %in% vintages, ]
  n <- tapply(ew$Fund.ID, ew$Vintage, function(x) length(unique(x)))
  ew <- ew[ew$Vintage %in% names(n)[n >= 2], ]
  n <- n[n >= 2]
  q <- build_cf_panel_quad(ew)
  one <- function(b) {
    run_cf_benchmark(if (weighting == "EW") q$ew else q$fw, if (weighting == "EW") q$vyp_ew else q$vyp_fw, factors, type,
                     label = spec, dataset_id = "WSIB", weighting = weighting, beta_null = b, alpha_anchor = 0,
                     do_curve = FALSE, do_fixed_beta = (b == 1), H_override_yr = H, path_iv_fn = path_iv(decay))$summary
  }
  r <- one(1)
  r$p_score_b0 <- one(0)$b1d_p_score_bnull
  r <- cbind(r, n_min = min(n), n_med = median(n), n_max = max(n))
  cat(sprintf("%-34s %s %s V=%d n=%d  L2 %.2f  U0 %.2f  Un %.2f (%.2f)  p(b=0) %.3f  p(b=1) %.3f\n", spec, type, weighting,
              r$V, r$n_units, r$b1d_l2, r$b1d_u0, r$b1d_unorm, r$b1d_unorm_se, r$p_score_b0, r$b1d_p_score_b1))
  r
}

# ------------------------------------------------------------------------------
# A. Main estimates, B. robustness of equal-weighted buyout
# ------------------------------------------------------------------------------
base <- wsib("NAV100")
main <- rbind(run_cell(base, "BO", "Buyout"), run_cell(base, "BO", "Buyout", "FW"),
              run_cell(base, "PE", "Buyout, growth, venture"), run_cell(base, "PE", "Buyout, growth, venture", "FW"))
rob <- rbind(
  run_cell(wsib("NC50"), "BO", "Final NAV at 50\\%"),
  run_cell(wsib("NC0"), "BO", "Final NAV at zero"),
  run_cell(wsib("LATE"), "BO", "Flows in report gaps booked late"),
  run_cell(base, "BO", "Vintages 1995--2002", vintages = 1995:2002),
  run_cell(base, "BO", "Vintages 2003--2015", vintages = 2003:2015),
  run_cell(base, "BO", "Vintages 1995--2010", vintages = 1995:2010),
  run_cell(base, "BO", "Vintages 1995--2019", vintages = 1995:2019),
  run_cell(base, "BO", "Horizon 8 years", H = 8),
  run_cell(cut_panel(as.Date("2024-12-31")), "BO", "$q^5$ market factor, data to 2024", factors = q5),
  run_cell(base, "US", "U.S. managers only"))
loo <- rbindlist(lapply(VINTAGES, function(v) {   # leave out one vintage at a time
  r <- run_cell(base, "BO", sprintf("without %d", v), vintages = setdiff(VINTAGES, v))
  data.frame(left_out = v, funds = r$n_units, l2 = r$b1d_l2, u0 = r$b1d_u0, unorm = r$b1d_unorm, se = r$b1d_unorm_se)
}))
piv <- rbindlist(lapply(c(0, 0.1, 0.25, 0.5), function(d) {
  r <- run_cell(base, "BO", sprintf("Path-IV decay %g", d), decay = d)
  data.frame(decay = d, beta = r$b1d_pathiv, se = r$b1d_pathiv_se)
}))

# ------------------------------------------------------------------------------
# C. Preqin on the same vintages, factors and data end
# ------------------------------------------------------------------------------
# Estimates from random Preqin samples with WSIB's number of funds in each vintage
matched_draws <- function(ew, n_by_vintage) {
  q <- build_cf_panel_quad(ew[ew$Vintage %in% names(n_by_vintage), ])
  fp <- prepare_benchmark_fast(q$ew, q$vyp_ew, ff5, "BO")$fp_u
  grid <- seq(-0.5, 3, by = 0.02); g <- length(grid)
  E <- vapply(grid, function(b) fast.unit.errors(c(MKT = b, Alpha = 0), fp, 0L), numeric(fp$n.units))
  A <- vapply(grid, function(b) fast.horizon.scale(c(MKT = b, Alpha = 0), fp, as.integer(12 * H_PAPER)), numeric(fp$n.units))
  units <- split(seq_len(fp$n.units), fp$vintage)
  n <- as.integer(n_by_vintage[names(units)])
  A2 <- t(A[vapply(units, `[`, 0L, 1L), ]^2)          # grid x vintage
  argmin <- function(y) {                             # grid minimum, refined by a parabola
    i <- which.min(y); if (i == 1L || i == g) return(grid[i])
    grid[i] + 0.01 * (y[i - 1L] - y[i + 1L]) / (y[i - 1L] - 2 * y[i] + y[i + 1L])
  }
  set.seed(1)
  t(replicate(DRAWS, {
    l2 <- u0 <- matrix(0, g, length(units))
    for (v in seq_along(units)) {
      e <- E[sample(units[[v]], n[v]), , drop = FALSE]; m2 <- colSums(e)^2
      l2[, v] <- m2 / n[v]^2
      u0[, v] <- (m2 - colSums(e^2)) / (n[v] * (n[v] - 1))
    }
    i0 <- which.min(rowSums(u0))
    c(l2 = argmin(rowSums(l2)), u0 = argmin(rowSums(u0)), un = argmin(rowSums(u0 * A2 / rep(A2[i0, ], each = g))))
  }))
}

# Same funds in both sources: per unit of commitment, WSIB vintages, funds with a complete Preqin history
irr <- function(cf, d) {   # root nearest to zero: small late calls can add a second root far below zero
  age <- as.numeric(d - min(d)) / 365.25
  npv <- function(r) sum(cf * (1 + r)^(-age))
  grid <- seq(-0.7, 3, by = 0.01); y <- vapply(grid, npv, 0)
  i <- which(y[-1] < 0 & y[-length(y)] >= 0)
  if (!length(i)) return(NA_real_)
  i <- i[which.min(abs(grid[i]))]
  100 * uniroot(npv, grid[i + 0:1], tol = 1e-9)$root
}
compare_records <- function(p, w) {   # w: flows without terminal NAV
  f <- rbindlist(lapply(unique(p$Fund.ID), function(i) {
    a <- p[Fund.ID == i]; b <- w[Fund.ID == i & Date <= max(a$Date)]; n <- nrow(b)
    cf <- b$CF; cf[n] <- cf[n] + b$NAV[n]
    data.table(currency = a$currency[1], irr_w = irr(cf, b$Date), irr_p = irr(a$CF, a$Date),
               multiple_w = (sum(b$DIS) + b$NAV[n]) / -sum(b$CON), multiple_p = sum(a$DIS) / -sum(a$CON))
  }))
  # net flows by quarter, without Preqin's final NAV date and the gaps in the WSIB reports
  q <- merge(w[, .(Fund.ID, Date, w = CF)], p[, .(Fund.ID, Date, p = CF, currency)], by = c("Fund.ID", "Date"))
  q <- merge(q, p[, .(end = max(Date)), by = Fund.ID], by = "Fund.ID")[Date < end & !(Date > "2016-06-30" & Date <= "2019-06-30")]
  merge(f[, .(funds = .N, irr_cor = cor(irr_w, irr_p), irr_gap_median = median(abs(irr_w - irr_p)), irr_gap_mean = mean(irr_w - irr_p),
              multiple_cor = cor(multiple_w, multiple_p), multiple_gap_median = median(abs(multiple_w - multiple_p))), by = currency],
        q[, .(quarters = .N, flow_cor = cor(w, p), share_equal = mean(abs(w - p) < 1e-4),
              share_equal_active = mean((abs(w - p) < 1e-4)[abs(w) > 1e-3])), by = currency], by = "currency")[
        funds >= 5L]   # one fund per currency would show a licensed Preqin record
}

cmp <- draws <- NULL
MAP <- file.path(PREP_DIR, "wsib_preqin_map.csv")
if (file.exists(sprintf(PREQIN, "EW", "")) && file.exists(MAP)) {
  cols <- c("Fund.ID", "Date", "CF", "NAV", "CON", "DIS", "Vintage", "type", "Size")
  preqin <- function(region) {
    d <- fread(sprintf(PREQIN, "EW", region), data.table = FALSE)
    d <- d[d$type == "BO", cols]
    d$Fund.ID <- as.character(d$Fund.ID)
    d
  }
  cut21 <- cut_panel(END_PREQIN)

  map <- fread(MAP)
  same_p <- merge(fread(sprintf(PREQIN, "EW", ""))[type %in% c("PE", "VC")],   # Preqin files one of the funds under venture
                   map[, .(Fund.ID = preqin_id, id, currency, v = Vintage)], by = "Fund.ID")
  same_p[, `:=`(Fund.ID = paste0("BO_", id), Vintage = v, type = "BO", Size = 1, Date = as.Date(Date), CON = -abs(CON))]
  same_p[, DIS := CF - CON]           # includes Preqin's final NAV
  setorder(same_p, Fund.ID, Date)
  stopifnot(!anyDuplicated(same_p[, .(Fund.ID, Date)]))
  w0 <- as.data.table(wsib("NC0"))[type == "BO" & Fund.ID %in% same_p$Fund.ID]
  w0[, Date := as.Date(Date)]
  records <- compare_records(same_p, w0)
  fwrite(records, file.path(OUT_DIR, "wsib_preqin_records.csv"))
  print(records)

  draw_stats <- function(d, est, sample) {
    data.frame(sample = sample, estimator = names(est), wsib = est, mean = colMeans(d), sd = apply(d, 2, sd),
               q05 = apply(d, 2, quantile, 0.05), q95 = apply(d, 2, quantile, 0.95),
               share_below = vapply(names(est), function(j) mean(d[, j] < est[[j]]), 0))
  }
  compare <- function(type, region, labels) {
    w <- run_cell(cut21, type, labels[1])
    u <- unique(cut21[cut21$type == type & cut21$Vintage %in% VINTAGES, c("Fund.ID", "Vintage")])
    n_v <- table(u$Vintage); n_v <- n_v[n_v >= 2]
    p_ew <- preqin(region)
    draws <<- rbind(draws, draw_stats(matched_draws(p_ew, n_v), c(l2 = w$b1d_l2, u0 = w$b1d_u0, un = w$b1d_unorm), labels[2]))
    rbind(w, run_cell(p_ew, "BO", labels[2], vintages = as.integer(names(n_v))))
  }
  same <- rbind(run_cell(cut21[cut21$Fund.ID %in% same_p$Fund.ID, ], "BO", "WSIB records"),
                run_cell(as.data.frame(same_p)[cols], "BO", "Preqin records"))
  cmp <- rbind(same, compare("BO", "", c("WSIB", "Preqin")),
               compare("US", "_North America", c("WSIB, U.S.\\ managers", "Preqin, North America")))
  fwrite(cmp, file.path(OUT_DIR, "wsib_vs_preqin.csv"))
  fwrite(draws, file.path(OUT_DIR, "wsib_vs_preqin_draws.csv"))
  print(draws, row.names = FALSE, digits = 3)
}
fwrite(main, file.path(OUT_DIR, "wsib_main.csv"))
fwrite(rob, file.path(OUT_DIR, "wsib_robustness.csv"))
fwrite(piv, file.path(OUT_DIR, "wsib_pathiv.csv"))
fwrite(loo, file.path(OUT_DIR, "wsib_leave_one_out.csv"))
print(piv)

# ------------------------------------------------------------------------------
# Tables
# ------------------------------------------------------------------------------
tex_rows <- function(d, label = d$label, full = TRUE) vapply(seq_len(nrow(d)), function(i) {
  r <- d[i, ]
  paste0(paste(c(label[i], r$V, sprintf("%d (%s)", r$n_units, fmt_num(r$n_med, 0)), fmt_num(r$b1d_l2), fmt_num(r$b1d_u0),
                 sprintf("%s (%s)", fmt_num(r$b1d_unorm), fmt_num(r$b1d_unorm_se)), fmt_p(r$p_score_b0), fmt_p(r$b1d_p_score_b1),
                 if (full) c(sub("^-(.*)$", "$-\\1$", fmt_num(r$b1d_pathiv)), sprintf("($%s$, $%s$)", fmt_num(r$j2d_un_alpha_yr, 1), sub("^-(0\\.00)$", "\\1", fmt_num(r$j2d_un_beta))),
                             sprintf("%s (%s)", fmt_num(r$U0_sqrt_1d, 2), fmt_p(r$U0_p_hac_1s_1d)))), collapse = " & "), " \\\\")
}, "")
write_table <- function(file, caption, label, body, notes, full) {
  k <- if (full) 11L else 8L
  body <- sub("^PANEL (.*)$", sprintf("\\\\multicolumn{%d}{@{}l}{\\\\textit{\\1}} \\\\\\\\", k), body)
  writeLines(c(
    sprintf("%% Auto-generated by r_project/empirical/public/wsib/run_wsib_benchmark.R at commit %s", git_short_rev()), "",
    "\\begin{table}[!t]", "\\centering", "\\footnotesize", sprintf("\\caption{%s}", caption), sprintf("\\label{%s}", label),
    if (full) "\\resizebox{\\linewidth}{!}{%",
    sprintf("\\begin{tabular}{@{}l cc cc c cc%s@{}}", if (full) " c c c" else ""), "\\toprule",
    paste0(" & & Funds & L2 & $U_{v,0}$ & $\\breve U_{v,H}$ & \\multicolumn{2}{c}{Score $p$}",
           if (full) " & Path-IV & Joint $\\breve U_{v,H}$ & Direct test", " \\\\"),
    "\\cmidrule(lr){7-8}",
    paste0(" & $V$ & (median) & $\\hat\\beta$ & $\\hat\\beta$ & $\\hat\\beta$ (SE) & $\\beta=0$ & $\\beta=1$",
           if (full) " & $\\hat\\beta$ & ($\\hat\\alpha$ \\%/yr, $\\hat\\beta$) & $\\sqrt{\\widehat U_0}$ ($p$)", " \\\\"),
    "\\midrule", body, "\\bottomrule", if (full) "\\end{tabular}%" else "\\end{tabular}", if (full) "}", "\\par\\vspace{2pt}",
    paste0("\\parbox{\\linewidth}{\\footnotesize\\textit{Notes:} ", notes, "}"), "\\end{table}"), file.path(OUT_DIR, file))
  cat("Wrote", file.path(OUT_DIR, file), "\n")
}

write_table("table_wsib_main.tex", "Private equity funds of a public pension investor: market loadings", "tab:wsib_main", c(
  "PANEL Panel A: Vintages 1995--2015, data to June 2026", tex_rows(main, paste0(main$label, ", ", main$weighting)), "\\addlinespace",
  "PANEL Panel B: Robustness (buyout, EW)", tex_rows(rob)), paste0(
  "Quarterly cash flows of the private equity funds of the Washington State Investment Board (WSIB), rebuilt from its quarterly reports. ",
  "Funds (median): number of funds and median number per vintage; $V$: vintages. EW: equal-weighted; FW: weighted by WSIB's commitment. ",
  "All estimates but the joint fit set $\\alpha=0$. Unless stated otherwise, the final net asset value (NAV) counts as a distribution, the market factor is Fama--French, and $H=12.5$ years. ",
  "Standard errors (first-step corrected), score tests, and the one-sided direct test of Theorem~\\ref{thm:u_pair}(b) use fixed-$b$ inference. ",
  "Path-IV uses public returns and a fixed payout profile that declines by a factor $e^{-0.25}$ a year. ",
  "U.S.\\ managers: without the three vintages that hold fewer than two such funds."), full = TRUE)

if (!is.null(cmp)) {
  draw_row <- function(s) {
    d <- draws[draws$sample == s, ]
    f <- function(e) sprintf("[%s, %s]", fmt_num(d$q05[d$estimator == e]), fmt_num(d$q95[d$estimator == e]))
    sprintf("\\quad 5--95\\%% of matched draws & & & %s & %s & %s & & \\\\", f("l2"), f("u0"), f("un"))
  }
  rows <- tex_rows(cmp, full = FALSE)
  write_table("table_wsib_preqin.tex", "Buyout funds in public reports and in Preqin", "tab:wsib_preqin", c(
    "PANEL Panel A: Same funds, two sources", rows[1:2], "\\addlinespace",
    "PANEL Panel B: All regions", rows[3:4], draw_row(cmp$label[4]), "\\addlinespace",
    "PANEL Panel C: United States and North America", rows[5:6], draw_row(cmp$label[6])), paste0(
    "Vintages 1995--2015, equal-weighted, $\\alpha=0$, Fama--French market factor, $H=12.5$ years; columns as in Table~\\ref{tab:wsib_main}. ",
    "WSIB data end in December 2021, close to the end of the Preqin export. ",
    "Panel~A: the 129 WSIB buyout funds with a complete history in Preqin, under WSIB's vintages. ",
    "Matched draws: estimates from 5{,}000 random samples of Preqin funds with WSIB's number of funds in each vintage. ",
    "Panel~C leaves out 2001, 2009, and 2010, when WSIB started fewer than two funds with U.S.\\ managers."), full = FALSE)
}
