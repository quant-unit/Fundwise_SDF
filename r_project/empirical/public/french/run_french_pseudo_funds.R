###############################################################################
# empirical/public/french/run_french_pseudo_funds.R
# ===================================
# Validation on traded assets: 49 value-weighted industry portfolios (Ken French)
# turned into pseudo-funds that buy at year-end v, pay out every dividend, and sell
# within ten years. The estimators see only these cash flows; the monthly returns of
# the same holdings give the alpha and beta they should recover.
#
# Exit rules: TEN  sell everything after ten years
#             STG  sell one eighth of the shares at the end of years 3 to 10
#             WIN  sell at the first year-end from year 3 on at which the price is at
#                  least 1.5 times the purchase price, at the latest after ten years
# Groups:     ALL industries; LOW / MID / HIGH terciles of the trailing 60-month beta
#             (at least 36 months), so groups use only data known at purchase.
# Rubber has no firms from July 1943 to June 1944: units whose ten years cross the gap are dropped.
#
# Reading the output: value-weighted ALL is the market itself, so beta near 1, its tiny standard
# error and the direct-test p near 1 are mechanical (industry residuals sum to zero).
#
# Run from r_project/ (about 55 minutes): Rscript empirical/public/french/run_french_pseudo_funds.R
###############################################################################

if (sys.nframe() == 0L) rm(list = ls())
suppressPackageStartupMessages({
  library(data.table)
  source("helper/public_cf_engine.R")
})

IN_DIR  <- "empirical/data_in/public_datasets/french_validation"
OUT_DIR <- "results/figures_public_french"
dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)
LIFE <- 120L; V_FIRST <- 1931L; V_LAST <- 2015L; N_SUB <- c(1, 2, 5)
SAMPLES <- list("1931-2015" = 1931:2015, "1969-2015" = 1969:2015)

# n-th monthly block (header line starts with a comma) of a French CSV file
read_french <- function(path, block = 1L) {
  x <- readLines(path)
  h <- grep("^,", x)[block]
  n <- which(!grepl("^[0-9]{6},", x[-seq_len(h)]))[1] - 1L
  d <- as.matrix(fread(text = paste0(c(sub("^,", "ym,", x[h]), x[h + seq_len(n)]), collapse = "\n"), strip.white = TRUE))
  d[d <= -99] <- NA
  d
}
ff  <- read_french(file.path(IN_DIR, "F-F_Research_Data_Factors_CSV/F-F_Research_Data_Factors.csv"))
cum <- read_french(file.path(IN_DIR, "49_Industry_Portfolios_CSV/49_Industry_Portfolios.csv"))
exd <- read_french(file.path(IN_DIR, "49_Industry_Portfolios_Wout_Div_CSV/49_Industry_Portfolios_Wout_Div.csv"))
# blocks: 1 VW monthly, 2 EW monthly, 3-4 annual, 5 number of firms, 6 average firm size
nf  <- read_french(file.path(IN_DIR, "49_Industry_Portfolios_CSV/49_Industry_Portfolios.csv"), 5L)
sz  <- read_french(file.path(IN_DIR, "49_Industry_Portfolios_CSV/49_Industry_Portfolios.csv"), 6L)
stopifnot(vapply(list(cum, exd, nf, sz), function(x) nrow(x) == nrow(ff) && all(x[, "ym"] == ff[, "ym"]), NA))
ym <- ff[, "ym"]; MKT <- ff[, "Mkt-RF"] / 100; RF <- ff[, "RF"] / 100
R <- cum[, -1] / 100; P <- exd[, -1] / 100; CAP <- nf[, -1] * sz[, -1]
stopifnot(identical(colnames(R), colnames(P)), identical(colnames(R), colnames(CAP)))
me <- as.Date(sprintf("%d-%02d-01", ym %/% 100, ym %% 100))
me <- seq(me[1], by = "month", length.out = length(me) + 1L)[-1] - 1L
factors <- data.frame(Date = me, RF = RF, MKT = MKT, Alpha = 1)

# ------------------------------------------------------------------------------
# Cash flows and held-value paths of one unit under each exit rule
# ------------------------------------------------------------------------------
unit_paths <- function(i, t0) {
  k <- t0 + seq_len(LIFE); r <- R[k, i]; p <- P[k, i]
  if (anyNA(r) || anyNA(p)) return(NULL)
  price <- cumprod(1 + p); div <- c(1, price[-LIFE]) * (r - p)
  ye <- 12L * (3:10)
  sold <- list(TEN = 120L, STG = ye, WIN = ye[c(which(price[ye] >= 1.5), 8L)[1]])
  lapply(sold, function(s) {
    sell <- numeric(LIFE); sell[s] <- 1 / length(s)
    held <- 1 - c(0, cumsum(sell)[-LIFE])                 # share held during the month
    list(pay = held * div + sell * price, start = held * c(1, price[-LIFE]), r = r)
  })
}

cf <- list(); ret <- list()
for (v in V_FIRST:V_LAST) {
  t0 <- which(ym == v * 100 + 12); w <- t0 - 59:0
  b <- apply(R[w, ], 2, function(x) { ok <- !is.na(x); if (sum(ok) < 36) NA else cov(x[ok] - RF[w][ok], MKT[w][ok]) / var(MKT[w][ok]) })
  ok <- names(b)[!is.na(b) & !is.na(CAP[t0, ])]
  grp <- setNames(c("LOW", "MID", "HIGH")[ceiling(3 * rank(b[ok], ties.method = "first") / length(ok))], ok)
  for (i in ok) {
    u <- unit_paths(i, t0)
    if (is.null(u)) { cat("incomplete:", i, v, "\n"); next }
    for (e in names(u)) {
      id <- paste(e, i, v, sep = "_"); k <- t0 + 0:LIFE
      cf[[id]] <- data.table(Fund.ID = id, Date = me[k], CON = c(-1, numeric(LIFE)), DIS = c(0, u[[e]]$pay),
                             NAV = 0, Vintage = v, exit = e, ind = i, grp = grp[[i]], Size = CAP[t0, i])
      ret[[id]] <- data.table(Vintage = v, exit = e, ind = i, grp = grp[[i]], Size = CAP[t0, i], t = t0 + seq_len(LIFE),
                              start = u[[e]]$start, r = u[[e]]$r)
    }
  }
}
cf <- rbindlist(cf)[DIS > 0 | CON < 0]; cf[, CF := CON + DIS]; ret <- rbindlist(ret)[start > 0]
cf <- rbind(copy(cf)[, type := paste(exit, "ALL", sep = "_")], copy(cf)[, type := paste(exit, grp, sep = "_")])
cat("units per exit rule:", uniqueN(ret[exit == "TEN", .(ind, Vintage)]), "\n")

# Return benchmark: monthly return of each cohort's remaining holdings, stacked over cohorts
return_fit <- function(e, g, vs, w) {
  d <- ret[exit == e & Vintage %in% vs & (g == "ALL" | grp == g)]
  if (w == "EW") d[, Size := 1]
  d <- d[, .(x = sum(Size * start * r) / sum(Size * start)), by = .(Vintage, t)]
  f <- coef(lm(I(d$x - RF[d$t]) ~ MKT[d$t]))
  c(alpha = f[[1]], beta = f[[2]])
}

# Minimizer of the expected L2 criterion over random subsets of n industries: the squared mean has
# expectation (1 - 1/n) U_v + mean(PV_i^2) / n. This is not the average L2 estimate over draws.
l2_subset_beta <- function(fp, n, alpha) {
  Q <- function(b) {
    e <- fast.unit.errors(c(MKT = b, Alpha = alpha), fp, 0L)
    m <- tapply(e, fp$group, mean); s2 <- tapply(e^2, fp$group, mean); k <- as.numeric(table(fp$group))
    nn <- pmin(n, k)
    mean((1 - 1 / nn) * (m^2 - s2 / k) / (1 - 1 / k) + s2 / nn)
  }
  g <- seq(-1, 3, by = 0.05); i <- which.min(vapply(g, Q, 0))
  stats::optimize(Q, g[pmin(pmax(i + c(-1, 1), 1), length(g))], tol = 1e-8)$minimum
}

rows <- list()
for (s in names(SAMPLES)) for (e in c("TEN", "STG", "WIN")) for (g in c("ALL", "LOW", "MID", "HIGH")) {
  tp <- paste(e, g, sep = "_")
  quad <- build_cf_panel_quad(as.data.frame(cf[type == tp & Vintage %in% SAMPLES[[s]]]))
  for (w in c("EW", "FW")) {
    du <- if (w == "EW") quad$ew else quad$fw; dv <- if (w == "EW") quad$vyp_ew else quad$vyp_fw
    rt <- return_fit(e, g, SAMPLES[[s]], w)
    for (anchor in c("zero", "return")) {
      a <- if (anchor == "zero") 0 else rt[["alpha"]]
      r <- run_cf_benchmark(du, dv, factors, tp, dataset_id = s, weighting = w, beta_null = 1, alpha_anchor = a,
                            do_curve = FALSE)$summary
      r <- cbind(sample = s, exit = e, group = g, anchor = anchor, ret_alpha_yr = 1200 * rt[["alpha"]], ret_beta = rt[["beta"]], r)
      fp <- prepare_benchmark_fast(du, dv, factors, tp)$fp_u
      for (n in N_SUB) r[[paste0("l2_n", n)]] <- if (w == "EW") l2_subset_beta(fp, n, a) else NA_real_
      rows[[length(rows) + 1L]] <- r
      cat(sprintf("%s %-8s %s a=%-6s ret(%+.1f,%.2f) L2 n1 %.2f n2 %.2f n5 %.2f all %.2f | U0 %.2f UH %.2f (%.2f) H %.1f IV %.2f | joint U0 (%+.1f,%.2f) | direct p %.3f\n",
                  s, tp, w, anchor, r$ret_alpha_yr, r$ret_beta, r$l2_n1, r$l2_n2, r$l2_n5, r$b1d_l2, r$b1d_u0, r$b1d_unorm,
                  r$b1d_unorm_se, r$H_used_yr, r$b1d_pathiv, r$j2d_u0_alpha_yr, r$j2d_u0_beta, r$U0_p_hac_1s_1d))
    }
  }
}
fwrite(rbindlist(rows), file.path(OUT_DIR, "french_summary.csv"))
cat("done\n")
