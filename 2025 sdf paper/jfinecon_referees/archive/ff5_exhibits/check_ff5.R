# Independent check of results/ff5_exhibits.R output (Fama-French robustness appendix,
# 2026-11-28). Run from r_project/:
#   LANG=en_US.UTF-8 Rscript "../2025 sdf paper/jfinecon_referees/archive/ff5_exhibits/check_ff5.R"
# Looks every recorded number up in the raw analysis summaries (FF) or the q5 table data,
# not through the exhibit script's own cell functions, and checks formatting and order.
source("helper/fixedb.R")
out <- "results/figures_bovc_us_ff5"; q.dir <- "results/figures_bovc_us_g1"; ff.dir <- "results/data_out_2026-emp-c-ff5"
x <- read.csv(file.path(out, "exhibits_data.csv"), stringsAsFactors = FALSE, colClasses = c(printed = "character"))
cat("recorded", nrow(x), "| printed", sum(!is.na(x$printed)), "\n")
raw <- function(w, est) {
  f <- file.path(ff.dir, sprintf("cache_ff5_factors_preqin_%s_%s/0_asymptotic_inference_summary.csv", w, if (est == "U") "North America_U_pair" else "VYP_North America"))
  s <- read.csv(f, stringsAsFactors = FALSE); s$weighting <- w; s$est <- est; s
}
COLS <- c("Type", "max.month", "Factor", "MKT", "SE.MKT", "Coef", "SE.Coef", "p.MKT", "p.Coef", "at.bound", "hac.b",
  "git.commit", "git.dirty", "pipeline.version", "public.path", "weighting", "est")
RAW <- do.call(rbind, lapply(c("EW", "FW"), function(w) rbind(raw(w, "U")[, COLS], raw(w, "L2")[, COLS])))
RAW <- RAW[RAW$Type %in% c("BO", "VC"), ]
stopifnot(all(RAW$git.commit == "3053214"), !any(RAW$git.dirty), all(RAW$pipeline.version == "2026-11-17-r5"),
  all(RAW$public.path == "empirical/data_prepared_2026/ff5_factors.csv"))
L <- rbind(read.csv(file.path(q.dir, "empirical_BO_US_MKT_data.csv")), read.csv(file.path(q.dir, "empirical_VC_US_MKT_data.csv"))); L <- L[L$method == "Asymptotic", ]
U <- rbind(read.csv(file.path(q.dir, "upair_BO_US_data.csv")), read.csv(file.path(q.dir, "upair_VC_US_data.csv"))); U <- U[U$vintage.weights == "equal", ]

look <- function(r) {
  ex <- r$exhibit; col <- r$column
  if (ex %in% c("FF.corr", "FF.two.note")) return(NA_real_) # checked in 4)
  m <- round(r$H * 12)
  model <- if (ex == "FF.ab") "Alpha" else if (ex == "FF.two") r$model else "MKT"
  what <- if (grepl("\\.se$", col)) "se" else if (grepl("\\.p$", col)) "p" else if (grepl("\\.p1$", col)) "p1" else "est"
  base <- sub("\\.(se|p|p1)$", "", col); if (col == "U.se") { base <- "U.beta"; what <- "se" }
  q5 <- grepl("\\.q5$", base); est <- if (startsWith(base, "U")) "U" else "L2"
  par <- if (grepl("alpha", base)) "Alpha" else if (grepl("beta\\.2", base)) model else "MKT"
  sc <- if (par == "Alpha") 100 else 1
  if (!q5) {
    y <- RAW[RAW$Type == r$type & RAW$weighting == r$weighting & RAW$max.month == m & RAW$Factor == model & RAW$est == est, ]
    stopifnot(nrow(y) == 1)
    e <- if (par == "MKT") y$MKT else y$Coef; s <- if (par == "MKT") y$SE.MKT else y$SE.Coef; p <- if (par == "MKT") y$p.MKT else y$p.Coef
    return(switch(what, est = e * sc, se = if (y$at.bound) NA else s * sc, p = p,
      p1 = if (y$at.bound) NA else fixedb.q1.pvalue(((y$MKT - 1) / y$SE.MKT)^2, y$hac.b)))
  }
  if (est == "U") { y <- U[U$Type == r$type & U$weighting == r$weighting & U$max.month == m & U$model == model & U$parameter == par, ]; stopifnot(nrow(y) == 1); return(y$estimate * sc) }
  y <- L[L$Type == r$type & L$weighting == r$weighting & L$max.month == m & L$Factor == model, ]; stopifnot(nrow(y) == 1)
  (if (par == "MKT") y$MKT else y$Coef) * sc
}
ref <- vapply(seq_len(nrow(x)), function(i) look(x[i, ]), 0)
k <- !(x$exhibit %in% c("FF.corr", "FF.two.note"))
d <- abs(ref[k] - x$value[k]); d[is.na(ref[k]) & is.na(x$value[k])] <- 0
cat("1) values vs raw summaries / q5 data:", sum(k), "cells, max |diff|", max(d), "| NA mismatches", sum(is.na(ref[k]) != is.na(x$value[k])), "\n")

# 2) printed strings
f3 <- function(v) ifelse(is.na(v), "--", formatC(round(v, 3) + 0, format = "f", digits = 3))
num <- k & !is.na(x$printed) & !grepl("\\.(p|p1)$", x$column)
cat("2a) printed = f3(value):", all(x$printed[num] == f3(x$value[num])), "(", sum(num), "cells )\n")
pp <- !is.na(x$printed) & grepl("\\.p$", x$column)
st <- ifelse(x$value[pp] < 0.001, "***", ifelse(x$value[pp] < 0.01, "**", ifelse(x$value[pp] < 0.05, "*", "")))
cat("2b) stars = p thresholds:", all(st == x$printed[pp]), "(", sum(pp), "markers )\n")
p1 <- grepl("\\.p1$", x$column)
fp <- function(p) ifelse(is.na(p), "--", ifelse(p < 0.001, "<0.001", formatC(round(p, 3) + 0, format = "f", digits = 3)))
cat("2c) p1 printed:", all(fp(x$value[p1]) == x$printed[p1]), "(", sum(p1), "cells )\n")

# 3) numbers appear in the tex files in recorded order (est/SE/p1 tokens; daggers and stars stripped)
tok <- function(f) { b <- readLines(file.path(out, f)); b <- b[grepl("^(\\\\quad| & )", b)]
  unlist(regmatches(b, gregexpr("<0\\.001|-?[0-9]+\\.[0-9]{2,3}|--", b))) }
for (f in c("table_FF_beta.tex", "table_FF_alpha_beta.tex", "table_FF_two_factor.tex")) {
  ex <- c(table_FF_beta.tex = "FF.beta", table_FF_alpha_beta.tex = "FF.ab", table_FF_two_factor.tex = "FF.two")[[f]]
  want <- x$printed[x$exhibit == ex & !grepl("\\.p$", x$column)]
  if (ex == "FF.two") { # per model: the estimate row, then the SE row; bound SEs are printed as empty cells
    r2 <- x[x$exhibit == ex, ]; g <- paste(r2$type, r2$weighting, r2$model); is.se <- grepl("\\.se$", r2$column)
    want <- unlist(lapply(unique(g), function(z) c(r2$printed[g == z & !is.se], r2$printed[g == z & is.se])))
    want <- want[want != "--"]
  }
  t <- tok(f)
  cat(sprintf("3) %-28s %3d numbers in tex, %3d recorded, same sequence: %s\n", f, length(t), length(want), identical(t, want)))
}

# 4) factor statistics recomputed from the factor files
ffac <- read.csv("empirical/data_prepared_2026/ff5_factors.csv"); qfac <- read.csv("empirical/data_prepared_2026/q_factors.csv")
fm <- merge(ffac, qfac, by = "Date", suffixes = c(".ff", ".q")); fm <- fm[fm$Date >= "1982-12-31" & fm$Date <= "2021-12-31", ]
cc <- x[x$exhibit == "FF.corr", ]
rc <- c(MKT = "MKT.ff", SMB = "SMB", HML = "HML", RMW = "RMW", CMA = "CMA", MOM = "MOM")
qc <- c(MKT = "MKT.q", ME = "ME", IA = "IA", ROE = "ROE", EG = "EG")
dv <- c()
for (i in seq_len(nrow(cc))) { r <- cc[i, ]
  v <- if (r$row %in% names(rc) && r$column %in% names(qc)) cor(fm[[rc[[r$row]]]], fm[[qc[[r$column]]]])
    else if (r$row %in% names(rc) && r$column == "mean") 100 * mean(fm[[rc[[r$row]]]])
    else if (r$row %in% names(rc) && r$column == "sd") 100 * sd(fm[[rc[[r$row]]]])
    else if (r$row == "MKT" && r$column == "sd.diff") 100 * sd(fm$MKT.ff - fm$MKT.q)
    else if (r$row == "q5 mean") 100 * mean(fm[[qc[[r$column]]]]) else if (r$row == "q5 sd") 100 * sd(fm[[qc[[r$column]]]])
    else if (r$row == "RF") switch(r$column, corr = cor(fm$RF.ff, fm$RF.q), mean.ff = 100 * mean(fm$RF.ff), mean.q = 100 * mean(fm$RF.q))
  dv <- c(dv, abs(v - r$value)) }
cat("4) factor statistics:", nrow(cc), "cells, 469 months:", nrow(fm) == 469, ", max |diff|", max(dv), "\n")
mc <- read.csv("results/mc_step4/paper/exhibits_data.csv"); mc <- mc[mc$exhibit == "S2" & mc$estimator == "U.eq" & mc$H == 0, ]
nt <- x[x$exhibit == "FF.two.note", ]
cat("4b) two-factor MC note:", nt$printed, "| sd of ME/IA/ROE second loading:", mc$printed[mc$column == "sd" & mc$parameter == mc$model & mc$model != "EG"],
  "| bound %:", mc$printed[mc$column == "on.bound"], "\n")

# 5) bound flags against the raw summaries: every '--' SE is a raw at.bound row and vice versa
se <- x[k & grepl("\\.se$|^U\\.se$", x$column) & !grepl("q5", x$column), ]
bd <- vapply(seq_len(nrow(se)), function(i) { r <- se[i, ]; m <- round(r$H * 12); est <- if (startsWith(r$column, "U")) "U" else "L2"
  model <- if (r$exhibit == "FF.ab") "Alpha" else if (r$exhibit == "FF.two") r$model else "MKT"
  RAW$at.bound[RAW$Type == r$type & RAW$weighting == r$weighting & RAW$max.month == m & RAW$Factor == model & RAW$est == est] }, TRUE)
cat("5) SE missing iff raw at.bound:", identical(is.na(se$value), bd), "(", sum(bd), "bound cells )\n")
print(unique(se[bd, c("exhibit", "type", "weighting", "H", "model", "column")]), row.names = FALSE)

# 6) FF vs q5 single-factor differences (numbers quoted in the appendix text)
b <- x[x$exhibit == "F.FF", ]
w <- reshape(b[, c("type", "weighting", "H", "column", "value")], idvar = c("type", "weighting", "H"), timevar = "column", direction = "wide")
dU <- w$value.U.beta - w$value.U.beta.q5; dL <- w$value.L2.beta - w$value.L2.beta.q5
cat(sprintf("6) all 12 horizons, BO+VC, EW+FW: max |FF - q5| U %.4f (at %s), L2 %.4f (at %s); excluding VC EW 30 yr U: %.4f\n",
  max(abs(dU)), paste(w[which.max(abs(dU)), c("type", "weighting", "H")], collapse = " "), max(abs(dL)),
  paste(w[which.max(abs(dL)), c("type", "weighting", "H")], collapse = " "),
  max(abs(dU[!(w$type == "VC" & w$weighting == "EW" & w$H == 30)]))))
cat(sprintf("   H = 0: U diffs %s; L2 diffs %s\n", paste(sprintf("%+.4f", dU[w$H == 0]), collapse = " "), paste(sprintf("%+.4f", dL[w$H == 0]), collapse = " ")))
cat(sprintf("   median |FF - q5| U %.4f, L2 %.4f; FF minus q5 negative in %d of %d U cells and %d of %d L2 cells\n",
  median(abs(dU)), median(abs(dL)), sum(dU < 0), length(dU), sum(dL < 0), length(dL)))

# 7) inference decisions in Table tab:ff_beta, FF vs q5 (q5 p and p1 from the q5 table data)
fb <- x[x$exhibit == "FF.beta" & x$column %in% c("U.beta.p", "U.p1"), ]
qv <- vapply(seq_len(nrow(fb)), function(i) { r <- fb[i, ]; m <- round(r$H * 12)
  y <- U[U$Type == r$type & U$weighting == r$weighting & U$max.month == m & U$model == "MKT" & U$parameter == "MKT", ]
  if (r$column == "U.beta.p") y$p else fixedb.q1.pvalue(((y$estimate - 1) / y$SE.A)^2, y$hac.b) }, 0)
mk <- function(p) ifelse(p < 0.001, 3, ifelse(p < 0.01, 2, ifelse(p < 0.05, 1, 0)))
sp <- fb$column == "U.beta.p"
cat("7) markers (beta = 0) identical FF vs q5:", all(mk(fb$value[sp]) == mk(qv[sp])), "(", sum(sp), "cells ); 5% decision on beta = 1 identical:",
  all((fb$value[!sp] < 0.05) == (qv[!sp] < 0.05)), "(", sum(!sp), "cells; FF rejects in", sum(fb$value[!sp] < 0.05), ")\n")
print(data.frame(fb[!sp, c("type", "weighting", "H")], p1.ff = round(fb$value[!sp], 3), p1.q5 = round(qv[!sp], 3))[fb$value[!sp] < 0.1 | qv[!sp] < 0.1, ], row.names = FALSE)

# 8) (alpha, beta): FF vs q5, interior cells; same bound pattern
ab <- x[x$exhibit == "FF.ab" & !grepl("\\.se$", x$column), ]
ab$base <- sub("\\.q5$", "", ab$column); ab$set <- ifelse(grepl("\\.q5$", ab$column), "q5", "ff")
abw <- merge(ab[ab$set == "ff", c("type", "weighting", "H", "base", "value", "printed")], ab[ab$set == "q5", c("type", "weighting", "H", "base", "value", "printed")],
  by = c("type", "weighting", "H", "base"), suffixes = c(".ff", ".q5"))
seb <- x[x$exhibit == "FF.ab" & grepl("\\.se$", x$column), ]
abw$bound <- is.na(seb$value[match(paste(abw$type, abw$weighting, abw$H, paste0(abw$base, ".se")), paste(seb$type, seb$weighting, seb$H, seb$column))])
cat(sprintf("8) (alpha, beta): %d cells; interior max |FF - q5| beta %.4f, alpha %.4f pp; bound cells %d\n", nrow(abw),
  max(abs(abw$value.ff - abw$value.q5)[!abw$bound & grepl("beta", abw$base)]), max(abs(abw$value.ff - abw$value.q5)[!abw$bound & grepl("alpha", abw$base)]), sum(abw$bound)))
print(abw[abw$bound, c("type", "weighting", "H", "base", "value.ff", "value.q5")], row.names = FALSE)
qb <- vapply(which(abw$bound), function(i) { r <- abw[i, ]; m <- round(r$H * 12); est <- if (startsWith(r$base, "U")) "U" else "L2"
  if (est == "U") U$at.bound[U$Type == r$type & U$weighting == r$weighting & U$max.month == m & U$model == "Alpha" & U$parameter == "MKT"]
  else L$at.bound[L$Type == r$type & L$weighting == r$weighting & L$max.month == m & L$Factor == "Alpha"] }, TRUE)
cat("   q5 on a bound in the same cells:", all(qb), "\n")

# 9) two-factor models at H = 0: market-loading ranges (FF table; q5 U data), the bound cell
tw <- x[x$exhibit == "FF.two" & x$H == 0 & x$column == "U.beta.MKT", ]
twb <- x[x$exhibit == "FF.two" & x$H == 0 & x$column == "U.beta.MKT.se", ]
int <- !is.na(twb$value[match(paste(tw$type, tw$weighting, tw$model), paste(twb$type, twb$weighting, twb$model))])
for (ty in c("BO", "VC")) cat(sprintf("9) %s FF U_{v,0} two-factor beta_MKT, interior: [%.3f, %.3f]", ty, min(tw$value[int & tw$type == ty]), max(tw$value[int & tw$type == ty])),
  sprintf("| q5 (ME, IA, ROE, EG), interior: [%.3f, %.3f]\n", min(U$estimate[U$Type == ty & U$max.month == 0 & U$parameter == "MKT" & U$model %in% c("ME", "IA", "ROE", "EG") & !U$at.bound]),
    max(U$estimate[U$Type == ty & U$max.month == 0 & U$parameter == "MKT" & U$model %in% c("ME", "IA", "ROE", "EG") & !U$at.bound])))
rw <- read.csv(file.path(ff.dir, "cache_ff5_factors_preqin_FW_North America_U_pair/0_asymptotic_inference_summary.csv"))
cat("   FF bound cell BO FW MKT+SMB H=0 U: active constraints", rw$active.constraints[rw$Type == "BO" & rw$Factor == "SMB" & rw$max.month == 0], "\n")
qm <- U[U$Type == "BO" & U$max.month == 0 & U$model == "ME" & U$parameter == "MKT", c("weighting", "estimate", "at.bound", "active.constraints")]
cat("   q5 BO MKT+ME H=0 U:\n"); print(qm, row.names = FALSE)
s2 <- x[x$exhibit == "FF.two" & x$column == "U.beta.2", ]
w2 <- reshape(s2[, c("type", "weighting", "model", "H", "value")], idvar = c("type", "weighting", "model"), timevar = "H", direction = "wide")
names(w2) <- sub("value\\.", "H", names(w2)); print(w2, row.names = FALSE, digits = 3)
