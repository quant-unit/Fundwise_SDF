# Fama-French five factors (2x3) plus momentum, monthly, for the robustness
# appendix that reruns the empirical section with Fama-French instead of q5
# factors. Run from r_project/:
#   LANG=en_US.UTF-8 Rscript empirical/prep_ff5.R [raw folder]
#
# Raw input (Kenneth R. French Data Library, downloaded 2026-11-28; files
# "created using the 202609 CRSP database"):
#   https://mba.tuck.dartmouth.edu/pages/faculty/ken.french/ftp/F-F_Research_Data_5_Factors_2x3_CSV.zip
#   https://mba.tuck.dartmouth.edu/pages/faculty/ken.french/ftp/F-F_Momentum_Factor_CSV.zip
# stored unzipped in empirical/data_in/ff_2026-11-28/ (gitignored, like all of
# data_in/). The md5 of each raw CSV is printed and checked below.
#
# Output: empirical/data_prepared_2026/ff5_factors.csv (tracked), same layout
# as q_factors.csv: decimal monthly returns, columns RF, MKT, SMB, HML, RMW,
# CMA, MOM, Date (last calendar day of the month). MKT is Mkt-RF; MOM is the
# Fama-French momentum factor (UMD). Months present in both files only.
#
# The script ends with checks against the q5 file and prints the statistics
# that the appendix text reports. The two risk-free series are different
# one-month T-bill series (French: Ibbotson until 2024-05), so RF differs in
# about a quarter of the months; the market factors are nearly identical.

args <- commandArgs(TRUE)
raw.dir <- if (length(args)) args[1] else "empirical/data_in/ff_2026-11-28"
out.file <- "empirical/data_prepared_2026/ff5_factors.csv"
ff5.file <- file.path(raw.dir, "F-F_Research_Data_5_Factors_2x3.csv")
mom.file <- file.path(raw.dir, "F-F_Momentum_Factor.csv")
expected.md5 <- c("a1e6a24ba51eadbfe834efd6ca0d258f", "776dafc81f5a4f28911e5497820dbe42")
md5 <- unname(tools::md5sum(c(ff5.file, mom.file)))
cat("md5", basename(ff5.file), md5[1], "\nmd5", basename(mom.file), md5[2], "\n")
if (!identical(md5, expected.md5)) stop("raw Fama-French files differ from the 2026-11-28 download")

# Monthly block of a French CSV: rows "YYYYMM, x, y, ..." after the header
# line that starts with a comma, up to the first blank line (the annual block
# follows). Values in percent.
read.french.monthly <- function(path) {
  txt <- readLines(path, warn = FALSE)
  hdr <- grep("^\\s*,", txt)[1]
  end <- hdr + which(!nzchar(trimws(txt[(hdr + 1):length(txt)])))[1] - 1
  block <- txt[hdr:end]
  df <- read.csv(text = block, check.names = FALSE, stringsAsFactors = FALSE, strip.white = TRUE)
  names(df)[1] <- "YM"
  stopifnot(all(grepl("^[0-9]{6}$", df$YM)))
  for (k in names(df)[-1]) {
    df[[k]] <- as.numeric(df[[k]])
    if (any(df[[k]] <= -99.99, na.rm = TRUE) || anyNA(df[[k]])) stop("missing values in ", path, ", column ", k)
    df[[k]] <- df[[k]] / 100
  }
  df
}

ff5 <- read.french.monthly(ff5.file)
mom <- read.french.monthly(mom.file)
stopifnot(identical(names(ff5), c("YM", "Mkt-RF", "SMB", "HML", "RMW", "CMA", "RF")),
          identical(names(mom), c("YM", "Mom")))
df <- merge(ff5, mom, by = "YM")
stopifnot(!anyDuplicated(df$YM))
df <- df[order(df$YM), ]
month.start <- as.Date(paste0(df$YM, "01"), "%Y%m%d")
stopifnot(all(diff(as.numeric(format(month.start, "%Y")) * 12 + as.numeric(format(month.start, "%m"))) == 1))
end.of.month <- as.Date(format(month.start + 32, "%Y-%m-01")) - 1
out <- data.frame(RF = df$RF, MKT = df$`Mkt-RF`, SMB = df$SMB, HML = df$HML, RMW = df$RMW,
                  CMA = df$CMA, MOM = df$Mom, Date = end.of.month)
write.csv(out, out.file, row.names = FALSE)
cat("wrote", out.file, ":", nrow(out), "months,", format(min(out$Date)), "to", format(max(out$Date)), "\n")

# ---- checks against q5 (global-q.org, 2024 release) ---------------------------------
q <- read.csv("empirical/data_prepared_2026/q_factors.csv")
q$Date <- as.Date(q$Date)
m <- merge(out, q, by = "Date", suffixes = c(".ff", ".q"))
# window of the empirical section: the months spanned by the cash flows of the
# North American Buyout and VC vintage pools (1982-12 to 2021-12)
# (licensed data; without it the window recorded on 2026-11-28 is used)
cf.file <- "empirical/data_prepared_2026_c/preqin_cashflows_EW_VYP_North America_NAV.csv"
cf.dates <- if (file.exists(cf.file)) {
  cf <- read.csv(cf.file)
  range(as.Date(cf$Date[cf$type %in% c("BO", "VC")]))
} else as.Date(c("1982-12-31", "2021-12-31"))
win <- m$Date >= cf.dates[1] & m$Date <= cf.dates[2]
cat("empirical window:", format(cf.dates), "\n")
cat("overlap with q5:", nrow(m), "months; empirical window", sum(win), "months\n")
dRF <- m$RF.ff[win] - m$RF.q[win]
cat(sprintf("RF in the window: corr %.4f, mean FF %.4f%% vs q5 %.4f%% per month, max |FF - q5| %.4f%%, months with |FF - q5| > 0.01%%: %.1f%%\n",
  cor(m$RF.ff[win], m$RF.q[win]), 100 * mean(m$RF.ff[win]), 100 * mean(m$RF.q[win]), 100 * max(abs(dRF)), 100 * mean(abs(dRF) > 1e-4)))
pairs <- list(c("MKT.ff", "MKT.q"), c("SMB", "ME"), c("HML", "IA"), c("CMA", "IA"), c("RMW", "ROE"), c("MOM", "ROE"), c("MOM", "EG"))
for (p in pairs) cat(sprintf("corr(%s, %s) = %.5f in the empirical window\n", p[1], p[2], cor(m[win, p[1]], m[win, p[2]])))
cat(sprintf("MKT: mean FF %.4f%%, mean q5 %.4f%% per month in the window; sd of difference %.4f%%\n",
  100 * mean(m$MKT.ff[win]), 100 * mean(m$MKT.q[win]), 100 * sd(m$MKT.ff[win] - m$MKT.q[win])))
stopifnot(cor(m$MKT.ff[win], m$MKT.q[win]) > 0.99)
