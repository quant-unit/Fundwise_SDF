######################
### Remark B.5 (Online Supplement): one illustrative draw of the cross-vintage criterion.
### Design optH_cross_R1_BO (Regime 1, i.i.d. deal noise, Buyout calendar), replication 1 (seed 1),
### single-factor model, inception horizon H = 0, evaluated at beta = 3.99 (near the upper bound of
### the parameter domain, where U.cross collapses in Supplement Table tab:mc_regimes_verification, Panel C).
### Reports: the squared pooled mean pricing moment (V^-1 sum_v PV_v)^2 on vintage-year portfolios,
### the within-vintage criterion U.eq, and the leave-band-out cross-vintage criterion for m = 0, 5, 7.
### Run from r_project/ (or the replication archive root):
###   LANG=en_US.UTF-8 Rscript simulation/mc_remark_c3_draw.R
### Output: results/mc_extensions/remark_c3_draw.csv
######################
suppressMessages(source("simulation/mc_driver.R"))
pub <- mc.public.factors()
D <- mc.load.designs()
des <- D$optH_cross_R1_BO$design
dr <- mc.draw(des, 1L, pub)
fp <- list(fund = mc.as.fast(dr, pub, "fund"), vyp = mc.as.fast(dr, pub, "vyp"))
b <- c(MKT = 3.99)
crit <- function(e) { est <- MC.ESTIMATORS[[e]]; mc.criterion(est, fp[[est$level]], 0)(b) }
e.vyp <- fast.unit.errors(b, fp$vyp, 0)
out <- data.frame(quantity = c("mean_moment_sq", "U.eq", "U.cross.m0", "U.cross.m5", "U.cross.m7"),
                  value = c(mean(e.vyp)^2, crit("U.eq"), crit("U.cross.m0"), crit("U.cross.m5"), crit("U.cross.m7")))
print(out, digits = 6)
dir.create("results/mc_extensions", showWarnings = FALSE, recursive = TRUE)
write.csv(out, "results/mc_extensions/remark_c3_draw.csv", row.names = FALSE)
