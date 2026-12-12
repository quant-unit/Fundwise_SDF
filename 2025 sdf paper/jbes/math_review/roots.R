# Run from r_project. Replay extreme fitted Path-IV draws to test existence
# and uniqueness. Purposive selection, unsuitable for estimating frequencies.
suppressMessages({
  source("simulation/mc_driver.R")
  source("helper/jive_pathiv_extensions.R")
})
pub <- mc.public.factors()
D <- mc.load.designs()
cases <- data.frame(
  name = c("core_VC", "cal_R3b_BO", "m4p_shared2", "u_vc_shared", "pd_V25_2c"),
  key  = c("core_VC", "optH_R3b_iid_BO", "m4p_shared2", "u_vc_shared", "pd_V25_n20_2c"),
  seed = c(4742, 7339, 9595, 3433, 4423)
)
for (i in seq_len(nrow(cases))) {
  name <- cases$name[i]
  seed <- cases$seed[i]
  dr <- mc.draw(D[[cases$key[i]]]$design, seed, pub)
  fv <- mc.as.fast(dr, pub, "vyp")
  br <- feasible.interval(mc.domain(fv, "MKT"))
  z <- build.path.instruments(fv, ref = c(MKT = 1))[, "j_beta"]
  fit <- fit.path.iv.1d(fv, z, br, n.grid = 101L)
  path <- file.path("simulation/data_out_mc/main_tables/reps_10000", paste0(name, ".rds"))
  if (file.exists(path)) {
    saved <- readRDS(path)
    idx <- which(saved$rep == seed)
    stopifnot(length(idx) == 1, abs(fit$beta - saved$PathIV[idx]) < 1e-6)
  }
  g <- function(b) mean(z * fast.unit.errors(c(MKT = b), fv, 0))
  values <- vapply(seq(br[1], br[2], length.out = 2001), g, numeric(1))
  cat(name, seed, fit$fit.method, "estimate", fit$beta, "moment", g(fit$beta),
      "roots", fit$roots, "dense grid sign changes", sum(diff(sign(values)) != 0), "\n")
}
