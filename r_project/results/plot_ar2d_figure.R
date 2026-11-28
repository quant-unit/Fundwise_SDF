# Generate polished 2x2 2D Path-IV fixed-b AR figure in (alpha, beta) space
# for Buyout & Venture Capital (EW & FW).
# Run from r_project/:  LANG=en_US.UTF-8 Rscript results/plot_ar2d_figure.R
suppressPackageStartupMessages(library(ggplot2))
source("simulation/mc_driver.R")
source("helper/jive_pathiv_extensions.R")

out.dir <- "results/figures_bovc_us_g1/exhibits_v2"
dir.create(out.dir, showWarnings = FALSE, recursive = TRUE)

pub <- mc.public.factors()
fc <- unique(c("RF", setdiff(colnames(pub), "Date")))

load.units <- function(w, vyp, type) {
  d <- read.csv(sprintf("empirical/data_prepared_2026_c/preqin_cashflows_%s%s_North America_NAV.csv", w, if (vyp) "_VYP" else ""), stringsAsFactors = FALSE)
  d$Date <- as.Date(d$Date)
  d$Fund.ID <- as.factor(paste(d$Fund.ID, d$type, sep = "_"))
  d <- pad.all.units(d, "first.cf", max(d$Date))
  d <- merge(d, pub, by = "Date", all.x = TRUE)
  d <- d[d$type == type & d$Vintage <= 2010, ]
  d$Fund.ID <- droplevels(as.factor(as.character(d$Fund.ID)))
  prepare.fast(d, fc)
}

b1 <- read.csv("results/figures_bovc_us_g1/extensions/B1_unified_comparison.csv", stringsAsFactors = FALSE)
b4 <- read.csv("results/figures_bovc_us_g1/extensions/B4_alpha_beta_ridge_ar2d.csv", stringsAsFactors = FALSE)

grids <- list(); pts <- list()
for (ty in c("BO", "VC")) for (w in c("EW", "FW")) {
  fv <- load.units(w, TRUE, ty)
  con <- mc.domain(fv, c("MKT", "Alpha"))
  Z <- build.path.instruments(fv, ref = c(MKT = 1))
  ar2 <- eval.path.ar.2d(fv, Z[, c("const", "j_beta")], con = con,
                         alpha.grid = seq(-0.015, 0.020, length.out = 71L),
                         beta.grid  = seq(-0.5, 3.5, length.out = 81L))
  g <- ar2$grid
  g$alpha.pct <- 100 * g$alpha
  g$type <- factor(ifelse(ty == "BO", "Buyout", "Venture capital"), levels = c("Buyout", "Venture capital"))
  g$weighting <- factor(ifelse(w == "EW", "EW: equally weighted", "FW: fund-size weighted"),
                        levels = c("EW: equally weighted", "FW: fund-size weighted"))
  grids[[length(grids) + 1L]] <- g

  r1 <- b1[b1$type == ty & b1$weighting == w, ]
  r4 <- b4[b4$type == ty & b4$weighting == w & b4$H == 0, ]
  pts[[length(pts) + 1L]] <- data.frame(
    type = g$type[1], weighting = g$weighting[1],
    beta = r1$U.0, alpha.pct = 0, kind = "U_{v,0} (alpha = 0)",
    stringsAsFactors = FALSE
  )
  if (!isTRUE(r4$at.bound)) {
    pts[[length(pts) + 1L]] <- data.frame(
      type = g$type[1], weighting = g$weighting[1],
      beta = r4$beta, alpha.pct = r4$alpha.pct, kind = "Joint U_{v,0}",
      stringsAsFactors = FALSE
    )
  }
}
df <- do.call(rbind, grids)
pt.df <- do.call(rbind, pts)
pt.df$kind <- factor(pt.df$kind, levels = c("U_{v,0} (alpha = 0)", "Joint U_{v,0}"))

theme_paper <- theme_minimal(base_size = 10, base_family = "serif") +
  theme(panel.grid = element_blank(),
        panel.border = element_rect(color = "grey30", fill = NA, linewidth = 0.5),
        strip.text = element_text(face = "bold", size = 9),
        strip.background = element_rect(fill = "grey95", color = "grey30", linewidth = 0.5),
        axis.title = element_text(face = "bold", size = 9),
        axis.text = element_text(size = 8, color = "grey20"),
        legend.position = "bottom",
        legend.text = element_text(size = 8),
        legend.title = element_text(face = "bold", size = 8))

p <- ggplot(df, aes(beta, alpha.pct)) +
  geom_raster(aes(fill = p), interpolate = TRUE) +
  geom_contour(aes(z = p), breaks = c(0.05, 0.10), colour = "white", linewidth = 0.55) +
  geom_hline(yintercept = 0, linetype = "dashed", colour = "#E67E22", linewidth = 0.65) +
  geom_point(data = pt.df, aes(beta, alpha.pct, shape = kind),
             fill = "#FFEB3B", colour = "black", size = 2.6, stroke = 0.7) +
  facet_grid(type ~ weighting) +
  scale_fill_viridis_c(option = "mako", limits = c(0, 1), na.value = "grey92",
                       name = expression(bold("Fixed-") * bolditalic(b) * bold(" AR ") * bolditalic(p) * bold("-value"))) +
  scale_shape_manual(values = c("U_{v,0} (alpha = 0)" = 24, "Joint U_{v,0}" = 23),
                     labels = c(expression(italic(U)[v*","*0] * " (" * alpha == 0 * ")"),
                                expression("Joint " * italic(U)[v*","*0])),
                     name = NULL) +
  labs(x = expression(bolditalic(beta)[MKT]), y = expression(bolditalic(alpha) * bold(" (% / month)"))) +
  theme_paper +
  guides(fill = guide_colorbar(barwidth = 8, barheight = 0.5, order = 1),
         shape = guide_legend(order = 2))

ggsave(file.path(out.dir, "figure_ar2d_alpha_beta.pdf"), p, width = 7.4, height = 5.4, device = "pdf")
cat("wrote", file.path(out.dir, "figure_ar2d_alpha_beta.pdf"), "\n")
