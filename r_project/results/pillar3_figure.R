######################
### A-G3 trade-off figure (revision_plan.md, Section 1B; Q10 range rule; Q12 float budget).
### Reads results/figures_bovc_us_g1/pillar3/pillar3_curves.csv and pillar3_summary.csv
### (written by results/pillar3_exhibits.R) and draws beta_hat(alpha) with pointwise 95%
### first-step-corrected fixed-b Wald bands for Buyout and Venture Capital, EW and FW, the
### alpha = 0 estimates (Table 5), the joint minima, a unit-loading reference line, and the
### published single-factor (CAPM-type) (alpha, beta) pairs.
### x-range rule (Q10): per strategy, from min(published alpha, our joint alpha, -4%) to
### max(published alpha, our joint alpha, +4%) a year, rounded outward to the next 2%.
### Colours: #2F6DB5 (EW) and #C26A00 (FW), validated with the dataviz palette checker
### (all checks pass; CVD dE 23.0); EW solid, FW dashed as a second channel.
### Run from r_project/:  LANG=en_US.UTF-8 Rscript results/pillar3_figure.R [png-preview-path]
### Output: results/figures_bovc_us_g1/pillar3/figure_tradeoff.pdf (+ optional PNG preview)
######################
suppressPackageStartupMessages(library(ggplot2))
args <- commandArgs(TRUE)
p3.dir <- "results/figures_bovc_us_g1/pillar3"
C <- read.csv(file.path(p3.dir, "pillar3_curves.csv")); S <- read.csv(file.path(p3.dir, "pillar3_summary.csv"))
TYPES <- c(BO = "Buyout", VC = "Venture Capital")
WLAB <- c(EW = "Equal-weighted (EW)", FW = "Fund-size-weighted (FW)")
COLS <- c(EW = "#2F6DB5", FW = "#C26A00")

# Published single-factor (alpha, beta) pairs; alpha in % a year (sources: step5/table_published_estimates.tex;
# ACGP18 checked against its Table III on 2026-11-29). Boyer et al. report beta 1.76-1.79 with CAPM alpha ~ 0.
pub <- data.frame(type = c("BO", "BO", "BO", "VC", "VC"),
                  study = c("DLP12", "ACGP18", "Boyer et al.", "DLP12", "ACGP18"),
                  alpha = c(-0.41 * 12, 4.0, 0, -1.09 * 12, 0.0), beta = c(1.31, 1.25, 1.775, 2.73, 1.80),
                  stringsAsFactors = FALSE)
round.out <- function(x, up) if (up) 2 * ceiling(x / 2) else 2 * floor(x / 2)
rng <- do.call(rbind, lapply(names(TYPES), function(ty) {
  cand <- c(pub$alpha[pub$type == ty], S$joint.alpha.pctyr[S$type == ty])
  data.frame(type = ty, xlo = round.out(min(cand, -4), FALSE), xhi = round.out(max(cand, 4), TRUE))
}))
print(rng)
C <- merge(C, rng, by = "type"); C <- C[C$alpha.pctyr >= C$xlo - 1e-9 & C$alpha.pctyr <= C$xhi + 1e-9 & is.finite(C$beta), ]
C$type.lab <- factor(TYPES[C$type], levels = TYPES); C$w.lab <- factor(WLAB[C$weighting], levels = WLAB)
pts <- rbind(data.frame(type = S$type, weighting = S$weighting, alpha = 0, beta = S$beta.at0, kind = "Zero abnormal return (Table 5)"),
             data.frame(type = S$type, weighting = S$weighting, alpha = S$joint.alpha.pctyr, beta = S$joint.beta, kind = "Joint minimum"))
pts$type.lab <- factor(TYPES[pts$type], levels = TYPES); pts$w.lab <- factor(WLAB[pts$weighting], levels = WLAB)
pub$type.lab <- factor(TYPES[pub$type], levels = TYPES)
blank <- do.call(rbind, lapply(seq_len(nrow(rng)), function(i) data.frame(type.lab = factor(TYPES[rng$type[i]], levels = TYPES), alpha.pctyr = c(rng$xlo[i], rng$xhi[i]))))

theme_paper <- theme_minimal(base_size = 10, base_family = "serif") +
  theme(panel.grid.major = element_line(color = "grey88", linewidth = 0.3), panel.grid.minor = element_blank(),
        panel.border = element_rect(color = "grey40", fill = NA, linewidth = 0.5), panel.background = element_rect(fill = "white", color = NA),
        plot.background = element_rect(fill = "white", color = NA),
        strip.text = element_text(face = "bold", size = 9), strip.background = element_rect(fill = "grey95", color = "grey40", linewidth = 0.5),
        axis.title = element_text(face = "bold", size = 9), axis.text = element_text(size = 8, color = "grey20"),
        axis.ticks = element_line(color = "grey40", linewidth = 0.3), legend.position = "bottom", legend.box = "vertical",
        legend.title = element_blank(), legend.text = element_text(size = 8), legend.spacing.y = unit(0, "pt"))

p <- ggplot(C, aes(alpha.pctyr, beta)) +
  geom_blank(data = blank, aes(x = alpha.pctyr), inherit.aes = FALSE) +
  geom_hline(yintercept = 1, colour = "grey45", linewidth = 0.4, linetype = "dotted") +
  geom_vline(xintercept = 0, colour = "grey75", linewidth = 0.3) +
  geom_ribbon(aes(ymin = lo, ymax = hi, fill = w.lab), alpha = 0.12, colour = NA, show.legend = FALSE) +
  geom_line(aes(colour = w.lab, linetype = w.lab), linewidth = 0.75) +
  geom_point(data = pts, aes(alpha, beta, colour = w.lab, shape = kind), size = 2.2, stroke = 0.9, fill = "white") +
  geom_point(data = pub, aes(alpha, beta), shape = 17, size = 2.1, colour = "grey15", inherit.aes = FALSE) +
  geom_text(data = pub, aes(alpha, beta, label = study), family = "serif", size = 2.7, colour = "grey15",
            hjust = -0.18, vjust = -0.45, inherit.aes = FALSE) +
  facet_wrap(~ type.lab, scales = "free", nrow = 1) +
  scale_colour_manual(values = setNames(COLS, WLAB)) + scale_fill_manual(values = setNames(COLS, WLAB)) +
  scale_linetype_manual(values = setNames(c("solid", "dashed"), WLAB)) +
  scale_shape_manual(values = c("Zero abnormal return (Table 5)" = 16, "Joint minimum" = 21)) +
  scale_x_continuous(breaks = function(l) seq(2 * ceiling(l[1] / 2), 2 * floor(l[2] / 2), by = 2), expand = expansion(mult = 0.02)) +
  labs(x = "Abnormal return (% a year)", y = "Market loading") +
  guides(colour = guide_legend(order = 1, override.aes = list(shape = NA)), linetype = guide_legend(order = 1),
         shape = guide_legend(order = 2, override.aes = list(colour = "grey25"))) +
  theme_paper + theme(legend.key.width = unit(1.2, "cm"))
ggsave(file.path(p3.dir, "figure_tradeoff.pdf"), p, width = 7.2, height = 4.0, device = "pdf")
if (length(args) >= 1L) ggsave(args[1], p, width = 7.2, height = 4.0, dpi = 160)
message("wrote ", file.path(p3.dir, "figure_tradeoff.pdf"))

# ---- Draft Table 6 (Q10 spec; r_perp removed by Q13: its 2D sandwich SE under-covers under shared shocks,
#      simulation/mc_ag3_rperp.R; the point estimate goes in the text only. rho removed by Q14: it is local,
#      so it is given in the text as an illustration at alpha = 0; pillar3_summary.csv keeps it) ----
fmt.set <- function(s) { s <- gsub("<-15", "{-}15{-}", s); s <- gsub(">9", "9{+}", s); gsub("\\[", "[", s) }
f2 <- function(x, d = 2) formatC(x, format = "f", digits = d)
row <- function(i) {
  r <- S[i, ]
  sprintf("%s & %s & %s & $%s$ & %s & $%s$ & $(%s, %s)$ \\\\",
          if (r$weighting == "EW") TYPES[[r$type]] else "", r$weighting, f2(r$beta.at0, 3), f2(r$slope.at0.per.pctyr, 3),
          f2(r$alpha.be.pctyr), fmt.set(r$be.set.full), f2(r$joint.alpha.pctyr), f2(r$joint.beta))
}
S <- S[order(match(S$type, c("BO", "VC")), match(S$weighting, c("EW", "FW"))), ]
tex <- c("\\begin{table}[htbp]", "\\centering", "\\footnotesize",
  "\\caption{What pooled cash flows identify about market risk: the trade-off between the loading and the abnormal return}",
  "\\label{tab:pillar3}",
  "\\begin{tabular}{llccccc}", "\\toprule",
  " & & Loading at & Local slope & Break-even & Score set for & Joint minimum \\\\",
  "Strategy & Wt. & zero abn. & per $+1\\%$ & abn. return & the break-even & (abn. return, \\\\",
  " & & return & a year & (\\% a year) & (\\% a year) & loading) \\\\",
  "\\midrule", vapply(seq_len(nrow(S)), row, ""), "\\bottomrule", "\\end{tabular}",
  "\\par\\vspace{2pt}",
  paste0("\\parbox{\\linewidth}{\\scriptsize\\textit{Notes:} Two-step $\\breve U_{v,12.5}$ with reference $(0, \\hat\\beta_{U,0})$, profiled over the loading at each abnormal return $\\alpha$ (Proposition~[A]). ",
         "Loading at zero abnormal return equals Table~5. The local slope is $d\\hat\\beta/d\\alpha$ at $\\alpha = 0$. ",
         "The break-even abnormal return solves $\\hat\\beta(\\alpha) = 1$; its score set collects the $\\alpha$ at which the first-step-corrected fixed-$b$ null-score test does not reject a unit loading ",
         "(one connected piece in all four series; 9+ means the set extends past the $+9\\%$ grid limit). ",
         "The joint minimum is the two-parameter fit; it lies on the curve.}"),
  "\\end{table}")
writeLines(tex, file.path(p3.dir, "table_pillar3.tex"))
message("wrote ", file.path(p3.dir, "table_pillar3.tex"))

# ---- LaTeX wrapper for the trade-off figure (caption and note; step 7) ----
writeLines(c("\\begin{figure}[htbp]", "\\centering",
  "\\includegraphics[width=\\textwidth]{pillar3/figure_tradeoff.pdf}",
  "\\caption{The trade-off between the market loading and the abnormal return}", "\\label{fig:tradeoff}",
  "\\par\\vspace{2pt}",
  paste0("\\parbox{\\linewidth}{\\scriptsize\\textit{Notes:} Each curve gives the loading that fits best at each abnormal return (two-step $\\breve U_{v,12.5}$, profiled over the loading; Proposition~[A]). ",
         "Shaded bands are pointwise 95\\% first-step-corrected fixed-$b$ Wald bands and are approximate; the null-score sets in Table~\\ref{tab:pillar3} carry the inference. ",
         "At zero abnormal return the Buyout EW band still covers one although the score test rejects a unit loading (Table~\\ref{tab:u_l2_beta}). ",
         "Filled dots mark zero abnormal return (Table~\\ref{tab:u_l2_beta}); open dots the two-parameter joint minimum. ",
         "Triangles mark published single-factor estimates at their own abnormal return: \\citet{DLP12}, \\citet{ACGP18} and \\citet{boyer2023discount} (secondary-market transactions); ",
         "differences in sample and data vendor shift the level of the curve, not only the position on it. ",
         "Each panel spans our joint minima and the published estimates.}"),
  "\\end{figure}"), file.path(p3.dir, "figure_tradeoff.tex"))
message("wrote ", file.path(p3.dir, "figure_tradeoff.tex"))
